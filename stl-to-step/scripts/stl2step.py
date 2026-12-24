#!/usr/bin/env python3
"""stl2step - rebuild an analytic STEP solid from an STL mesh, then measure it.

    python stl2step.py part.stl                      # writes part.step + part.report.json
    python stl2step.py part.stl -o out.step --unit in
    python stl2step.py part.stl --analyze            # measurements only, no STEP
    python stl2step.py part.stl --faceted            # skip surface recognition
    python stl2step.py part.stl --verify other.step  # measure an existing STEP against the mesh
    python stl2step.py part.stl --fresh              # ignore saved recognition results

How it works: coplanar triangles are merged into planar patches; runs of patches
that lie on a common cylinder, cone, sphere or torus are replaced by that surface;
faces are rebuilt on the exact surfaces with shared edges, so the solid is closed by
construction. Anything not recognized stays as flat facets. The written file is
read back and compared with the mesh.

Recognition is the slow part, so its result is saved (~/.cache/stl2step) and reused when the
same mesh is run again with the same --unit, --tol and --repair. The saved numbers are exact,
so the STEP is the same as without them.

Exit codes: 0 ok, 1 bad input or usage, 2 STEP written but a check failed.
Needs: numpy scipy trimesh rtree networkx and OCP (cadquery-ocp-novtk or cadquery).
"""
import argparse
import hashlib
import json
import math
import os
import sys
import tempfile
import time
import unicodedata
from collections import defaultdict, deque

import numpy as np
import trimesh
from scipy.optimize import least_squares

from OCP import BRep, BRepAdaptor, BRepBndLib, BRepCheck, BRepExtrema, BRepGProp, BRepMesh, BRepPrimAPI, BRepTools
from OCP import Bnd, Geom, Geom2d, GeomAbs, GeomAPI, GProp, IFSelect, Interface, ShapeFix
from OCP import ShapeUpgrade, STEPControl, TopAbs, TopExp, TopLoc, TopoDS as _T
from OCP.gp import gp_Ax2, gp_Ax3, gp_Circ, gp_Dir, gp_Dir2d, gp_Elips, gp_Pnt, gp_Pnt2d, gp_Vec2d

try:                          # keep OpenCASCADE chatter off stdout
    from OCP import Message
    _m = getattr(Message.Message, "DefaultMessenger_s", None) or Message.Message.DefaultMessenger
    for _p in list(_m().Printers()):
        _m().RemovePrinter(_p)
except Exception:
    pass

MAX_STEP = math.radians(32)   # widest facet step still read as a curve (12+ sides per turn)
TWO_PI = 2 * math.pi


# ---------------------------------------------------------------- small helpers
def unit(v):
    v = np.asarray(v, float)
    n = np.linalg.norm(v)
    return v / n if n > 0 else v


def frame(a):
    a = unit(a)
    h = np.eye(3)[np.argmin(np.abs(a))]
    x = unit(np.cross(h, a))
    return x, np.cross(a, x)


def P(p):
    return gp_Pnt(float(p[0]), float(p[1]), float(p[2]))


def D(v):
    return gp_Dir(float(v[0]), float(v[1]), float(v[2]))


def arr(p):
    return np.array([p.X(), p.Y(), p.Z()])


def snap_axis(a, ang=2e-3):
    """Candidate axis: exact X/Y/Z when nearly there."""
    i = int(np.argmax(np.abs(a)))
    e = np.zeros(3)
    e[i] = 1.0
    return e if math.acos(min(1, abs(a[i]))) < ang else None


def cast(kind, s):
    """TopoDS downcast across OCP versions."""
    f = getattr(_T.TopoDS, kind + "_s", None) or getattr(_T.TopoDS, kind)
    return f(s)


def static(cls, name):
    return getattr(cls, name + "_s", None) or getattr(cls, name)


def explore(shape, kind):
    ex = TopExp.TopExp_Explorer(shape, kind)
    while ex.More():
        yield ex.Current()
        ex.Next()


# ---------------------------------------------------------------- surfaces
class Surface:
    """sd(X) is the signed distance, normal(X) its gradient."""

    def dist(self, X):
        return np.abs(self.sd(X))

    def project(self, X):
        return X - self.sd(X)[:, None] * self.normal(X)


class Plane(Surface):
    kind = "plane"

    def __init__(self, n, p):
        self.n, self.p = unit(n), np.asarray(p, float)

    def sd(self, X):
        return (X - self.p) @ self.n

    def normal(self, X):
        return np.broadcast_to(self.n, X.shape)

    def geom(self):
        return Geom.Geom_Plane(P(self.p), D(self.n))


class Rev(Surface):
    """Common part of the surfaces of revolution."""

    def rz(self, X):
        d = X - self.c
        z = d @ self.a
        q = d - np.outer(z, self.a)
        return np.linalg.norm(q, axis=1), z, q


class Cylinder(Rev):
    kind = "cylinder"

    def __init__(self, a, c, r):
        self.a, self.c, self.r = unit(a), np.asarray(c, float), float(r)

    def sd(self, X):
        return self.rz(X)[0] - self.r

    def normal(self, X):
        r, _, q = self.rz(X)
        return q / np.maximum(r, 1e-12)[:, None]

    def geom(self):
        return Geom.Geom_CylindricalSurface(gp_Ax3(P(self.c), D(self.a), D(self.x)), self.r)


class Cone(Rev):
    """r(z) = r0 + k z along axis a from point c (k > 0)."""
    kind = "cone"

    def __init__(self, a, c, r0, k):
        a = unit(a)
        if k < 0:
            a, k = -a, -k
        self.a, self.c, self.r0, self.k = a, np.asarray(c, float), float(r0), float(k)

    def sd(self, X):
        r, z, _ = self.rz(X)
        return (r - self.r0 - self.k * z) / math.hypot(1, self.k)

    def normal(self, X):
        r, _, q = self.rz(X)
        n = q / np.maximum(r, 1e-12)[:, None] - self.k * self.a
        return n / math.hypot(1, self.k)

    def geom(self):
        # reference radius must be positive: slide the origin if needed
        return Geom.Geom_ConicalSurface(
            gp_Ax3(P(self.c), D(self.a), D(self.x)), math.atan(self.k), self.r0)


class Sphere(Surface):
    kind = "sphere"

    def __init__(self, c, r):
        self.c, self.r = np.asarray(c, float), float(r)

    def sd(self, X):
        return np.linalg.norm(X - self.c, axis=1) - self.r

    def normal(self, X):
        d = X - self.c
        return d / np.maximum(np.linalg.norm(d, axis=1), 1e-12)[:, None]

    def geom(self):
        return Geom.Geom_SphericalSurface(gp_Ax3(P(self.c), D(self.a), D(self.x)), self.r)


class Torus(Rev):
    kind = "torus"

    def __init__(self, a, c, R, r):
        self.a, self.c, self.R, self.r = unit(a), np.asarray(c, float), float(R), float(r)

    def sd(self, X):
        r, z, _ = self.rz(X)
        return np.hypot(r - self.R, z) - self.r

    def normal(self, X):
        r, z, q = self.rz(X)
        rad = q / np.maximum(r, 1e-12)[:, None]
        v = rad * (r - self.R)[:, None] + np.outer(z, self.a)
        return v / np.maximum(np.linalg.norm(v, axis=1), 1e-12)[:, None]

    def geom(self):
        return Geom.Geom_ToroidalSurface(gp_Ax3(P(self.c), D(self.a), D(self.x)), self.R, self.r)


# ---------------------------------------------------------------- surface fitting
def circle2d(q):
    A = np.c_[2 * q, np.ones(len(q))]
    s, *_ = np.linalg.lstsq(A, (q ** 2).sum(1), rcond=None)
    return s[:2], math.sqrt(max(s[2] + s[:2] @ s[:2], 0))


def refine(make, p0, X):
    """Least-squares polish; make(params) -> surface with signed-enough dist."""
    try:
        s = least_squares(lambda p: make(p).dist(X), p0, method="trf", x_scale="jac",
                          xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=30)
        return s.x
    except Exception:
        return np.asarray(p0, float)


def snapped(make, p, X, noise, steps=(0.01, 0.001)):
    """Round linear parameters to clean values when the mesh cannot tell the difference."""
    base = make(p).dist(X).max()
    p = np.array(p, float)
    for i in range(len(p)):
        for st in steps:
            q = p.copy()
            q[i] = round(p[i] / st) * st
            if abs(q[i] - p[i]) < 10 * noise + 2e-5 and make(q).dist(X).max() <= base + noise:
                p = q
                break
    return p


def axis_line(a, C, N):
    """Point on the axis: normal lines of a surface of revolution all cross it."""
    x, y = frame(a)
    d = np.c_[N @ x, N @ y]
    c = np.c_[C @ x, C @ y]
    A = np.c_[-d[:, 1], d[:, 0]]
    s, *_ = np.linalg.lstsq(A, d[:, 0] * c[:, 1] - d[:, 1] * c[:, 0], rcond=None)
    return s[0] * x + s[1] * y


def fit(kind, X, C, N, noise, final=False, polish=False, hints=()):
    """Fit one surface to vertices X, patch centroids C, patch normals N.

    hints are directions seen elsewhere on the part. A small, coarse patch says little about its own
    axis, so a hinted axis close to the fitted one is preferred when it explains the points as well.
    """
    if kind == "sphere":
        A = np.c_[2 * X, np.ones(len(X))]
        s, _, rk, _ = np.linalg.lstsq(A - A.mean(0) * 0, (X ** 2).sum(1), rcond=1e-10)
        if rk < 4:
            return None
        r = math.sqrt(max(s[3] + s[:3] @ s[:3], 0))
        if final:
            mk = lambda p: Sphere(p[:3], p[3])
            return mk(snapped(mk, refine(mk, [*s[:3], r], X), X, noise))
        return Sphere(s[:3], r)

    if kind == "cylinder":
        a = np.linalg.eigh(N.T @ N)[1][:, 0]
    elif kind == "cone":
        M = N - N.mean(0)
        a = np.linalg.eigh(M.T @ M)[1][:, 0]
        if abs((N @ a).mean()) < 1e-3:
            return None
    else:
        o, s = C.mean(0), max(np.ptp(C, axis=0).max(), 1e-9)
        c = (C - o) / s
        L = np.c_[np.cross(c, N), N]
        a = np.linalg.svd(L, full_matrices=False)[2][-1][:3]
        if np.linalg.norm(a) < 1e-6:
            return None
    e = snap_axis(unit(a))
    best = None
    for ax in ([e] if e is not None else []) + [unit(a)]:
        s = _fit_axis(kind, ax, X, C, N, noise, final, ax is e, polish)
        if s is None:
            continue
        err = s.dist(X).max()
        if best is None or err < best[0] - 2 * noise:
            best = (err, s)
    if best is not None and (polish or kind == "torus") and len(hints):
        a, err = best[1].a, best[0]
        off = np.linalg.norm(np.cross(hints, a), axis=1)
        for i in np.argsort(off)[:2]:
            if 1e-9 < off[i] < 0.35:
                s = _fit_axis(kind, hints[i], X, C, N, noise, final, True, polish)
                if s is not None and s.dist(X).max() <= max(1.5 * err, 3 * noise):
                    return s
    return best and best[1]


def _fit_axis(kind, a, X, C, N, noise, final, exact, polish):
    x, y = frame(a)
    world = exact and np.abs(a).max() == 1
    if world:                       # keep world-aligned coordinates so snapping is meaningful
        i = int(np.argmax(np.abs(a)))
        x, y = np.eye(3)[(i + 1) % 3], np.eye(3)[(i + 2) % 3]
    base = a * (X @ a).mean() if not world else np.zeros(3)

    def tilt(p):
        return a if exact or len(p) < 2 else unit(a + p[0] * x + p[1] * y)

    if kind == "cylinder":
        c, r = circle2d(np.c_[X @ x, X @ y])
        mk = lambda p: Cylinder(tilt(p[3:]), base + p[0] * x + p[1] * y, p[2])
        p = [c[0], c[1], r]
    elif kind == "cone":
        c = axis_line(a, C, N)
        z = X @ a
        r = np.linalg.norm(X - c - np.outer(z, a), axis=1)
        z0 = z.mean()
        if np.ptp(z) < 1e-9:
            return None
        k, r0 = np.polyfit(z - z0, r, 1)
        if abs(k) < 1e-3 or abs(k) > 1e3:
            return None
        o = a * z0
        base = np.zeros(3) + o
        mk = lambda p: Cone(tilt(p[4:]), base + p[0] * x + p[1] * y, p[2], p[3])
        p = [c @ x, c @ y, r0, k]
    else:
        c = axis_line(a, C, N)
        z = X @ a
        r = np.linalg.norm(X - c - np.outer(z, a), axis=1)
        q, rm = circle2d(np.c_[r, z])
        if not (0 < rm < q[0] * 0.999):
            return None
        mk = lambda p: Torus(tilt(p[5:]), a * p[2] + p[0] * x + p[1] * y, p[3], p[4])
        p = [c @ x, c @ y, q[1], q[0], rm]
    n = len(p)
    if final or polish or kind == "torus":
        p = refine(mk, p + ([] if exact else [0, 0]), X)
        if final:
            keep = [i for i in range(n) if not (kind == "cone" and i in (2, 3))]
            if world:
                full = p.copy()

                def sub(q):
                    f = full.copy()
                    f[keep] = q
                    return mk(f)
                full[keep] = snapped(sub, full[keep], X, noise)
                p = full
            else:
                full = p.copy()
                j = {"cylinder": [2], "torus": [3, 4], "cone": []}[kind]

                def sub(q):
                    f = full.copy()
                    f[j] = q
                    return mk(f)
                if j:
                    full[j] = snapped(sub, full[j], X, noise)
                p = full
    return mk(p)


# ---------------------------------------------------------------- segmentation
class Mesh:
    def __init__(self, V, F):
        self.V, self.F = V, F
        t = V[F]
        cr = np.cross(t[:, 1] - t[:, 0], t[:, 2] - t[:, 0])
        L = np.linalg.norm(cr, axis=1)
        self.area = L / 2
        self.fn = cr / np.maximum(L, 1e-300)[:, None]
        edge = np.linalg.norm(t - np.roll(t, 1, axis=1), axis=2).max(1)
        self.height = L / np.maximum(edge, 1e-300)
        self.he = {}                                  # directed edge -> face
        for f, (a, b, c) in enumerate(F.tolist()):
            self.he[a, b] = self.he[b, c] = self.he[c, a] = f
        self.nb = [[self.he[b, a], self.he[c, b], self.he[a, c]] for a, b, c in F.tolist()]
        self.diag = float(np.linalg.norm(np.ptp(V, axis=0)))


def planar_patches(m, noise):
    """Merge coplanar triangles. Returns patch label per face."""
    lab = np.full(len(m.F), -1)
    tol = 4 * noise
    # angle that rounding noise can cause; tiny triangles tilt more
    cosl = np.cos(np.clip(4 * noise / np.maximum(m.height, 1e-300), 2e-4, 1.5))
    k = 0
    for seed in np.argsort(-m.area):
        if lab[seed] >= 0:
            continue
        lab[seed] = k
        n, p = m.fn[seed], m.V[m.F[seed][0]]
        dq = deque([seed])
        while dq:
            for g in m.nb[dq.popleft()]:
                if lab[g] >= 0:
                    continue
                if np.abs((m.V[m.F[g]] - p) @ n).max() > tol:
                    continue
                if m.fn[g] @ n < cosl[g]:
                    continue
                lab[g] = k
                dq.append(g)
        k += 1
    return lab


class Patches:
    def __init__(self, m, lab):
        self.n = lab.max() + 1
        self.faces = [[] for _ in range(self.n)]
        for f, l in enumerate(lab):
            self.faces[l].append(f)
        self.V = [np.unique(m.F[fs]) for fs in self.faces]
        self.area = np.array([m.area[fs].sum() for fs in self.faces])
        self.N = np.array([unit((m.fn[fs] * m.area[fs][:, None]).sum(0)) for fs in self.faces])
        self.C = np.array([m.V[v].mean(0) for v in self.V])
        t = m.V[m.F]                                # points where chords sag most
        mids = np.stack([t.mean(1), (t[:, 0] + t[:, 1]) / 2, (t[:, 1] + t[:, 2]) / 2, (t[:, 2] + t[:, 0]) / 2], 1)
        self.mid = [mids[fs].reshape(-1, 3) for fs in self.faces]
        self.dirs = [np.eye(3)[i] for i in range(3)]    # directions of the main flats
        for i in np.argsort(-self.area)[:40]:
            if len(self.dirs) < 12 and all(np.linalg.norm(np.cross(d, self.N[i])) > 1e-3 for d in self.dirs):
                self.dirs.append(self.N[i])
        self.dirs = np.array(self.dirs)
        self.nb = [set() for _ in range(self.n)]
        for f in range(len(m.F)):
            for g in m.nb[f]:
                a, b = lab[f], lab[g]
                if a != b and self.N[a] @ self.N[b] > math.cos(1.6 * MAX_STEP):
                    self.nb[a].add(int(b))


KINDS = ("cylinder", "cone", "sphere", "torus")


def fits(m, pt, s, i, tol):
    """Patch i lies on surface s. Returns orientation sign (+1 outward, -1 inward) or 0."""
    X = m.V[pt.V[i]]
    if s.dist(X).max() > tol:
        return 0
    ruled = s.kind in ("cylinder", "cone")
    # a flat whose rim touches the surface (disc inside a fillet) sags too much to be a chord
    rad = s.rz(X)[0].max() * math.hypot(1, s.k) if s.kind == "cone" else s.r
    if s.dist(pt.mid[i]).max() > (0.05 if ruled else 0.19) * rad + tol:
        return 0
    lim = math.sin(MAX_STEP / 2 * 1.1) if ruled else 0.6
    if s.kind == "cone":                        # the apex has no normal
        X = X[s.rz(X)[0] > 1e-3 * s.rz(X)[0].max()]
    n = s.normal(X) @ pt.N[i]
    if np.abs(n).min() < math.sqrt(1 - lim * lim):
        return 0
    return 1 if n.min() > 0 else (-1 if n.max() < 0 else 0)


def grow(m, pt, kind, seed, free, tol, noise):
    """Grow a surface from seed patches; returns (surface, sign, patches) or None."""
    reg = list(seed)
    last = 0
    s = None
    while len(reg) > last:
        last = len(reg)
        sub = reg if len(reg) <= 400 else [reg[i] for i in np.linspace(0, len(reg) - 1, 400).astype(int)]
        s = fit(kind, m.V[np.unique(np.concatenate([pt.V[i] for i in sub]))], pt.C[sub], pt.N[sub], noise, hints=pt.dirs)
        if s is None:
            return None
        X = m.V[np.unique(np.concatenate([pt.V[i] for i in sub]))]
        if kind != "sphere" and len(X) >= 8 and s.dist(X).max() > tol / 4:
            s = fit(kind, X, pt.C[sub], pt.N[sub], noise, polish=True, hints=pt.dirs) or s
        sg = {fits(m, pt, s, i, tol) for i in seed}
        if len(sg) != 1 or 0 in sg:
            return None
        sg = sg.pop()
        seen, dq, new = set(seed), deque(seed), list(seed)
        target = max(4 * last, 12)
        while dq and len(new) < target:
            for j in pt.nb[dq.popleft()]:
                if j not in seen and free[j]:
                    seen.add(j)
                    if fits(m, pt, s, j, tol) == sg:
                        new.append(j)
                        dq.append(j)
        if len(new) <= last:
            break
        reg = new
    if kind in ("cylinder", "cone"):
        # flats next to a curve share its corner points; their angular width gives them away
        x, y = frame(s.a)
        w = []
        for i in reg:
            q = m.V[pt.V[i]] - s.c
            q = np.c_[q @ x, q @ y]
            r = np.linalg.norm(q, axis=1)
            q = q[r > 1e-3 * r.max()]
            t = np.arctan2(q[:, 1], q[:, 0])
            w.append(np.ptp((t - t[0] + math.pi) % TWO_PI))
        w = np.array(w)
        keep = w <= 2.2 * np.percentile(w, 50 if len(w) < 10 else 80)
        if not keep.all():
            reg = [i for i, k in zip(reg, keep) if k]
    return s, sg, reg


def interior(m, pt, reg):
    """Number of mesh vertices completely surrounded by the region."""
    fs = [f for i in reg for f in pt.faces[i]]
    inside = set(fs)
    rim = set()
    for f in fs:
        t = m.F[f].tolist()
        for (u, v), g in zip(((t[0], t[1]), (t[1], t[2]), (t[2], t[0])), m.nb[f]):
            if g not in inside:
                rim |= {u, v}
    return len(set(np.unique(m.F[fs]).tolist()) - rim)


def hypothesis(m, pt, i, free, tol, noise):
    """Best curved surface through patch i, or None."""
    nb = [j for j in pt.nb[i] if free[j]]
    best = None

    def offer(kind, seed):
        nonlocal best
        g = grow(m, pt, kind, seed, free, tol, noise)
        if g is None:
            return
        s, sg, reg = g
        if kind in ("sphere", "torus") and interior(m, pt, reg) < (2 if kind == "sphere" else 1):
            return                          # one ring of strips says nothing about curvature along it
        if kind == "torus":                 # any three coaxial circles fit a torus; ask for four
            r, z, _ = s.rz(m.V[np.unique(np.concatenate([pt.V[q] for q in reg]))])
            if len(np.unique(np.round(np.arctan2(z, r - s.R), 2))) < 4:
                return
        # simpler surfaces win ties: a single ring of strips also fits cones and spheres
        score = len(reg) - 0.5 * KINDS.index(kind)
        if best is None or score > best[0]:
            best = (score, kind, s, sg, reg)

    pairs = [(j, k) for a, j in enumerate(nb) for k in nb[a + 1:]][:10]
    if not pairs:
        pairs = [(j, k) for j in nb for k in pt.nb[j] if free[k] and k != i][:6]
    for j, k in pairs:
        for kind in ("cylinder", "cone"):
            if best is None or best[0] < 12:
                offer(kind, [i, j, k])
    small = [j for j in nb if len(pt.V[j]) <= 4]
    if len(small) >= 2 and len(pt.V[i]) <= 4:
        offer("sphere", [i, *small[:2]])
        ring = {i, *small}
        for j in small:
            ring |= {k for k in pt.nb[j] if free[k] and len(pt.V[k]) <= 4}
        for kind in ("cylinder", "cone", "torus"):
            if best is not None and best[0] >= 12 and best[1] in ("sphere", kind):
                continue
            rg = list(ring)
            for _ in range(4):              # drop outliers, e.g. strips of a tangent cylinder
                X = m.V[np.unique(np.concatenate([pt.V[q] for q in rg]))]
                if len(X) < 8:
                    break
                s = fit(kind, X, pt.C[rg], pt.N[rg], noise, polish=True, hints=pt.dirs)
                if s is None:
                    break
                d = np.array([s.dist(m.V[pt.V[q]]).max() for q in rg])
                if d.max() <= tol:
                    offer(kind, rg)
                    break
                rg = [q for q, e in zip(rg, d) if e <= max(np.median(d), tol)]
    if best is None or len(best[4]) < dict(cylinder=3, cone=4).get(best[1], 6):
        return None
    _, kind, s, sg, reg = best
    if sum(len(pt.V[q]) > 3 for q in reg) < 3 and len(reg) < 12:
        return None                            # a few loose triangles fit almost anything
    X = m.V[np.unique(np.concatenate([pt.V[q] for q in reg]))]
    s2 = fit(kind, X, pt.C[reg], pt.N[reg], noise, final=True)
    if s2 is not None and s2.dist(X).max() <= max(tol, s.dist(X).max()):
        s = s2
    # a real curve needs more points than the surface has freedoms
    if len(X) < {"cylinder": 8, "cone": 8, "sphere": 6, "torus": 9}[kind]:
        return None
    n = unit(pt.N[reg].T @ pt.area[reg])
    if np.ptp(X @ n) < 4 * tol and np.linalg.norm(pt.N[reg].T @ pt.area[reg]) > 0.9 * pt.area[reg].sum():
        return None                             # bends less than the tolerance: call it flat
    if kind == "cone" and not 0.017 < s.k < 57:     # 1 to 89 degrees
        return None
    return s, sg, reg


def find_twins(m, pt, free, curved, tol):
    """Look for more pieces of surfaces already found, such as the far side of a cut hole."""
    for s, sg, _ in list(curved):
        near = np.nonzero(free & (s.dist(pt.C) < 0.2 * (s.r if s.kind != "cone" else np.abs(s.rz(pt.C)[0]))))[0]
        left = {int(i) for i in near if pt.nb[i] and fits(m, pt, s, i, tol) == sg}
        while left:
            reg = [left.pop()]
            for i in reg:
                for j in pt.nb[i] & left:
                    left.discard(j)
                    reg.append(j)
            if len(reg) >= 4:
                free[reg] = False
                curved.append((s, sg, reg))
    return curved


def settle_borders(m, pt, curved, tol):
    """Where two curved surfaces meet, give each patch to the one its chords hug best."""
    if len(curved) < 2:
        return curved
    own = np.full(pt.n, -1)
    for g, (_, _, reg) in enumerate(curved):
        own[reg] = g
    sag = lambda g, i: curved[g][0].dist(pt.mid[i]).max()
    for _ in range(4):
        moved = 0
        for i in np.nonzero(own >= 0)[0]:
            g = own[i]
            for h in {int(own[j]) for j in pt.nb[i]} - {-1, int(g)}:
                if fits(m, pt, curved[h][0], i, tol) == curved[h][1] and sag(h, i) < 0.8 * sag(own[i], i):
                    own[i] = h
                    moved += 1
        if not moved:
            break
    return [(s, sg, np.nonzero(own == g)[0].tolist()) for g, (s, sg, _) in enumerate(curved) if (own == g).any()]


def align_axes(m, pt, curved, noise):
    """Give parallel features exactly parallel axes.

    Each axis is fitted on its own and comes out a hair off, so a hole is not quite square to its
    face and their shared circle fits neither. Use the best-known direction wherever the mesh
    cannot tell the difference.
    """
    known = [(np.inf, e) for e in np.eye(3)]        # (reliability, direction)
    for i in np.argsort(-pt.area)[:200]:
        X = m.V[pt.V[i]]
        sv, n = np.linalg.svd(X - X.mean(0), full_matrices=False)[1:]
        if len(X) > 2 and sv[1] > 1e4 * noise:
            known.append((sv[1] / math.sqrt(len(X)), n[2]))
    for s, _, reg in curved:
        if s.kind != "sphere":
            X = m.V[np.unique(np.concatenate([pt.V[i] for i in reg]))]
            known.append((float(np.ptp(X @ s.a)), s.a))
    known.sort(key=lambda k: -k[0])
    dirs = np.array([d for _, d in known])
    out = []
    for s, sg, reg in curved:
        if s.kind != "sphere" and np.abs(s.a).max() < 1:
            X = m.V[np.unique(np.concatenate([pt.V[i] for i in reg]))]
            for d in dirs[np.linalg.norm(np.cross(dirs, s.a), axis=1) < 3e-4][:4]:
                d = d if d @ s.a > 0 else -d
                q = _fit_axis(s.kind, unit(d), X, pt.C[reg], pt.N[reg], noise, True, True, True)
                if q is not None and q.dist(X).max() <= s.dist(X).max() + noise:
                    s = q
                    break
        out.append((s, sg, reg))
    return out


def regions(m, pt, free, tol, noise, budget=60):
    """Greedy recognition. Spheres and tori are settled first, because any single row of
    their facets also fits a cylinder or cone exactly and would be stolen by it."""
    out = []
    t0 = time.time()
    order = sorted((i for i in range(pt.n) if pt.nb[i]), key=lambda i: (len(pt.V[i]) > 4, -pt.area[i]))
    waiting = np.zeros(pt.n, bool)
    ruled = []
    stop = ""

    def scan(seeds, commit_all):
        nonlocal stop
        miss = 0
        for i in seeds:
            if not free[i] or waiting[i]:
                continue
            if miss > 400 or time.time() - t0 > budget:
                stop = "shape looks free-form" if miss > 400 else f"over {budget:.0f}s, raise --budget"
                return
            h = hypothesis(m, pt, i, free, tol, noise)
            if h is None:
                miss += 1
                continue
            miss = 0
            if commit_all or h[0].kind in ("sphere", "torus"):
                free[h[2]] = False
                out.append(h)
            else:
                waiting[h[2]] = True
                ruled.append(h)

    scan(order, False)
    waiting[:] = False
    for h in sorted(ruled, key=lambda h: -len(h[2])):
        if free[h[2]].all():
            free[h[2]] = False
            out.append(h)
    if not stop:
        scan([i for h in ruled for i in h[2]], True)
    return out, stop


# ---------------------------------------------------------------- B-rep construction
class Region:
    __slots__ = ("s", "sign", "patches", "faces", "group", "cuts")

    def __init__(self, s, sign, patches, faces, group, cuts=()):
        self.s, self.sign, self.patches, self.faces, self.group = s, sign, patches, faces, group
        self.cuts = cuts


def plane_region(m, pt, i, noise, axes):
    X = m.V[pt.V[i]]
    n = pt.N[i]
    c = X.mean(0)
    if len(X) > 3 and np.abs((X - c) @ n).max() > noise:
        n2 = np.linalg.svd(X - c, full_matrices=False)[2][-1]
        n = n2 if n2 @ n > 0 else -n2
    e = snap_axis(n, 1e-4)
    near = [] if e is None else [e]
    if len(axes):                               # square to a hole or boss, if it can be
        near += list(axes[np.linalg.norm(np.cross(axes, n), axis=1) < 3e-4][:4])
    base = max(noise, np.abs((X - c) @ n).max()) * 2
    for e in near:
        e = e * np.sign(e @ n)
        if np.abs((X - c) @ e).max() <= base:
            n = e
            break
    return Region(Plane(n, c), 1, [i], pt.faces[i], None)


def split_edges(V, F, own, edges, points):
    """Insert a vertex on each listed mesh edge; both neighboring triangles are divided."""
    F = [list(t) for t in F]
    own = list(own)
    he = {}
    for f, (a, b, c) in enumerate(F):
        he[a, b] = he[b, c] = he[c, a] = f
    n = len(V)
    for w, (u, v) in enumerate(edges, n):
        for a, b in ((u, v), (v, u)):
            f = he.pop((a, b))
            c = next(x for x in F[f] if x != a and x != b)
            g = len(F)
            F[f] = [a, w, c]
            F.append([w, b, c])
            own.append(own[f])
            he[a, w] = he[w, c] = he[c, a] = f
            he[w, b] = he[b, c] = he[c, w] = g
    return np.vstack([V, points]) if len(points) else V, np.array(F), np.array(own)


def cut_mesh(V, F, own, gid, n, p, surf_of, noise):
    """Cut region gid of the mesh along a plane; new points go onto the true surfaces."""
    fs = np.nonzero(own == gid)[0]
    h = (V - p) @ n
    h[np.abs(h) < 8 * noise + 1e-9] = 0
    s = surf_of(gid)
    owner = {}
    for f in range(len(F)):
        a, b, c = F[f]
        owner[a, b] = owner[b, c] = owner[c, a] = own[f]
    E, X = [], []
    seen = set()
    for f in fs:
        t = F[f].tolist()
        for u, v in zip(t, t[1:] + t[:1]):
            k = (min(u, v), max(u, v))
            if k in seen or h[u] * h[v] >= 0:
                continue
            seen.add(k)
            x = (V[u] + (V[v] - V[u]) * h[u] / (h[u] - h[v]))[None]
            others = {int(owner[u, v]), int(owner[v, u])}
            T = [surf_of(o) for o in others]
            if len(T) == 1:
                x = s.project(x)
            else:                               # Newton: on both surfaces and on the cut plane
                for _ in range(12):
                    J = np.array([T[0].normal(x)[0], T[1].normal(x)[0], n])
                    r = np.array([T[0].sd(x)[0], T[1].sd(x)[0], (x[0] - p) @ n])
                    if np.abs(r).max() < 1e-10:
                        break
                    x = x - np.linalg.lstsq(J, r, rcond=1e-6)[0]
            E.append(k)
            X.append(x[0])
    return split_edges(V, F, own, E, np.array(X).reshape(-1, 3))


def best_cut(V, ids, s, noise, earlier):
    """Plane through the axis that passes through boundary vertices and has few near misses.

    Features on one axis share a cut where possible. Their halves then line up, and merging them
    again leaves plain full circles; a stray corner on such a circle can make a cone undrawable.
    """
    x, y = frame(s.a)
    q = V[ids] - s.c
    qx, qy = q @ x, q @ y
    r = np.hypot(qx, qy)
    ok = r > 1e-6
    t = np.unique(np.round(np.arctan2(qy, qx)[ok] % math.pi, 7))
    if len(t) > 90:
        t = t[np.linspace(0, len(t) - 1, 90).astype(int)]
    best = None
    shared = [math.atan2(-n @ x, n @ y) % math.pi for c, n in earlier
              if abs(n @ s.a) < 1e-6 and abs((s.c - c) @ n) < 20 * noise + 1e-6
              and np.linalg.norm(np.cross(s.c - c, s.a)) < 20 * noise + 1e-6]
    for i, a in enumerate([*shared, *t]):
        h = np.abs(qy * math.cos(a) - qx * math.sin(a))
        on = (h < 8 * noise + 1e-9)
        near = (~on & (h < 0.03 * r.max())).sum()
        sc = (near, -on.sum())
        if i < len(shared) and near == 0:
            best = (sc, a)
            break
        if best is None or sc < best[0]:
            best = (sc, a)
    a = best[1]
    return math.cos(a) * y - math.sin(a) * x


def sphere_frame(s, X):
    """Poles and seam as far as possible from the patch."""
    u = unit_rows(X - s.c)
    k = np.arange(400) + 0.5                    # Fibonacci directions
    ph, z = k * 2.399963229728653, 1 - k / 400
    A = np.c_[np.sqrt(1 - z * z) * np.cos(ph), np.sqrt(1 - z * z) * np.sin(ph), z]
    A = np.vstack([np.eye(3), A])
    s.a = A[np.argmin(np.abs(u @ A.T).max(0).round(2))]
    x, y = frame(s.a)
    t = np.sort(np.arctan2(u @ y, u @ x))
    g = np.diff(np.r_[t, t[0] + TWO_PI])
    i = int(np.argmax(g))
    c = t[i] + g[i] / 2
    s.x = math.cos(c) * x + math.sin(c) * y


def unit_rows(A):
    return A / np.maximum(np.linalg.norm(A, axis=1), 1e-300)[:, None]


def split_regions(m, pt, curved, noise):
    """Cut wrapped regions so that no face needs a seam. Returns (mesh, regions)."""
    used = {i for _, _, reg in curved for i in reg}
    base = [(s, sg, gid) for gid, (s, sg, _) in enumerate(curved)]
    own = np.empty(len(m.F), int)
    for gid, (_, _, reg) in enumerate(curved):
        own[[f for i in reg for f in pt.faces[i]]] = gid
    axes = np.array([s.a for s, _, _ in curved if s.kind != "sphere"]).reshape(-1, 3)
    for i in range(pt.n):
        if i not in used:
            r = plane_region(m, pt, i, noise, axes)
            own[pt.faces[i]] = len(base)
            base.append((r.s, 1, None))
    V, F = m.V, m.F
    cuts = defaultdict(list)
    earlier = []
    surf_of = lambda o: base[o][0]
    for gid, (s, sg, _) in enumerate(curved):
        if s.kind in ("sphere", "torus") and (own == gid).all():
            continue                            # complete ball or ring, no edges at all
        ids = np.unique(F[own == gid])
        if s.kind == "sphere":
            fs = np.nonzero(own == gid)[0]
            c = V[F[fs]].mean(1) - s.c
            ar = np.linalg.norm(np.cross(V[F[fs, 1]] - V[F[fs, 0]], V[F[fs, 2]] - V[F[fs, 0]]), axis=1)
            tot = (unit_rows(c) * ar[:, None]).sum(0)
            d = unit(tot)
            if (unit_rows(V[ids] - s.c) @ d).min() > 0.5:
                continue
            s.a = snap_axis(d) if snap_axis(d) is not None else d
        else:
            x, y = frame(s.a)
            q = V[F[own == gid]].mean(1) - s.c
            t = np.sort(np.arctan2(q @ y, q @ x))
            g = np.diff(np.r_[t, t[0] + TWO_PI]).max()
            if TWO_PI - g < math.radians(200):
                if s.kind == "torus":
                    z = (V[ids] - s.c) @ s.a
                    r = s.rz(V[ids])[0]
                    if z.min() < -8 * noise and z.max() > 8 * noise and r[np.abs(z).argmin()] > s.R:
                        cuts[gid].append((s.a, s.c))
                        V, F, own = cut_mesh(V, F, own, gid, s.a, s.c, surf_of, noise)
                continue
            if s.kind == "torus":
                z = (V[ids] - s.c) @ s.a
                if z.min() < -8 * noise and z.max() > 8 * noise:
                    cuts[gid].append((s.a, s.c))
                    V, F, own = cut_mesh(V, F, own, gid, s.a, s.c, surf_of, noise)
        n = best_cut(V, ids, s, noise, earlier)
        earlier.append((s.c, n))
        cuts[gid].append((n, s.c))
        V, F, own = cut_mesh(V, F, own, gid, n, s.c, surf_of, noise)
    m2 = Mesh(V, F)
    out = []
    for gid, (s, sg, group) in enumerate(base):
        fs = np.nonzero(own == gid)[0]
        C = V[F[fs]].mean(1)
        key = np.zeros(len(fs), int)
        for n, p in cuts.get(gid, []):
            key = key * 2 + ((C - p) @ n > 0)
        lab = dict(zip(fs.tolist(), key.tolist()))
        while lab:                              # connected pieces
            f0, k = lab.popitem()
            comp, dq = [f0], deque([f0])
            while dq:
                for g in m2.nb[dq.popleft()]:
                    if lab.get(g) == k:
                        del lab[g]
                        comp.append(g)
                        dq.append(g)
            s2 = object.__new__(type(s))
            s2.__dict__.update(s.__dict__)
            X = V[np.unique(F[comp])]
            if s.kind == "sphere":
                sphere_frame(s2, X)
            elif s.kind != "plane":             # seam in the middle of the widest gap
                x, y = frame(s.a)
                q = V[F[comp]].mean(1) - s.c
                t = np.sort(np.arctan2(q @ y, q @ x))
                g = np.diff(np.r_[t, t[0] + TWO_PI])
                i = int(np.argmax(g))
                c = t[i] + g[i] / 2
                s2.x = math.cos(c) * x + math.sin(c) * y
            out.append(Region(s2, sg, [], comp, group, [Plane(n, p) for n, p in cuts.get(gid, [])]))
    return m2, out


def meet(S, x):
    """Point near x that lies on all the surfaces S, with the worst distance before and after."""
    gap = lambda x: np.array([s.sd(x[None])[0] for s in S])
    g0 = g = np.abs(gap(x)).max()
    best = x = x.copy()
    for _ in range(8):
        if g < 1e-11:
            break
        J = np.array([s.normal(x[None])[0] for s in S])
        x = x - np.linalg.lstsq(J, gap(x), rcond=1e-3)[0]
        h = np.abs(gap(x)).max()
        if not h < g:
            break
        best, g = x, h
    return best, g0, g


def true_corners(m, regs, noise):
    """Move the rim points of curved faces onto the exact intersection of the faces that meet there.

    STL rounding leaves them a few microns off. That is harmless in size, but where an edge runs
    almost along a curve it is enough to make the two cross beside the corner instead of at it.
    Where a surface was cut in halves, the points also go exactly onto the cut. A seam that is off
    by even 1e-7 mm can leave the merged face undrawable at fine display settings.
    """
    around = defaultdict(set)
    for i, r in enumerate(regs):
        for v in np.unique(m.F[r.faces]).tolist():
            around[v].add(i)
    V = m.V.copy()
    for v, ids in around.items():
        if len(ids) < 2 or all(regs[i].s.kind == "plane" for i in ids):
            continue
        S = [regs[i].s for i in ids]
        tips = [s.c - s.r0 / s.k * s.a for s in S if s.kind == "cone"]
        near = [t for t in tips if np.linalg.norm(t - V[v]) < 20 * noise / min(s.k for s in S if s.kind == "cone")]
        if near:                                # a cone has no normal at its tip
            V[v] = near[0]
            continue
        halves = defaultdict(list)
        for i in ids:
            if regs[i].group is not None:
                halves[regs[i].group].append(regs[i])
        seams = [c for h in halves.values() if len(h) > 1 for c in h[0].cuts if abs(c.sd(V[v][None])[0]) < 8 * noise + 1e-9]
        x, g0, g = meet(S + seams, V[v])
        if seams and g > 1e-9:                  # cuts of different surfaces can disagree a little
            x, g0, g = meet(S, V[v])
        if np.linalg.norm(x - V[v]) <= max(20 * noise, 3 * g0):
            V[v] = x
    m.V = V


class Builder:
    def __init__(self, m, regs, tol, noise, slack=1e-6):
        self.m, self.regs, self.tol, self.noise, self.slack = m, regs, tol, noise, slack
        self.B = BRep.BRep_Builder()
        self.lab = np.empty(len(m.F), int)
        for i, r in enumerate(regs):
            self.lab[r.faces] = i
        self.vert, self.vtol, self.edges = {}, {}, {}
        self.curves = defaultdict(int)

    # -- topology from the mesh
    def loops(self, i):
        """Boundary loops of region i as directed vertex lists."""
        m, lab = self.m, self.lab
        nxt = {}
        for f in self.regs[i].faces:
            a, b, c = m.F[f].tolist()
            for u, v, w in ((a, b, c), (b, c, a), (c, a, b)):
                if lab[m.he[v, u]] == i:
                    continue
                g, x = f, w                     # rotate about v inside the region
                while lab[m.he[x, v]] == i:
                    g = m.he[x, v]
                    x = next(t for t in m.F[g].tolist() if t != v and t != x)
                nxt[u, v] = (v, x)
        out = []
        while nxt:
            e0 = next(iter(nxt))
            e, lp = e0, []
            while True:
                lp.append(e[0])
                e = nxt.pop(e)
                if e == e0:
                    break
            out.append(lp)
        return out

    def vertex(self, v):
        if v not in self.vert:
            t = _T.TopoDS_Vertex()
            self.B.MakeVertex(t, P(self.m.V[v]), self.slack)
            self.vert[v], self.vtol[v] = t, self.slack
        return self.vert[v]

    def edge(self, i, j, chain):
        """Shared edge for a chain of mesh vertices between regions i and j."""
        lo, hi = chain[0], chain[-1]
        key = tuple(chain)
        if key in self.edges:
            return self.edges[key], True
        if key[::-1] in self.edges:
            return self.edges[key[::-1]], False
        if lo == hi:                            # closed: match any rotation
            k2 = (min(i, j), max(i, j), frozenset(chain))
            if k2 in self.edges:
                e, ch = self.edges[k2]
                a = ch.index(chain[1])
                return e, a == 1 if len(ch) > 3 else True
        c, t0, t1, name = self.curve(self.regs[i].s, self.regs[j].s, self.m.V[list(chain)], lo == hi)
        self.curves[name] += 1
        e = _T.TopoDS_Edge()
        self.B.MakeEdge(e, c, 1e-6)
        for v, t, o in ((lo, t0, TopAbs.TopAbs_FORWARD), (hi, t1, TopAbs.TopAbs_REVERSED)):
            tv = self.vertex(v)
            gap = np.linalg.norm(arr(c.Value(t)) - self.m.V[v]) * 1.01 + 1e-7
            if gap > self.vtol[v]:
                self.vtol[v] = gap
                self.B.UpdateVertex(tv, gap)
            self.B.Add(e, tv.Oriented(o))
        self.B.Range(e, t0, t1)
        # honest tolerance: how far the curve strays from both surfaces
        ts = np.linspace(t0, t1, 17)
        S = np.array([arr(c.Value(float(t))) for t in ts])
        dev = max(self.regs[i].s.dist(S).max(), self.regs[j].s.dist(S).max())
        if dev > 1e-6:
            self.B.UpdateEdge(e, float(dev * 1.05))
            for v in {lo, hi}:
                if dev * 1.06 > self.vtol[v]:
                    self.vtol[v] = dev * 1.06
                    self.B.UpdateVertex(self.vert[v], float(dev * 1.06))
        self.edges[key] = e
        if lo == hi:
            self.edges[min(i, j), max(i, j), frozenset(chain)] = (e, list(chain))
        self.maxdev = max(getattr(self, "maxdev", 0), dev)
        return e, True

    # -- geometry of one edge
    def curve(self, A, B, X, closed):
        tol, eps = self.tol, max(self.noise * 5, 1e-7)
        both = lambda S: max(A.dist(S).max(), B.dist(S).max())
        d = X[-1] - X[0]
        L = np.linalg.norm(d)

        def line():
            return Geom.Geom_Line(P(X[0]), D(d)), 0.0, float(L), "line"

        def conic(ctr, n, r, r2=None, major=None):
            x = unit(X[0] - ctr) if major is None else major
            x = unit(x - (x @ n) * n)
            for nn in (n, -n):
                y = np.cross(nn, x)
                q = X - ctr
                t = np.arctan2(q @ y / (r2 or r), q @ x / r)
                t0 = t[0]
                t = (t - t0) % TWO_PI
                t[0] = 0
                if closed:
                    t[-1] = TWO_PI
                elif len(X) == 2 and t[1] > math.pi:
                    continue
                t[1:][t[1:] > TWO_PI - 1e-9] = 0 if not closed else TWO_PI
                if (np.diff(t) > 0).all():
                    ax = gp_Ax2(P(ctr), D(nn), D(x))
                    if r2 is None:
                        g = Geom.Geom_Circle(gp_Circ(ax, float(r)))
                    else:
                        g = Geom.Geom_Ellipse(gp_Elips(ax, float(r), float(r2)))
                    S = np.array([arr(g.Value(float(v))) for v in t + t0])
                    if np.linalg.norm(S - X, axis=1).max() <= 2 * tol:
                        return g, float(t0), float(t0 + t[-1]), "circle" if r2 is None else "ellipse"
            return None

        if A.kind == B.kind == "plane":
            if not closed:
                return line()
        if not closed:
            u = d / L
            off = np.linalg.norm((X - X[0]) - np.outer((X - X[0]) @ u, u), axis=1).max()
            mid = X[0] + np.outer(np.linspace(0, 1, 9), d)
            if off <= max(eps, 1e-5) and both(mid) <= max(eps, 1e-5):
                return line()
        for S, T in ((A, B), (B, A)):
            if T.kind == "sphere" and S.kind == "plane":
                h = (S.p - T.c) @ S.n
                if abs(h) < T.r:
                    c = conic(T.c + h * S.n, S.n, math.sqrt(T.r ** 2 - h * h))
                    if c:
                        return c
            if not isinstance(S, Rev):
                continue
            if T.kind == "plane":
                same = abs(T.n @ S.a) > 1 - 1e-9
            elif T.kind == "sphere":
                w = T.c - S.c
                same = np.linalg.norm(w - (w @ S.a) * S.a) < tol
            else:
                w = T.c - S.c
                same = abs(T.a @ S.a) > 1 - 1e-9 and np.linalg.norm(w - (w @ S.a) * S.a) < tol
            if same:
                r, z, _ = S.rz(X)
                if np.ptp(z) <= 2 * tol:
                    c = conic(*self.ring(S, T, r.mean(), z.mean()))
                    if c:
                        return c
            if S.kind == "cylinder" and T.kind == "plane" and 1e-6 < abs(T.n @ S.a) < 1 - 1e-9:
                ca = T.n @ S.a
                ctr = S.c + ((T.p - S.c) @ T.n / ca) * S.a
                major = unit(S.a - ca * T.n)
                c = conic(ctr, T.n, S.r / abs(ca), S.r, major)
                if c:
                    return c
        for S in (A, B):                        # cross-section of a torus, great circle of a ball
            if S.kind == "torus":
                d = X.mean(0) - S.c
                d = unit(d - (d @ S.a) * S.a)
                n = np.cross(S.a, d)
                ctr = S.c + S.R * d
            elif S.kind == "sphere" and len(X) > 2:
                n = np.linalg.svd(X - S.c, full_matrices=False)[2][-1]
                ctr = S.c
            else:
                continue
            if np.abs((X - S.c) @ n).max() <= max(self.noise * 5, 1e-7):
                c = conic(ctr, n, S.r)
                if c and both(np.array([arr(c[0].Value(float(v))) for v in np.linspace(c[1], c[2], 9)])) <= tol:
                    return c
        if len(X) >= 3 + closed:                # any planar circle through the points
            c0 = X.mean(0)
            n = np.linalg.svd(X - c0, full_matrices=False)[2][-1]
            if np.abs((X - c0) @ n).max() <= tol:
                x, y = frame(n)
                q, r = circle2d(np.c_[(X - c0) @ x, (X - c0) @ y])
                c = conic(c0 + q[0] * x + q[1] * y, n, r) if r < 1e4 * self.m.diag else None
                if c:
                    t = np.linspace(c[1], c[2], 9)
                    if both(np.array([arr(c[0].Value(float(v))) for v in t])) <= tol:
                        return c
        if not closed and A.kind != "plane" or B.kind != "plane":
            c = self.intersection(A, B, X, closed, tol)
            if c:
                return c
        if len(X) == 2:
            return line()
        return self.spline(X, closed)

    def ring(self, S, T, r, z):
        """Circle shared by two surfaces with a common axis: center, axis, radius.

        Solved on the surfaces themselves. A radius averaged from mesh points is slightly off,
        which tilts the circle in the parameter space of a cone and can stop viewers drawing it.
        """
        n = S.a
        if T.kind == "plane":
            n = T.n
            z = (T.p - S.c) @ T.n / (S.a @ T.n)
            T = Plane(S.a, S.c + z * S.a)
        x = frame(S.a)[0]
        q = np.array([r, z], float)
        at = lambda q: (S.c + q[0] * x + q[1] * S.a)[None]
        for _ in range(12):
            X = at(q)
            g = np.array([S.sd(X)[0], T.sd(X)[0]])
            if np.abs(g).max() < 1e-13:
                break
            J = np.array([[n @ x, n @ S.a] for n in (S.normal(X)[0], T.normal(X)[0])])
            q = q - np.linalg.lstsq(J, g, rcond=1e-3)[0]
        if np.hypot(q[0] - r, q[1] - z) > 2 * self.tol:
            q = np.array([r, z])
        return S.c + q[1] * S.a, n, q[0]

    def intersection(self, A, B, X, closed, tol):
        same = A.kind == B.kind and np.allclose(A.c, B.c) if A.kind != "plane" and B.kind != "plane" else False
        if same:
            return None
        try:
            it = GeomAPI.GeomAPI_IntSS(A.geom(), B.geom(), 1e-7)
            for i in range(1, it.NbLines() + 1 if it.IsDone() else 1):
                c = it.Line(i)
                ts, bad = [], False
                for p in X:
                    pr = GeomAPI.GeomAPI_ProjectPointOnCurve(P(p), c)
                    if pr.NbPoints() == 0 or pr.LowerDistance() > 2 * tol:
                        bad = True
                        break
                    ts.append(pr.LowerDistanceParameter())
                if bad:
                    continue
                t = np.array(ts)
                if closed:
                    continue
                if c.IsPeriodic():
                    t = np.unwrap(t, period=c.Period())
                if (np.diff(t) < 0).all():
                    c2 = c.Reversed()
                    t = np.array([c.ReversedParameter(float(v)) for v in t])
                    c = c2
                if (np.diff(t) > 0).all():
                    return c, float(t[0]), float(t[-1]), "intersection"
        except Exception:
            pass
        return None

    def spline(self, X, closed):
        try:
            from OCP.collections import HArray1_gp_Pnt as H
        except ImportError:
            from OCP.TColgp import TColgp_HArray1OfPnt as H
        Y = X[:-1] if closed else X
        h = H(1, len(Y))
        for i, p in enumerate(Y):
            h.SetValue(i + 1, P(p))
        g = GeomAPI.GeomAPI_Interpolate(h, closed, 1e-7)
        g.Perform()
        c = g.Curve()
        return c, c.FirstParameter(), c.LastParameter(), "spline"

    def tip_edge(self, face, s, before, after, tip):
        """Zero-length edge that closes a cone face in parameter space at its tip."""
        y = np.cross(s.a, s.x)
        u = []
        for v in (before, after):
            q = self.m.V[v] - s.c
            u.append(math.atan2(q @ y, q @ s.x) % TWO_PI)
        e = _T.TopoDS_Edge()
        self.B.MakeEdge(e)
        g = Geom2d.Geom2d_Line(gp_Pnt2d(u[0], -s.r0 / math.sin(math.atan(s.k))),
                               gp_Dir2d(1.0 if u[1] > u[0] else -1.0, 0.0))
        self.B.UpdateEdge(e, g, face, 1e-6)
        self.B.Add(e, self.vertex(tip).Oriented(TopAbs.TopAbs_FORWARD))
        self.B.Add(e, self.vertex(tip).Oriented(TopAbs.TopAbs_REVERSED))
        self.B.Degenerated(e, True)
        self.B.Range(e, face, 0.0, abs(u[1] - u[0]))
        return e

    # -- assembly
    def build(self):
        lab, m = self.lab, self.m
        around = defaultdict(set)
        for f, t in enumerate(m.F.tolist()):
            for v in t:
                around[v].add(int(lab[f]))
        apex = {}                               # region -> mesh vertex sitting on a cone tip
        for i, r in enumerate(self.regs):
            if r.s.kind == "cone":
                ids = np.unique(m.F[r.faces])
                tip = r.s.c - r.s.r0 / r.s.k * r.s.a
                d = np.linalg.norm(m.V[ids] - tip, axis=1)
                if d.min() < 3 * self.tol:
                    apex[i] = int(ids[d.argmin()])
        tips = set(apex.values())
        faces = []
        for i, r in enumerate(self.regs):
            f = _T.TopoDS_Face()
            self.B.MakeFace(f, r.s.geom(), 1e-6)
            flip = r.sign < 0
            loops = self.loops(i)
            wires = []
            for lp in loops:
                n = len(lp)
                other = [int(lab[m.he[lp[(k + 1) % n], lp[k]]]) for k in range(n)]
                cut = [k for k in range(n) if other[k - 1] != other[k] or len(around[lp[k]]) > 2 or lp[k] in tips]
                if not cut:
                    # start closed chains at a fixed vertex so both sides agree
                    cut = [lp.index(min(lp))]
                w = _T.TopoDS_Wire()
                self.B.MakeWire(w)
                parts = []
                for a, k in enumerate(cut):
                    e = cut[(a + 1) % len(cut)]
                    ln = (e - k) % n or n
                    chain = [lp[(k + q) % n] for q in range(ln + 1)]
                    ed, fwd = self.edge(i, other[k], chain)
                    parts.append((ed, fwd))
                    if i in apex and chain[-1] == apex[i]:
                        parts.append((self.tip_edge(f, r.s, chain[-2], lp[(e + 1) % n], apex[i]), True))
                for ed, fwd in (reversed(parts) if flip else parts):
                    self.B.Add(w, ed.Oriented(TopAbs.TopAbs_FORWARD if fwd != flip else TopAbs.TopAbs_REVERSED))
                w.Closed(True)
                q = m.V[lp]
                wires.append((np.linalg.norm(np.cross(q, np.roll(q, -1, axis=0)).sum(0)), w))
            for _, w in sorted(wires, key=lambda t: -t[0]):
                self.B.Add(f, w)
            if not wires:
                ax = gp_Ax2(P(r.s.c), D(r.s.a))
                mk = (BRepPrimAPI.BRepPrimAPI_MakeSphere(ax, r.s.r) if r.s.kind == "sphere"
                      else BRepPrimAPI.BRepPrimAPI_MakeTorus(ax, r.s.R, r.s.r))
                f = cast("Face", next(explore(mk.Shape(), TopAbs.TopAbs_FACE)))
            faces.append(f.Oriented(TopAbs.TopAbs_REVERSED if flip else TopAbs.TopAbs_FORWARD))
        return faces


def add_pcurves(face, r, C):
    """Attach 2D curves to the edges of a face, all in the same turn of a periodic surface.

    C holds triangle centers of the patch; they tell on which side of the v seam a torus patch lies.
    """
    fx = ShapeFix.ShapeFix_Edge()
    f = cast("Face", face)
    s = r.s
    mid = [None if s.kind == "plane" else math.pi, None]
    if s.kind == "torus":
        rr, z, _ = s.rz(C)
        v = np.arctan2(z, rr - s.R)
        mid[1] = math.atan2(np.sin(v).mean(), np.cos(v).mean()) % TWO_PI
    for e in explore(face, TopAbs.TopAbs_EDGE):
        e = cast("Edge", e)
        if static(BRep.BRep_Tool, "Degenerated")(e):
            continue
        fx.FixAddPCurve(e, f, False, 1e-6)
        if s.kind != "plane":
            c = BRepAdaptor.BRepAdaptor_Curve2d(e, f)
            p = c.Value((c.FirstParameter() + c.LastParameter()) / 2)
            sh = [0.0 if w is None else -TWO_PI * round((x - w) / TWO_PI) for x, w in zip((p.X(), p.Y()), mid)]
            if any(sh):
                g = static(BRep.BRep_Tool, "CurveOnSurface")(e, f, 0.0, 0.0)
                g = g[0] if isinstance(g, tuple) else g
                BRep.BRep_Builder().UpdateEdge(e, g.Translated(gp_Vec2d(*sh)), f, 1e-6)
        fx.FixSameParameter(e, 0.0)


def make_solid(face_lists):
    """One solid from shells (outer first, then cavities)."""
    B = BRep.BRep_Builder()
    so = _T.TopoDS_Solid()
    B.MakeSolid(so)
    for faces in face_lists:
        sh = _T.TopoDS_Shell()
        B.MakeShell(sh)
        for f in faces:
            B.Add(sh, f)
        sh.Closed(True)
        B.Add(so, sh)
    return so


def volume(shape):
    g = GProp.GProp_GProps()
    static(BRepGProp.BRepGProp, "VolumeProperties")(shape, g)
    return g.Mass()


def undrawn(shape):
    """Number of faces that a viewer would leave out or draw only partly.

    A solid can pass every validity check and still hold such a face, so mesh it and compare areas.
    A face can draw well coarsely and vanish finely, so try normal and fine display settings.
    """
    faces = [cast("Face", f) for f in explore(shape, TopAbs.TopAbs_FACE)]
    full = []
    for f in faces:
        g = GProp.GProp_GProps()
        static(BRepGProp.BRepGProp, "SurfaceProperties")(f, g)
        full.append(abs(g.Mass()))
    bad = set()
    for part, angle in ((2e-3, 0.2), (5e-5, 0.1)):
        static(BRepTools.BRepTools, "Clean")(shape)
        BRepMesh.BRepMesh_IncrementalMesh(shape, part * extent(shape), False, angle, True)
        bad |= {i for i, f in enumerate(faces) if abs(drawn_area(f) - full[i]) > 0.1 * full[i] + 1e-9}
    static(BRepTools.BRepTools, "Clean")(shape)
    return len(bad)


def drawn_area(f):
    tr = static(BRep.BRep_Tool, "Triangulation")(f, TopLoc.TopLoc_Location())
    if tr is None or tr.NbTriangles() == 0:
        return 0.0
    X = np.array([arr(tr.Node(i)) for i in range(1, tr.NbNodes() + 1)])
    T = np.array([tr.Triangle(i).Get() for i in range(1, tr.NbTriangles() + 1)]) - 1
    return float(np.linalg.norm(np.cross(X[T[:, 1]] - X[T[:, 0]], X[T[:, 2]] - X[T[:, 0]]), axis=1).sum() / 2)


def extent(shape):
    bb = Bnd.Bnd_Box()
    static(BRepBndLib.BRepBndLib, "Add")(shape, bb)
    return float(np.linalg.norm(arr(bb.CornerMax()) - arr(bb.CornerMin())))


def unify(shape):
    """Merge the halves of split surfaces, as far as the result stays sound.

    OCCT sometimes merges two good cone halves into a face that is invalid or cannot be displayed.
    One such cone should not keep every other hole in halves, so retry with the cones left alone.
    """
    for keep_cones in (False, True):
        try:
            u = ShapeUpgrade.ShapeUpgrade_UnifySameDomain(shape, True, True, False)
            u.SetLinearTolerance(1e-4)
            u.SetAngularTolerance(1e-5)
            if keep_cones:
                for f in explore(shape, TopAbs.TopAbs_FACE):
                    f = cast("Face", f)
                    if BRepAdaptor.BRepAdaptor_Surface(f).GetType() == GeomAbs.GeomAbs_Cone:
                        for e in explore(f, TopAbs.TopAbs_EDGE):
                            u.KeepShape(e)
            u.Build()
            s = u.Shape()
            if BRepCheck.BRepCheck_Analyzer(s).IsValid() and abs(volume(s) / volume(shape) - 1) < 1e-6 and not undrawn(s):
                return s
        except Exception:
            pass
    return shape


def convert_shell(V, F, tol, noise, faceted, budget, saved=None):
    """Faces for one closed mesh component. Demotes surfaces that will not close.

    saved is the "memo" of an earlier run on the same mesh and settings; it replaces recognition.
    """
    m = Mesh(V, F)
    pt = Patches(m, planar_patches(m, noise))
    curved, stops, dropped = [], [], []
    if saved is not None:
        curved, stops, dropped = unpack(saved, pt.n)
    elif not faceted and pt.n >= 4:
        free = np.ones(pt.n, bool)
        # tight passes first: tangent neighbors otherwise leak into each other, and on small
        # fillets a loose fit lets slices of them pass for cylinders
        steps = [max(4 * noise, 1e-6 * m.diag), max(20 * noise, 3e-6 * m.diag)]
        for q in [x for x in steps if x < tol] + [tol]:
            found, stop = regions(m, pt, free, q, noise, budget)
            curved = find_twins(m, pt, free, curved + found, q)
            stops += [stop] if stop else []
        curved = align_axes(m, pt, settle_borders(m, pt, curved, tol), noise)
    for stop in stops:
        print(f"note: recognition stopped early ({stop}); unrecognized areas stay faceted", file=sys.stderr)
    sagitta(m, pt, curved)
    mesh_vol = float(np.einsum("ij,ij->", V[F[:, 0]], np.cross(V[F[:, 1]], V[F[:, 2]])) / 6)
    slack = 1e-6
    for attempt in range(24):
        bad = set()
        try:
            m2, regs = split_regions(m, pt, curved, noise)
            true_corners(m2, regs, noise)
            b = Builder(m2, regs, tol, noise, slack)
            faces = b.build()
            for f, r in zip(faces, regs):
                if r.s.kind in ("sphere", "torus") and len(regs) == 1:
                    continue                    # complete primitive, already has them
                add_pcurves(f, r, m2.V[m2.F[r.faces]].mean(1))
            for i, f in enumerate(faces):
                if not BRepCheck.BRepCheck_Analyzer(f).IsValid() or undrawn(f):
                    bad.add(i)
            if not bad:
                so = make_solid([faces])
                vol = volume(so)
                sag = curve_allowance(m, curved)
                if BRepCheck.BRepCheck_Analyzer(so).IsValid() and abs(vol - mesh_vol) <= sag + 1e-3 * abs(mesh_vol):
                    return dict(faces=faces, mesh=m, patches=pt, curved=curved, dropped=dropped,
                                memo=pack(curved, stops, dropped, pt.n), vol=vol, curves=dict(b.curves), edge_dev=getattr(b, "maxdev", 0.0))
        except Exception as ex:
            if os.environ.get("STL2STEP_DEBUG"):
                raise
            dropped.append(f"build error: {ex}")
        if os.environ.get("STL2STEP_DEBUG"):
            for i in bad:
                an = BRepCheck.BRepCheck_Analyzer(faces[i])
                for k in (TopAbs.TopAbs_FACE, TopAbs.TopAbs_WIRE, TopAbs.TopAbs_EDGE, TopAbs.TopAbs_VERTEX):
                    for q in explore(faces[i], k):
                        if not an.IsValid(q):
                            print("  ", i, regs[i].s.kind, str(k)[-6:])
            print("attempt", attempt, "bad", [(regs[i].s.kind, len(regs[i].faces)) for i in bad][:10])
        if slack == 1e-6:                       # before giving up a surface, allow for STL rounding
            slack = max(5 * noise, 2e-6)
            continue
        slack = 1e-6
        if not curved:
            raise RuntimeError("could not close even the faceted solid; the mesh needs repair")
        groups = {regs[i].group for i in bad} - {None}
        if not groups:                          # blame the curved neighbors of bad planes
            lab = b.lab if "b" in locals() else None
            for i in bad:
                for f in regs[i].faces:
                    groups |= {regs[lab[g]].group for g in m2.nb[f]}
            groups -= {None}
        if not groups or attempt >= 17:
            groups = set(range(len(curved)))
        for g in groups:
            dropped.append(describe(curved[g][0], curved[g][1]))
        curved = [c for g, c in enumerate(curved) if g not in groups]
    raise RuntimeError("no valid solid found")


# ---------------------------------------------------------------- saved recognition results
SURFACES = {c.kind: c for c in (Cylinder, Cone, Sphere, Torus)}
FIELDS = dict(cylinder="acr", cone=("a", "c", "r0", "k"), sphere="cr", torus="acRr")


def pack(curved, stops, dropped, n):
    """Plain-data form of the surfaces that closed. JSON keeps every digit of a float."""
    return dict(patches=int(n), stops=stops, dropped=dropped, surfaces=[
        dict(kind=s.kind, sign=int(sg), patches=[int(i) for i in reg],
             values={k: np.asarray(getattr(s, k), float).tolist() for k in FIELDS[s.kind]})
        for s, sg, reg in curved])


def unpack(memo, n):
    if memo["patches"] != n:
        raise ValueError("saved result belongs to another mesh")
    curved = []
    for d in memo["surfaces"]:
        s = object.__new__(SURFACES[d["kind"]])     # skip __init__, which would re-round the axis
        for k in FIELDS[s.kind]:
            v = d["values"][k]
            setattr(s, k, np.array(v) if isinstance(v, list) else v)
        curved.append((s, d["sign"], d["patches"]))
    return curved, list(memo["stops"]), list(memo["dropped"])


def memo_path(a):
    """Cache file for this exact mesh, script, library set and recognition settings."""
    import importlib.metadata as im
    import scipy
    import OCP
    h = hashlib.sha256()
    for path in (a.stl, os.path.abspath(__file__)):
        with open(path, "rb") as fh:
            h.update(hashlib.sha256(fh.read()).digest())
    h.update(json.dumps([os.path.splitext(a.stl)[1].lower(), a.unit, a.tol, a.repair, np.__version__, scipy.__version__,
                         im.version("trimesh"), getattr(OCP, "__version__", "")]).encode())
    root = os.environ.get("XDG_CACHE_HOME") or os.path.join(os.path.expanduser("~"), ".cache")
    return os.path.join(root, "stl2step", h.hexdigest() + ".json")


def load_memo(path):
    try:
        with open(path) as fh:
            return json.load(fh)
    except (OSError, ValueError):
        return None


def save_memo(path, memos):
    """Best effort: a read-only home only costs the speed-up."""
    text = json.dumps(memos)
    try:
        folder = os.path.dirname(path)
        os.makedirs(folder, exist_ok=True)
        fd, tmp = tempfile.mkstemp(dir=folder, suffix=".tmp")
        with os.fdopen(fd, "w") as fh:
            fh.write(text)
        os.replace(tmp, path)
        for f in os.scandir(folder):                # drop results unused for 30 days
            if f.name.endswith((".json", ".tmp")) and f.stat().st_mtime < time.time() - 30 * 86400:
                os.remove(f.path)
    except OSError:
        pass


def curve_allowance(m, curved):
    """Largest volume that chords can hide: area of curved patches x their sagitta."""
    v = 0.0
    for s, _, reg in curved:
        v += s._area * s._sag
    return v


def sagitta(m, pt, curved):
    for s, _, reg in curved:
        fs = [f for i in reg for f in pt.faces[i]]
        t = m.V[m.F[fs]]
        mids = np.concatenate([t.mean(1), (t[:, 0] + t[:, 1]) / 2, (t[:, 1] + t[:, 2]) / 2, (t[:, 2] + t[:, 0]) / 2])
        s._sag = float(s.dist(mids).max())
        s._area = float(m.area[fs].sum())


def describe(s, sign):
    r4 = lambda v: [round(float(x) + 0.0, 5) for x in v]
    d = dict(type=s.kind)
    if s.kind != "plane":
        d.update(side="outside" if sign > 0 else "inside")
    if s.kind == "plane":
        d.update(normal=r4(s.n), offset=round(float(s.p @ s.n), 5))
    elif s.kind == "cylinder":
        d.update(diameter=round(2 * s.r, 5), axis=r4(s.a), point=r4(s.c - (s.c @ s.a) * s.a))
    elif s.kind == "cone":
        d.update(half_angle_deg=round(math.degrees(math.atan(s.k)), 4), axis=r4(s.a),
                 apex=r4(s.c - s.r0 / s.k * s.a))
    elif s.kind == "sphere":
        d.update(diameter=round(2 * s.r, 5), center=r4(s.c))
    else:
        d.update(major_radius=round(s.R, 5), minor_radius=round(s.r, 5), axis=r4(s.a), center=r4(s.c))
    return d


def coverage(t):
    """Degrees of a turn covered by triangles whose corner angles are the rows of t."""
    c = t[:, :1]
    d = (t - c + math.pi) % TWO_PI - math.pi
    lo = (c[:, 0] + d.min(1)) % TWO_PI
    hi = lo + np.ptp(d, axis=1)
    o = np.argsort(lo)
    lo, hi = np.r_[lo[o], lo[o] + TWO_PI], np.r_[hi[o], hi[o] + TWO_PI]
    reach = np.maximum.accumulate(hi)
    gap = np.maximum(lo[1:] - reach[:-1], 0)[len(o) - 1:]      # second turn sees the wrap-around
    gap[gap < 1e-4] = 0
    return round(360 - math.degrees(gap.sum()), 1)


def same_surface(s, t, tol):
    if s.kind != t.kind:
        return False
    if s.kind == "sphere":
        return abs(s.r - t.r) < tol and np.linalg.norm(s.c - t.c) < tol
    if abs(s.a @ t.a) < 1 - 1e-7:
        return False
    w = t.c - s.c
    off = np.linalg.norm(w - (w @ s.a) * s.a)
    if s.kind == "cylinder":
        return off < tol and abs(s.r - t.r) < tol
    if s.kind == "torus":
        return np.linalg.norm(w) < tol and abs(s.R - t.R) < tol and abs(s.r - t.r) < tol
    return off < tol and s.a @ t.a > 0 and abs(s.k - t.k) < 1e-4 and abs(s.r0 + s.k * (w @ s.a) - t.r0) < tol


def features(m, pt, curved, tol):
    """Name what each curved surface is on the part: [(name, arc in degrees or None)].

    hole / boss need a full turn. A partial curve that runs smoothly into its neighbors on both
    sides is a rounded edge; any other partial curve is just an open curve.
    """
    own = np.full(pt.n, -1)
    for g, (_, _, reg) in enumerate(curved):
        own[reg] = g
    patch = np.empty(len(m.F), int)
    for i, fs in enumerate(pt.faces):
        patch[fs] = i
    out = []
    for g, (s, sg, reg) in enumerate(curved):
        side = "outside" if sg > 0 else "inside"
        smooth = set()                              # neighbors met without a corner
        for i in reg:
            for f in pt.faces[i]:
                a, b, c = m.F[f].tolist()
                for (u, v), h in zip(((a, b), (b, c), (c, a)), m.nb[f]):
                    j = patch[h]
                    if own[j] == g:
                        continue
                    X = m.V[[u, v]]
                    n = s.normal(X) * sg
                    if own[j] >= 0:
                        o, osg, _ = curved[own[j]]
                        k = o.normal(X) * osg
                    else:
                        k = pt.N[j][None]
                    if ((n * k).sum(1) > math.cos(math.radians(6))).all():
                        smooth.add((own[j], -1 if own[j] >= 0 else j))
        # one hole cut in two by a slot is still one hole
        T = m.V[m.F[[f for q, qsg, r in curved if qsg == sg and same_surface(s, q, 4 * tol)
                     for i in r for f in pt.faces[i]]]]
        X = T.reshape(-1, 3)
        rounded = f"rounded edge ({side})"
        opened = f"open curve ({side})"
        if s.kind == "sphere":
            u = unit_rows(T.mean(1) - s.c)
            if len(reg) == pt.n:
                name, arc = ("ball" if sg > 0 else "round cavity"), 360.0
            else:
                small = (u @ unit(u.sum(0))).min() > 0.5
                name, arc = (rounded if small and len(smooth) > 1 else opened), None
        else:
            r, z, q = s.rz(X)
            x, y = frame(s.a)
            keep = (r.reshape(-1, 3) > 1e-3 * r.max()).all(1)       # a cone tip has no angle
            turn = coverage(np.arctan2(q @ y, q @ x).reshape(-1, 3)[keep]) if keep.any() else 360.0
            if s.kind == "torus":
                arc = coverage(np.arctan2(z, r - s.R).reshape(-1, 3))
                if arc == 360:
                    name = f"ring ({side})" if turn == 360 else f"bend ({side})"
                    arc = turn
                else:
                    name = rounded if len(smooth) > 1 else opened
            else:
                arc = turn
                if arc == 360:
                    name = "boss" if sg > 0 else "hole"
                elif s.kind == "cylinder" and len(smooth) > 1 and (sg > 0 or arc < 170):
                    name = rounded
                else:
                    name = opened
        out.append((name, arc))
    return out


# ---------------------------------------------------------------- input, output, checks
def load(path, scale, repair):
    mesh = trimesh.load(path, force="mesh", process=False)
    if len(mesh.faces) == 0:
        sys.exit("error: no triangles in the file")
    V = np.asarray(mesh.vertices, float)
    big = np.abs(V).max()
    noise = max(big * 1.2e-7, 1e-7)             # STL stores 32-bit floats (about 7 digits)
    vals = np.unique(np.round(V, 9))
    for d in (3, 4, 5):                         # ASCII files are often rounded harder than that
        k = np.round(vals * 10 ** d)
        if len(vals) > 30 and np.abs(vals * 10 ** d - k).max() < 1e-3 + noise * 10 ** d and (k % 10 != 0).mean() > 0.6:
            noise = max(noise, 0.6 * 10.0 ** -d)
            break
    R = np.round(V, 3)
    V = np.where(np.abs(R - V) <= noise, R, V)  # undo float32 rounding of clean numbers
    mesh = trimesh.Trimesh(V * scale, mesh.faces, process=False)
    noise *= scale
    n0 = len(mesh.faces)
    info = {}
    for digits in (None, 2, 8, 40):             # weld, more loosely only when needed
        t = mesh.copy()
        q = np.round(t.vertices / (noise * (digits or 1))).astype(np.int64)
        _, idx, inv = np.unique(q, axis=0, return_index=True, return_inverse=True)
        t = trimesh.Trimesh(t.vertices[idx], inv.reshape(-1)[t.faces], process=False)
        f = t.faces
        f = f[(f[:, 0] != f[:, 1]) & (f[:, 1] != f[:, 2]) & (f[:, 2] != f[:, 0])]
        _, ui = np.unique(np.sort(f, axis=1), axis=0, return_index=True)
        t = trimesh.Trimesh(t.vertices, f[np.sort(ui)], process=False)
        t.remove_unreferenced_vertices()
        if t.is_watertight:
            break
    if repair and not t.is_watertight:
        trimesh.repair.fill_holes(t)
        info["repaired"] = "filled small holes"
    if not t.is_winding_consistent:
        trimesh.repair.fix_normals(t, multibody=True)
        info["winding"] = "fixed"
    if t.is_watertight and t.volume < 0:
        t.invert()
        info["winding"] = "was inside out, flipped"
    info.update(triangles=n0, welded_triangles=len(t.faces), vertices=len(t.vertices),
                watertight=bool(t.is_watertight), float_noise=noise,
                size=[round(float(x), 5) for x in t.extents])
    if not t.is_watertight:
        e = np.sort(t.edges, axis=1)
        _, c = np.unique(e, axis=0, return_counts=True)
        info["open_edges"], info["nonmanifold_edges"] = int((c == 1).sum()), int((c > 2).sum())
    return t, noise, info


def components(t):
    """Group closed shells into solids: [(outer, [cavities])]."""
    parts = trimesh.graph.connected_components(t.face_adjacency, nodes=np.arange(len(t.faces)))
    shells = []
    for fs in parts:
        F = t.faces[fs]
        u, inv = np.unique(F, return_inverse=True)
        shells.append(trimesh.Trimesh(t.vertices[u], inv.reshape(F.shape), process=False))
    outer = [s for s in shells if s.volume > 0]
    groups = [(s, []) for s in outer]
    for c in (s for s in shells if s.volume <= 0):
        host = [g for g in groups if g[0].contains(c.vertices[:1])[0]]
        if host:
            min(host, key=lambda g: g[0].volume)[1].append(c)
        else:
            c.invert()                          # inside-out body, not a cavity
            groups.append((c, []))
    return groups


def step_text(s):
    """Part name in the escape form STEP uses for characters outside plain ASCII."""
    out, wide = "", ""
    for ch in unicodedata.normalize("NFC", s) + "\0":      # macOS stores "å" as two characters
        if ch > "~":
            wide += ch.encode("utf-16-be").hex().upper()
            continue
        if wide:
            out, wide = out + "\\X2\\" + wide + "\\X0\\", ""
        if ch >= " ":
            out += ch
    return out


def write_step(shape, path, name):
    st = Interface.Interface_Static
    w = STEPControl.STEPControl_Writer()
    static(st, "SetCVal")("write.step.schema", "AP214IS")
    static(st, "SetCVal")("write.step.unit", "MM")
    static(st, "SetCVal")("write.step.product.name", step_text(name))
    w.Transfer(shape, STEPControl.STEPControl_AsIs)
    if w.Write(path) != IFSelect.IFSelect_RetDone:
        raise RuntimeError("STEP write failed")


def combine(solids):
    if len(solids) == 1:
        return solids[0]
    shape = _T.TopoDS_Compound()
    B = BRep.BRep_Builder()
    B.MakeCompound(shape)
    for s in solids:
        B.Add(shape, s)
    return shape


def read_step(path):
    r = STEPControl.STEPControl_Reader()
    if r.ReadFile(path) != IFSelect.IFSelect_RetDone:
        sys.exit(f"error: cannot read {path}")
    r.TransferRoots()
    return r.OneShape()


def tessellate(shape, defl):
    BRepMesh.BRepMesh_IncrementalMesh(shape, defl, False, 0.1, True)
    VV, FF, n = [], [], 0
    for f in explore(shape, TopAbs.TopAbs_FACE):
        f = cast("Face", f)
        loc = TopLoc.TopLoc_Location()
        tr = static(BRep.BRep_Tool, "Triangulation")(f, loc)
        if tr is None:
            continue
        T = loc.Transformation()
        VV.append([arr(tr.Node(i).Transformed(T)) for i in range(1, tr.NbNodes() + 1)])
        FF.append([[q - 1 + n for q in tr.Triangle(i).Get()] for i in range(1, tr.NbTriangles() + 1)])
        n += tr.NbNodes()
    return trimesh.Trimesh(np.concatenate(VV), np.concatenate(FF), process=False)


def verify(step, t, tol, sag, seed=0):
    """Independent check: read the STEP back and measure it against the mesh."""
    sh = read_step(step)
    names = {getattr(GeomAbs, "GeomAbs_" + k): k.lower() for k in
             ("Plane", "Cylinder", "Cone", "Sphere", "Torus", "BSplineSurface")}
    kinds = defaultdict(int)
    comp = _T.TopoDS_Compound()
    B = BRep.BRep_Builder()
    B.MakeCompound(comp)
    for f in explore(sh, TopAbs.TopAbs_FACE):
        kinds[names.get(BRepAdaptor.BRepAdaptor_Surface(cast("Face", f)).GetType(), "other")] += 1
        B.Add(comp, f)
    solids = sum(1 for _ in explore(sh, TopAbs.TopAbs_SOLID))
    valid = BRepCheck.BRepCheck_Analyzer(sh).IsValid()
    vol = volume(sh)
    missing = undrawn(sh)
    fine = tessellate(sh, max(tol, 1e-5 * float(np.linalg.norm(t.extents))))

    rng = np.random.default_rng(seed)
    V = t.vertices if len(t.vertices) <= 20000 else t.vertices[rng.choice(len(t.vertices), 20000, False)]
    d = trimesh.proximity.closest_point(fine, V)[1]
    # exact distances for the worst vertices plus a random sample
    some = rng.choice(len(V), min(140, len(V)), False)
    pick = np.r_[some, np.setdiff1d(np.argsort(-d)[:60], some)]
    ex = []
    for p in V[pick]:
        v = _T.TopoDS_Vertex()
        B.MakeVertex(v, P(p), 1e-7)
        ex.append(BRepExtrema.BRepExtrema_DistShapeShape(v, comp).Value())
    X = trimesh.sample.sample_surface(fine, 20000, seed=seed)[0]
    back = trimesh.proximity.closest_point(t, X)[1]
    bb = Bnd.Bnd_Box()
    static(BRepBndLib.BRepBndLib, "AddOptimal")(sh, bb, False, False)
    size = arr(bb.CornerMax()) - arr(bb.CornerMin())
    r = dict(valid=bool(valid), solids=solids, faces=dict(kinds), face_count=sum(kinds.values()), undisplayable_faces=missing,
             volume=vol, mesh_volume=float(t.volume), volume_diff_pct=100 * (vol / float(t.volume) - 1),
             size=[round(float(x), 5) for x in size],
             size_diff=[round(float(x), 6) for x in size - t.extents],
             vertex_to_step_max=float(max(ex)), vertex_to_step_rms=float(np.sqrt(np.mean(np.square(ex[:len(some)])))),
             step_to_mesh_max=float(back.max()), step_to_mesh_rms=float(np.sqrt(np.mean(back ** 2))))
    fails = []
    if not valid:
        fails.append("solid is not valid")
    if missing:
        fails.append(f"{missing} face(s) cannot be displayed properly and may look missing in CAD")
    if solids == 0:
        fails.append("no solid in the STEP file")
    if r["vertex_to_step_max"] > 2 * tol:
        fails.append(f"a mesh vertex is {r['vertex_to_step_max']:.5f} mm off the STEP surface (limit {2 * tol:.5f})")
    if sag is not None and r["step_to_mesh_max"] > 1.5 * sag + 3 * tol:
        fails.append(f"STEP surface strays {r['step_to_mesh_max']:.5f} mm from the mesh; "
                     f"facet chords explain only {sag:.5f}")
    r["failed_checks"] = fails
    return r


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("stl")
    ap.add_argument("-o", "--output")
    ap.add_argument("--unit", default="mm", choices=["mm", "cm", "m", "in"], help="unit of the STL numbers")
    ap.add_argument("--tol", type=float, help="surface fit tolerance in mm (default: from part size)")
    ap.add_argument("--faceted", action="store_true", help="merge coplanar triangles only")
    ap.add_argument("--analyze", action="store_true", help="report sizes and surfaces, write no STEP")
    ap.add_argument("--verify", metavar="STEP", help="measure an existing STEP against the STL")
    ap.add_argument("--repair", action="store_true", help="fill small holes in the mesh")
    ap.add_argument("--fresh", action="store_true", help="recognize again instead of reusing a saved result")
    ap.add_argument("--budget", type=float, default=60, help="seconds allowed for recognition per body")
    a = ap.parse_args()
    scale = dict(mm=1, cm=10, m=1000)[a.unit] if a.unit != "in" else 25.4
    t, noise, info = load(a.stl, scale, a.repair)
    diag = float(np.linalg.norm(t.extents))
    tol = a.tol or min(max(2e-5 * diag, 10 * noise, 5e-4), 0.02)
    stem = os.path.splitext(a.output or a.stl)[0]
    rep = dict(input=os.path.basename(a.stl), unit=a.unit, tolerance_mm=tol, mesh=info)
    if a.verify:
        rep["check"] = verify(a.verify, t, tol, None)
        print(json.dumps(rep, indent=1))
        sys.exit(2 if rep["check"]["failed_checks"] else 0)
    if not info["watertight"]:
        print(json.dumps(rep, indent=1))
        sys.exit("error: mesh is not closed, so it does not define a solid. Try --repair, "
                 "or repair it in a mesh tool first.")

    solids, surf, planes, dropped, sag = [], [], [], [], 0.0
    cache = None if a.faceted else memo_path(a)
    groups = components(t)
    old = load_memo(cache) if cache and not a.fresh else None
    if old is not None and len(old) != sum(1 + len(c) for _, c in groups):
        old = None
    memos = []
    for outer, cav in groups:
        shells = []
        for s in [outer, *cav]:
            V, F = np.asarray(s.vertices, float), np.asarray(s.faces, int)
            r = convert_shell(V, F, tol, noise, a.faceted, a.budget, old[len(memos)] if old else None)
            memos.append(r["memo"])
            shells.append(r["faces"])
            dropped += r["dropped"]
            pt = r["patches"]
            used = set()
            names = features(r["mesh"], pt, r["curved"], tol)
            for (sf, sg, reg), (name, arc) in zip(r["curved"], names):
                used |= set(reg)
                sag = max(sag, sf._sag)
                d = describe(sf, sg)
                del d["side"]
                d = dict(type=d.pop("type"), feature=name) | ({} if arc is None else dict(arc_deg=arc)) | d
                surf.append(d | dict(facets=len(reg), max_error=round(float(
                    sf.dist(V[np.unique(np.concatenate([pt.V[i] for i in reg]))]).max()), 7)))
            for i in range(pt.n):
                if i not in used:
                    planes.append((pt.area[i], pt.N[i], V[pt.V[i]].mean(0)))
        solids.append(make_solid(shells))
    # a run cut short by the clock could do better next time, so only complete ones are kept
    if cache and old is None and not any("--budget" in x for q in memos for x in q["stops"]):
        save_memo(cache, memos)
    rep["recognition"] = "reused from an earlier run" if old else "computed"
    planes.sort(key=lambda p: -p[0])
    rep["bodies"] = len(solids)
    rep["surfaces"] = surf
    rep["largest_planes"] = [describe(Plane(n, c), 1) | dict(area=round(float(ar), 4)) for ar, n, c in planes[:30]]
    rep["planar_faces"] = len(planes)
    rep["kept_as_facets"] = dropped
    rep["max_facet_sagitta"] = sag
    if a.analyze:
        print(json.dumps(rep, indent=1))
        return
    out = a.output or stem + ".step"
    write_step(combine([unify(s) for s in solids]), out, os.path.basename(stem))
    c = verify(out, t, tol, sag)
    if c["failed_checks"]:                      # split faces are less tidy but sometimes sounder
        write_step(combine(solids), out, os.path.basename(stem))
        c = verify(out, t, tol, sag)
    rep["output"] = out
    rep["check"] = c
    with open(stem + ".report.json", "w") as fh:
        json.dump(rep, fh, indent=1)
    if old:
        print("recognition: reused from an earlier run (--fresh to redo it)")
    print(f"{out}: {'VALID' if c['valid'] else 'INVALID'}, {c['solids']} solid(s), "
          f"{c['face_count']} faces {dict(c['faces'])}")
    print(f"size {c['size']} mm, volume {c['volume']:.4f} mm3 ({c['volume_diff_pct']:+.4f}% vs mesh)")
    print(f"mesh vertices to STEP: max {c['vertex_to_step_max']:.6f} mm")
    print(f"STEP surface to mesh:  max {c['step_to_mesh_max']:.6f} mm (facet chords explain {sag:.6f})")
    for s in surf:
        print("  " + ", ".join(f"{k}={v}" for k, v in s.items()))
    if dropped:
        print(f"note: {len(dropped)} recognized surface(s) could not be closed and stay faceted")
    for f in c["failed_checks"]:
        print("CHECK FAILED:", f)
    print("full report:", stem + ".report.json")
    sys.exit(2 if c["failed_checks"] else 0)


if __name__ == "__main__":
    try:
        main()
    except RuntimeError as err:
        sys.exit(f"error: {err}")
