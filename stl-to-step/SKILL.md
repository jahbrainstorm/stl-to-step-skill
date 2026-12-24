---
name: stl-to-step
description: Convert STL (or OBJ/PLY/3MF) meshes into accurate STEP solids with true planes, cylinders, cones, spheres and fillets, and prove the result by measuring it against the mesh. Use this skill whenever the user wants an STL turned into STEP/STP, a mesh made editable in CAD (Onshape, FreeCAD, Fusion, SOLIDWORKS), a downloaded or 3D-print file reverse engineered into a solid or B-rep, dimensions or hole sizes recovered from an STL, or an existing STL-to-STEP conversion checked or cleaned up because it is full of triangles, even if they never say "STEP".
---

# STL to STEP

An STL is a bag of triangles: no units, no holes, no radii. Most converters wrap those
triangles in a STEP file, which opens but cannot be edited or dimensioned. The job here is to
work out which surfaces the triangles came from, rebuild them exactly, and show with numbers
how close the result is.

The bundled `scripts/stl2step.py` does this for mechanical parts. Your judgment is needed for
units, damaged meshes, shapes it cannot recognize, and telling the user plainly what they got.

## 1. Set up

```bash
python3 -m venv ~/.stl2step && ~/.stl2step/bin/pip install numpy scipy trimesh rtree networkx lxml "cadquery-ocp-novtk>=8.0"
```

Use Python 3.11 to 3.14. Keep this environment separate from any with `cadquery` in it: both ship
a module named `OCP`, and version 7.9 crashes on pointed cones. In the commands below, `python`
means `~/.stl2step/bin/python` and the script path is relative to this skill's folder.

If you cannot run code or install packages, go to "Without Python" at the end.

## 2. Settle the units

Look at the size before converting:

```bash
python scripts/stl2step.py part.stl --analyze
```

The numbers in an STL are unitless and the script assumes millimeters. A bracket 3.15 long is
probably inches; one 0.08 long is probably meters. Recovered diameters are good evidence: 0.25 or
0.3125 means inches, 6.35 means an inch part already in mm. If size and diameters agree on one unit, use
it and say so. If they do not, ask, because a wrong unit makes every dimension wrong while every
check still passes.

`--analyze` prints JSON: mesh health, every curved surface with its diameter, axis and position,
and the largest planes. Read it even when conversion works. It is the part's dimension list.

Each curved surface has a `feature` name. `hole` and `boss` go all the way round. `rounded edge` runs smoothly into
its neighbors, like a fillet. `open curve` is any other partial curve, such as a slot end. "Outside" bulges
out of the material and "inside" is hollow. The names come from shape alone, so check them against what the part is for.

## 3. Convert

```bash
python scripts/stl2step.py part.stl -o part.step            # add --unit in / cm / m if needed
```

Without `-o`, the STEP is written next to the input with the same name (`part.step`). Each conversion also writes
`part.report.json` beside the STEP, with the full checks and every recovered surface.

| Exit code | Meaning |
|---|---|
| 0 | STEP written, all checks passed |
| 1 | No usable solid; the message says why |
| 2 | STEP written but a check failed. Do not hand it over as finished |

Most parts take under 30 seconds; meshes over about 20,000 triangles can take minutes.

Inspect once, convert once, then deliver. The script already checks its own output: closed and valid solid, every face
displayable, distances both ways, volume. Do not repeat those checks with other tools, write your own test scripts or
convert again to compare. The user is waiting for a file, and repeats turn a one-minute job into an hour. Do more only if a check
fails, areas that matter stayed faceted, or the user asks. For several files, run a few conversions side by side.

Recognition is the slow part, so its result is saved in `~/.cache/stl2step`. Converting right after `--analyze` reuses it and
gives the same STEP. A changed STL, `--unit`, `--tol`, `--repair` or script version triggers a new recognition by itself, so
put the options you will convert with on `--analyze` too. `--fresh` forces a new one.

Useful options: `--repair` fills small holes, `--tol 0.05` accepts looser fits, `--budget 300` gives
recognition more time, `--faceted` skips recognition.

## 4. Judge the result

"Valid" only means the solid is closed. Read these lines before calling it good:

- **Face count and types.** A bracket with five holes should have tens of faces, not hundreds.
  Hundreds of planes means areas stayed faceted; go to step 5.
- **Mesh vertices to STEP.** The key accuracy number. STL vertices sit on the original surface, so
  for a CAD-exported mesh this should be near 0.00001 mm.
- **STEP surface to mesh.** This is *supposed* to be larger. Flat triangles cut across curves, so a true
  cylinder bulges past them. It should be close to the "facet chords explain" figure.
- **Volume vs mesh.** Same reason: outer curves add volume, holes remove it. Coarse meshes shift by a few percent.
- **Dimensions.** Clean values (8.0, 6.35) confirm the fit. If a diameter reads 7.9987, check
  `max_error` on that surface before believing either 8 or 7.9987. Never round a value silently.

Two things the mesh cannot settle:

- **Few-sided curves.** Below 12 sides per turn, a coarse circle and a real polygon are identical. An
  8-sided hole stays an octagon. A 12-sided one becomes a cylinder. If the count is near that, look
  at what the feature is for, and ask if it matters.
- **Shrunk holes.** Vertices lie on the true circle, so the recovered diameter is the design diameter,
  not the smaller across-flats size that measuring the STL gives.

## 5. When it does not come out clean

**"Mesh is not closed."** Try `--repair`. If that fails, repair it with a mesh tool (`pymeshlab`,
Blender, or FreeCAD's Mesh > Analyze and repair), then convert. Tell the user what was filled:
a patched area is a guess about their part.

**Some areas stayed faceted.** Find out what they are from the report and the shape:

| What it is | What to do |
|---|---|
| Free-form: splines, lofts, sculpted or variable fillets, threads | Expected. Rebuild those features (below) or deliver with facets there and say so |
| Remeshed, decimated or edited mesh, vertices off the true surface | Raise `--tol` step by step (0.01, 0.03, 0.1), staying well below the smallest feature |
| 3D scan or noisy mesh | Do not chase the noise with `--tol`. Rebuild from measured dimensions |
| Organic: figurine, terrain | No analytic form exists. Offer faceted STEP, or a quad-surface tool (step 6), and explain the limits |

Raising `--tol` lets false surfaces in. Afterwards check that no cylinder has an absurd diameter
and that `max_error` stays acceptable.

**Rebuild it as a parametric model.** The best answer for scans, for parts with a few stubborn features,
and whenever the user wants to change dimensions later. Take measurements from `--analyze`, model
the part in CadQuery or as Onshape or FreeCAD features, then measure your model against the
original mesh. Read `references/rebuild.md` for the method.

## 6. Other tools

Read `references/cad-apps.md` when the user works in a CAD app, wants to import the result, or
needs a route that avoids Python.

## 7. Deliver

Give the user the `.step` file, and tell them:

1. What it is: "a true solid with 23 faces, all planes and cylinders", or "solid, but the logo is still facets".
2. Size with units, and whether you assumed the units.
3. Accuracy: the vertices-to-STEP maximum, plus the main recovered dimensions.
4. Anything repaired, guessed or left faceted.

A STEP made this way has exact geometry but no feature history, sketches, tolerances or threads.
Say so if they expect to edit it parametrically. The match is to the mesh, and the
mesh is only as good as its export, so for a critical fit the original drawing still rules.

## Without Python

- **FreeCAD available:** use the macro in `references/cad-apps.md`. It merges coplanar triangles, but curves
  stay faceted.
- **Only a CAD app:** walk the user through rebuilding over the mesh (`references/cad-apps.md`).
- **No tools at all:** say that you cannot produce the file, and give those steps instead. Never write STEP
  text by hand: it will not be valid.
