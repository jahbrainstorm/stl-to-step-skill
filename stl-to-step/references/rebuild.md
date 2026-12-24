# Rebuilding a part from its mesh

Use this when the converter leaves important areas faceted, when the mesh is a scan, or when the user
wants dimensions they can edit.

## Method

1. **Measure.** Run `stl2step.py part.stl --analyze`. `surfaces` gives each hole, boss and fillet with
   diameter, axis and position; `largest_planes` gives each flat as a normal and an offset from the origin. Two
   planes with opposite normals: thickness = sum of their offsets.
2. **Slice what is missing.** For profiles the report does not explain, cut the mesh and read the outline:

   ```python
   import trimesh
   m = trimesh.load("part.stl")
   sec = m.section(plane_origin=[0, 0, 5], plane_normal=[0, 0, 1])
   for loop in sec.discrete:        # ordered 3D points of each closed outline
       print(len(loop), loop.min(0), loop.max(0))
   ```

   Points on the outline of an extruded spline lie on the original curve, so a spline through them is
   a close match. Use only points where the mesh had vertices; drop points in the middle of straight runs.
3. **Find the design intent.** Look for symmetry, equal spacing, repeated diameters and round numbers. Holes at
   ±30.0001 are at ±30. For scans, noise of 0.05 mm means 7.97 is probably 8, but list
   every value you rounded so the user can object.
4. **Model it.** Base shape first, then cuts, then fillets and chamfers last. Keep the part in the mesh's
   coordinates so that it can be compared directly.
5. **Measure your model** against the mesh, and fix the largest deviation first:

   ```bash
   python scripts/stl2step.py part.stl --verify rebuilt.step
   ```

   `vertex_to_step_max` is the number to drive down. Use `--tol` to set what counts as a pass (the limit is
   twice the tolerance), such as `--tol 0.05` for a scan with 0.1 mm noise. Compare `volume_diff_pct` and `size_diff`
   as well: a missing hole shows up in both the distance and the volume.

## Modeling in CadQuery

Install it in its own environment, not the converter's: `pip install cadquery`.

```python
import cadquery as cq

THICK, HOLE = 10.0, 5.5                       # named dimensions at the top

part = (cq.Workplane("XY").box(80, 50, THICK)
        .edges("|Z").fillet(6)
        .faces(">Z").workplane()
        .rect(60, 30, forConstruction=True).vertices().hole(HOLE))
cq.exporters.export(part, "rebuilt.step")
```

For a free-form outline, pass the measured points to `.spline(points, includeCurrent=True)`.

Give the user the script with the STEP file. The script is the editable version.

## Mixed approach

If only one feature is stubborn (an embossed logo, one odd blend), it is fine to deliver the converted STEP with
that area faceted. Say which area. If the feature does not matter to the user, model the part without it
and name what you left out.
