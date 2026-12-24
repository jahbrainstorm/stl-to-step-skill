# CAD apps

Menus and plan limits change. Check the vendor's help before quoting a plan limit or an exact menu path.

## Onshape

- **Import the converted STEP**, not the STL. It arrives as a normal part: faces can be measured, mated,
  moved and filleted with direct editing.
- An imported STL stays a mesh. Standard features can cut or add to it ("mixed modeling"), but the mesh part itself
  cannot be edited, and Onshape has no command that turns it into analytic faces. In STEP export, mesh geometry is kept only
  in AP242 or later and is left out of older versions.
  Source: https://cad.onshape.com/help/Content/PartStudio/mixed_modeling.htm
- **Set the units on import** when bringing in an STL. A STEP file carries its own units.
- **Rebuild over the mesh:** import the STL into a Part Studio, sketch on planes placed from the `--analyze`
  offsets, enter the recovered dimensions, extrude, then add holes and fillets. Export the finished part as STEP and run
  `--verify` on it.

## FreeCAD

Good for checking a result: open the STEP, then use Part > Check geometry.

FreeCAD's own mesh conversion merges flat areas but leaves curves as facets, so prefer the script. If FreeCAD
is all you have, run this with `freecadcmd` (named `FreeCADCmd` in some installs) or as a macro:

```python
import Mesh, Part
m = Mesh.Mesh("/path/part.stl")
m.harmonizeNormals(); m.removeDuplicatedPoints(); m.fillupHoles(20)
s = Part.Shape()
s.makeShapeFromMesh(m.Topology, 0.01)       # sewing tolerance, mm
solid = Part.makeSolid(s).removeSplitter()  # merges coplanar triangles
print(solid.isValid(), solid.Volume, len(solid.Faces))
solid.exportStep("/path/part.step")
```

`isValid()` must be True, and the volume must be positive and close to `m.Volume`.

## Others

- **Fusion:** Mesh > Modify > Convert Mesh. The Prismatic method recognizes planes and cylinders; Faceted does not. Not every
  method is in every plan.
- **SOLIDWORKS:** opening an STL as a solid body can leave one face per triangle. Import the converted STEP instead.
- **Organic shapes:** quad-remesh to NURBS tools (Rhino's QuadRemesh then ToNURBS, for one) make smooth surfaces. These
  approximate the mesh, so measure the result with `--verify`.
