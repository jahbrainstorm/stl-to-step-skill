# stl-to-step

A Claude skill that converts STL meshes into STEP solids for easier modification in CAD. The agent works out which planes, cylinders, cones, spheres and tori the triangles came from, rebuilds the part on those surfaces, then measures the result against the original mesh.

It works with any STL, no matter the number of parts or complexity, though it may struggle with super complex geometries. The conversion is done by a standalone Python script, so this skill should work in other AI platforms (worked in Claude and ChatGPT in testing).

| Before (STL) | After (STEP) |
|---|---|
| ![STL mesh of an electronics enclosure, covered in triangles](images/before.png) | ![The same enclosure as a STEP solid with clean faces](images/after.png) |

## Installation

For Claude Code, copy the `stl-to-step` folder into your personal skills directory:

```bash
git clone https://github.com/jahbrainstorm/stl-to-step-skill.git
mkdir -p ~/.claude/skills
cp -r stl-to-step-skill/stl-to-step ~/.claude/skills/
```

For the Claude app, turn on code execution in the settings, zip the `stl-to-step` folder (the folder itself, not just its contents) and [upload it as a skill](https://support.claude.com/en/articles/12512180-use-skills-in-claude). The skill installs Python packages from PyPI, so Claude's environment needs network access to it. If you'd rather not allow that, install the packages and run the script yourself as shown below.

Then attach an STL and ask for a STEP file. Mention the units if you know them.

## Running the script directly

You need Python 3.11 to 3.14 and the following packages: numpy, scipy, trimesh, rtree, networkx, lxml and cadquery-ocp-novtk (8.0 or newer). Make sure to run in a venv if you already have CadQuery installed as there can be package conflicts using the below script.

```bash
python3 -m venv ~/.stl2step
~/.stl2step/bin/pip install numpy scipy trimesh rtree networkx lxml "cadquery-ocp-novtk>=8.0"
~/.stl2step/bin/python stl-to-step/scripts/stl2step.py part.stl -o part.step
```

The conflict is that both provide a module named `OCP`, and the 7.9 version crashes on pointed cones.

The script checks the finished STEP against the mesh, prints whether it passed, and saves the measurements and recovered dimensions to `part.report.json`.

| Option | Effect |
|---|---|
| `--analyze` | Report dimensions and surfaces without writing a STEP |
| `--unit in` | Unit of the STL numbers: `mm` (default), `cm`, `m` or `in` |
| `--tol 0.05` | Surface fit tolerance in mm, for meshes whose vertices are slightly off |
| `--repair` | Fill small holes in the mesh |
| `--faceted` | Merge coplanar triangles only and skip curve recognition |
| `--verify other.step` | Measure an existing STEP against the mesh |

The exit code is 0 if every check passed, 1 if no solid could be made, and 2 if a STEP was written but failed a check.

## Limitations

- STL files don't store units but the script assumes millimeters.
- Sculpted shapes, splines and threads stay faceted. For scans and stubborn features, the skill has Claude rebuild the part from measurements instead.
- Circles with fewer than 12 sides are treated as polygons, since the mesh can't tell you which was intended.
- Some tapered holes come out as two half faces. The geometry is still exact.
- The STEP has no sketches or feature history, and it can only be as accurate as the mesh it came from.
