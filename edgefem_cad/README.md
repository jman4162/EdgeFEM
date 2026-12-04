# edgefem_cad (stub, not functional)

This directory sketches a CAD-to-mesh pipeline (import, tagging, meshing, preview, export) but
implements none of it. It is not part of the `edgefem` package on PyPI: the wheel ships only
`python/edgefem` (see `pyproject.toml`), and no test exercises this code.

What the modules do today:

- `io/step_iges.py` checks the file suffix (`.step`, `.stp`, `.iges`, `.igs`) and records the
  path. It reads no geometry.
- `mesh/generate.py` records a mesh path made by appending `.msh` to the geometry path. It does
  not call Gmsh or write a file.
- The other modules (`ops`, `viz`, `export`, `sdk`) are placeholders in the same style.

To mesh geometry for EdgeFEM, use Gmsh directly and export MSH 2.2 ASCII
(`gmsh -3 -format msh2`), or use the design classes in `python/edgefem/designs`, which write their
own `.geo` scripts.
