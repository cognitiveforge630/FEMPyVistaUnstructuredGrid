# FEM winding viewer

Run from the project root:

```powershell
python -m tools.view_fem_winding micromesh.vtk
python -m tools.view_fem_winding micromesh.vtk --cell 42
python -m tools.view_fem_winding micromesh.vtk --seed 123
python -m tools.view_fem_winding micromesh.vtk --audit-only
```

Relative paths use `FEM_MICROMESH_ROOT` when set. Absolute paths bypass it. Cell indices and node indices are zero-based file connectivity indices, not custom ID arrays. The input is never changed.

With `--cell` or `--seed`, the viewer starts with the selected cell isolated. Press A to restore the mesh. Without either option it highlights a random cell in the whole mesh. R draws one cell at a time with replacement. Z keeps the camera on the selected cell as you step through IDs.

For standard axis-aligned elements, local nodes 0, 1, 2, 3 run around the lower Z face starting at minimum X and Y, moving first along +X and then +Y. Nodes 4, 5, 6, 7 lie directly above them in the same order. The console lists global IDs in that local order.

Click a visible cell or use R (random), N/P (next/previous), G (toggle global node IDs), F (next nonpassing cell), Z (zoom selected), A (whole mesh). The selected cell is gold for PASS or red for other statuses. The centroidal arrows are normalized Jacobian columns: red xi, green eta, blue zeta. They are not forced to align with global axes. Console output includes original connectivity and sampled determinants.

The audit checks every cell against the project's strict axis-aligned Hex8 convention, including cell type and positive Jacobian determinants at eight corners, eight Gauss points and the center. Positive determinants alone do not establish the required XYZ winding. Rotated or distorted non-axis-aligned elements are not certified by this tool; sampled Jacobians are not a proof of validity throughout a general distorted hexahedron. The headless audit exits 1 for any nonpassing cell, otherwise 0. No connectivity repair is performed.

Tests: `python -m unittest discover -s tests -v`. GUI execution requires PyVista/VTK and a display. The numerical tests are independent of PyVista.
