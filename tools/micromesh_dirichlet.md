# Micromesh Dirichlet conditions

Run from the project root in PowerShell. Set the mesh directory:

```powershell
$env:FEM_MICROMESH_ROOT = "$HOME\repos\2026_12_22_1_PyHermiteStructural\FEMPyVistaUnstructuredGrid_Outputs"
```

```powershell
foreach ($d in 1..3) {
    python -m tools.micromesh_dirichlet "micromesh_density$d.vtk" --release-depth 1 --output "micromesh_density${d}_bc.vtk"
    if ($LASTEXITCODE -ne 0) { break }
}
```

The positional argument is the input mesh; `--output` is a distinct output file. Relative paths use the environment variable; absolute paths bypass it. `--release-depth` defaults to 1 inch. `--help` lists options.

Point data `fixed_dofs` is an N x 6 uint8 array, ordered Ux, Uy, Uz, Rx, Ry, Rz. One means fixed. `dirichlet_values` is an N x 6 zero array. Field data `release_depth` stores the rule. Z below -depth is fully fixed; -depth <= Z <= 0 is free except at global Y extrema where Uy alone is fixed. Z > 0 is free. All interface nodes are shared. The solver must enforce these flags; VTK itself does not enforce them.

```python
import pyvista as pv
import numpy as np
grid = pv.read('micromesh_density1_bc.vtk')
fixed = np.flatnonzero(grid.point_data['fixed_dofs'].ravel())
free = np.flatnonzero(~grid.point_data['fixed_dofs'].astype(bool).ravel())
```

For three-DOF solvers slice `[:, :3]` before flattening. Existing boundary flags are replaced by this rule. Input must be the conforming rectangular tensor mesh from the generator. No graphical window opens. Runtime verification requires PyVista.
