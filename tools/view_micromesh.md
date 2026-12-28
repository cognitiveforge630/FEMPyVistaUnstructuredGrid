# Viewing exported micromeshes

`tools/view_micromesh.py` loads a saved VTK or VTU unstructured Hex8 mesh. Run the commands below in Windows PowerShell 5.1 from the Python project directory (the directory containing `tools`).

## Configure the mesh root

For the current PowerShell session:

```powershell
$env:FEM_MICROMESH_ROOT = "$HOME\repos\2026_12_22_1_PyHermiteStructural\FEMPyVistaUnstructuredGrid_Outputs"
```

To persist the setting for future sessions:

```powershell
[Environment]::SetEnvironmentVariable(
    "FEM_MICROMESH_ROOT",
    "$HOME\repos\2026_12_22_1_PyHermiteStructural\FEMPyVistaUnstructuredGrid_Outputs",
    "User"
)
```

The persistent setting takes effect in new processes. Restart VS Code if its terminal does not inherit the new setting. The first command sets it immediately in the current shell.

```powershell
echo $env:FEM_MICROMESH_ROOT
Get-ChildItem -LiteralPath $env:FEM_MICROMESH_ROOT -Filter *.vtk
```

## View the three density levels

```powershell
python -m tools.view_micromesh micromesh_density1.vtk
python -m tools.view_micromesh micromesh_density2.vtk
python -m tools.view_micromesh micromesh_density3.vtk
```

Each command opens a window and returns when it closes. With no filename, the viewer defaults to `micromesh.vtk` (not the newest file).

Relative paths use the configured folder when set. To open a mesh elsewhere, supply an absolute path.

```powershell
python -m tools.view_micromesh "$HOME\repos\2026_12_22_1_PyHermiteStructural\micromesh_density1.vtk"
```

## Export a new mesh directly into the configured directory

```powershell
python -m tools.micromesh_gen `
    --dimensions 4 8 12 `
    --divisions 8 16 24 `
    --stub-length 3 `
    --stub-divisions 8 16 12 `
    --output micromesh_density1.vtk

python -m tools.view_micromesh micromesh_density1.vtk
```

The generator uses the configured folder automatically. This example overwrites an existing file of the same name.

## Inspect Dirichlet conditions

```powershell
python -m tools.view_micromesh micromesh_density1_bc.vtk --bc
```

Use a [Dirichlet-tagged mesh](micromesh_dirichlet.md) or its refined output. The wireframe overlay reads `fixed_dofs` directly. Red marks fully fixed nodes, cyan marks Uy-only nodes and free nodes have no marker. The console reports all three counts. The viewer rejects missing flags and unsupported partial restraints. This view shows which DOFs are constrained, not their prescribed values.

## Viewer checks and display

The viewer checks for an existing file, a nonempty unstructured Hex8 grid and cell data `region` containing both IDs 0 (cantilever, steel blue) and 1 (stub, orange). It prints the file path, global node and element counts, and per-region counts, then opens PyVista with edges, legend, axes and bounds. It does not repeat the generator's full Jacobian or connectivity audit.

```powershell
python -m tools.view_micromesh --help
```
