# Micromesh subdivision

Run from the project root after [applying Dirichlet conditions](micromesh_dirichlet.md). All relative paths, including CSV files, use FEM_MICROMESH_ROOT when set. Start with a complete axis-aligned tensor mesh in standard Hex8 order.

## Select the failed locations

Use zero-based cell and point IDs from the exact input file. Supply any combination of `--elements 42 43`, `--nodes 200 201` and `--csv failed.csv`. The CSV should contain only the locations you have already identified as failing. The tool does not compute convergence or filter by a QoI threshold.

```csv
element_id,node_id
42,
,200
43,201
```

Either header can be omitted along with its column. Blank entries are skipped. An element and node on the same row are independent selections. Duplicates are merged. To try this example in PowerShell, create a new sample file in your configured folder.

```powershell
'element_id,node_id','42,',',200','43,201' | Set-Content -Encoding ascii (Join-Path $env:FEM_MICROMESH_ROOT 'failed.csv')
python -m tools.micromesh_subdivide micromesh_density1_bc.vtk --csv failed.csv --rings 1 --node-rings 1 --axis Z 3 --local --output density1_z3.vtk
```

- Element IDs select those cells directly. Each `--rings` step adds cells sharing any corner with the current cells, including face, edge and corner neighbors.
- Node IDs select all incident cells. Each `--node-rings` step first expands the node list to all vertices sharing a cell with it. After expansion, all incident cells are selected.
- Both counts default to zero. The two selections grow independently and are combined once. Every selected parent gets the same split.

## Choose one split

| Option | Equal subdivisions per selected parent |
| --- | --- |
| `--four xy` | 2 x 2 x 1 |
| `--four xz` | 2 x 1 x 2 |
| `--four yz` | 1 x 2 x 2 |
| `--axis X 3` | Three segments along X. X, Y or Z accepts any positive integer count. One leaves the geometry unchanged. |
| `--divisions 2 3 1` | Six children, two along X and three along Y |

```powershell
python -m tools.micromesh_subdivide micromesh_density1_bc.vtk --elements 42 --four xy --local
python -m tools.micromesh_subdivide micromesh_density1_bc.vtk --nodes 200 201 --axis X 3 --output density1_x3.vtk
```

## Choose how cuts end

**Conforming (default)** extends coordinate cuts across the grid. Additional cells may split. The default suffix is `_refined`. You can run another pass with IDs from the new mesh.

**Local (`--local`)** ends cuts at the selected patch. Original node IDs are retained and adjacent refined parents share coincident child nodes. The default suffix is `_local`. Combine all selections before running this single local pass. For a different patch, restart from the conforming input. Both modes reassign cell IDs, record the immediate input cell in `parent_element_id`, inherit regions and recompute Jacobians and geometric Dirichlet flags. The default `--max-cells` is 1000000. Custom BCs and extra arrays are rejected. Keep solution data separately.

### Abrupt interfaces and solver requirements

On local output, filter point data by `is_hanging == 1`. Each such node has two edge masters or four face masters in `hanging_master_ids` and matching linear or bilinear `hanging_weights`. Ignore padding IDs of -1 with zero weight. For a trilinear Hex8 displacement component, set the hanging value equal to the weighted sum of master values. Transfer forces back with the transpose. These arrays do not enforce constraints by themselves. The printed free DOF count considers Dirichlet flags only. Check compatibility with prescribed values and your element formulation before solving, especially for enriched rotations.

```powershell
python -m tools.view_micromesh micromesh_density1_bc_local.vtk --bc
python -m tools.view_fem_winding micromesh_density1_bc_local.vtk --audit-only
```

The [winding audit](view_fem_winding.md) checks individual cells. It does not verify solver coupling across nonmatching faces.
