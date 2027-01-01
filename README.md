# FEMPyVistaUnstructuredGrid

> [!WARNING]
> **Machine-generated code — under construction and undergoing critical bug audits.**
>
> This code is machine-generated and remains under active development. It is currently being swept for critical bugs, numerical inconsistencies, and regression defects. Previously discovered issues and patches are tracked in the [root bug-report index](BUG_REPORTS.md). Do not rely on these programs for production structural engineering or safety-critical decisions without independent verification.

See [Bug Reports, Patches, and Verification](BUG_REPORTS.md) for the status ledger and links to GitHub issues.

## Related HermiteStructural Repositories

These three repositories form part of the HermiteStructural finite element research and development project.

| Repository | Description |
|---|---|
| [HermiteStructural](https://github.com/cognitiveforge630/HermiteStructural) | Core finite element architecture, Hermite and Lagrange element formulations, derivative recovery, and structural analysis research. |
| [HermiteHex64_Glenn](https://github.com/cognitiveforge630/HermiteHex64_Glenn) | Full tensor-product Hermite Hex64 formulation with 24 DOFs per unconstrained nodal support, matrix-free solving, and NASA Glenn-inspired mesh convergence studies. |
| [FEMPyVistaUnstructuredGrid](https://github.com/cognitiveforge630/FEMPyVistaUnstructuredGrid) | Hexahedral mesh generation, refinement, FEM winding-order verification, boundary-condition tagging, and PyVista visualization. |

> **Under construction — 2026-12-27 / RC1 (provisional).** This research build has not been fully swept for bugs. Mesh generation, refinement, boundary-condition tagging and export may contain defects. Independently verify meshes and solver results before relying on them. Not intended for safety-critical engineering or certified design.

This toolkit is designed to work with the companion `HermiteHex64_Glenn` workspace, a three-density Redwood cantilever study that has passed the project's NASA Glenn-inspired 2% stress-QoI convergence screen. This is a project-level numerical result, not NASA certification, approval or a guarantee of physical accuracy. The mesh toolkit itself is not a structural solver.

Keep the two workspaces side by side, with generated data outside the source repositories:

```text
FEMResearch/
  FEMPyVistaUnstructuredGrid/
  FEMPyVistaUnstructuredGrid_Outputs/
  HermiteHex64_Glenn/
  HermiteHex64_Glenn_Outputs/
```

See [production mesh workflow](#production-meshes-for-hermitehex64_glenn), [boundary conditions](#production-boundary-condition-views), [subdivision](#3-subdivide-if-needed), and [FEM winding](#inspect-hex8-winding-by-element-id-or-at-random).

**Generate the micromesh → Apply Dirichlet boundary conditions → Subdivide if needed.**

Each step saves a new mesh for the next command. If the original mesh is fine enough, use the file from step 2 as your final mesh.

## Setup

Open `FEMPyVistaUnstructuredGrid.code-workspace` in VS Code. Select a Python interpreter and run `python -m pip install -r requirements.txt` from the project root.

### Shared mesh output folder

New Windows terminals in this VS Code project set `FEM_MICROMESH_ROOT` to `${workspaceFolder}_Outputs` through `.vscode/settings.json`. Open a fresh terminal or run this in your existing PowerShell session.

```powershell
$env:FEM_MICROMESH_ROOT = [IO.Path]::GetFullPath(
    (Join-Path (Get-Location).Path "../FEMPyVistaUnstructuredGrid_Outputs")
)
```

To keep the same setting for future PowerShell sessions outside VS Code, run the following after the assignment above. Restart the terminal application to pick up the user setting. If you change folders later, update the VS Code setting too.

```powershell
[Environment]::SetEnvironmentVariable("FEM_MICROMESH_ROOT", $env:FEM_MICROMESH_ROOT, "User")
```

Exports create missing directories. Relative input and output names use the configured folder, or the current directory when unset. Absolute paths override the setting. The generator and mesh viewers default to `micromesh.vtk`. Dirichlet and subdivision append `_dirichlet` and `_refined` to the input stem and preserve its extension. The Hex8 export example writes `cantilever_with_stub.vtu`.

Repeated exports can overwrite earlier results. Use an optional name such as `--output density2.vtk` to keep separate studies in the same folder.

## Micromesh workflow

![Original cantilever and stub](docs/images/01_original_micromesh.png)

*Original micro-mesh: blue cantilever and orange stub.*

Run the commands below from the project root.

### 1. Generate the micromesh

```powershell
python -m tools.micromesh_gen
```

The default mesh joins a 4 x 8 x 12 inch cantilever to a 3 inch stub at Z = 0. The stub extends in negative Z. The generator tags both regions, checks Hex8 connectivity and saves `micromesh.vtk`.

[Generation guide](tools/micromesh_gen.md) covers dimensions, matching X and Y divisions at the interface, density levels and VTK/VTU export.

### 2. Apply Dirichlet boundary conditions

```powershell
python -m tools.micromesh_dirichlet micromesh.vtk
```

This saves `micromesh_dirichlet.vtk` with six constraint flags per node and the release depth. By default, all six degrees of freedom are fixed below Z = −1 inch. From Z = −1 through Z = 0, only Y translation on the two outer Y faces is fixed. All other degrees of freedom in that band are free.

[Dirichlet guide](tools/micromesh_dirichlet.md) explains how to change the release depth and interpret the stored constraints.

#### View the Dirichlet conditions before subdivision

Open the **output from step 2** in the [PyVista viewer](tools/view_micromesh.md). The original generated mesh has no constraint flags.

```powershell
python -m tools.view_micromesh micromesh_dirichlet.vtk --bc
```

On the wireframe, **red markers** indicate all six DOFs fixed, **cyan markers** indicate only Y translation fixed, and unmarked nodes are free. Zoom in near Z = 0 to check the two cyan rows on the outer Y faces. Omit `--bc` to see region colors instead.

**Three-density study.** If you already ran the [Dirichlet guide](tools/micromesh_dirichlet.md) loop, skip the first block. Otherwise, apply the conditions to your three generated meshes once.

```powershell
foreach ($d in 1..3) {
    python -m tools.micromesh_dirichlet "micromesh_density$d.vtk" --output "micromesh_density${d}_bc.vtk"
    if ($LASTEXITCODE -ne 0) { break }
}
```

Choose the density to inspect. Close the viewer to return to PowerShell.

```powershell
python -m tools.view_micromesh micromesh_density1_bc.vtk --bc
python -m tools.view_micromesh micromesh_density2_bc.vtk --bc
python -m tools.view_micromesh micromesh_density3_bc.vtk --bc
```

For density 1 with the default one-inch release, expect 1,224 fully fixed, 90 Y-only and 4,347 free nodes. If you omitted `--output` in step 2, use the default suffix `_dirichlet.vtk` in place of `_bc.vtk`.

### 3. Subdivide if needed

Use the **step 2 file**. The subdivision tool checks the stored constraints and uses the saved release depth to reapply them to the refined mesh, including new nodes.

```powershell
python -m tools.micromesh_subdivide micromesh_dirichlet.vtk --elements 0 --four xy
```

This example splits element 0 into four in the XY plane and saves `micromesh_dirichlet_refined.vtk`. The cuts extend through the grid to keep neighboring faces aligned, so other elements can split too.

For another pass, use the latest refined file as input and select element IDs from that file. IDs start at zero and can change after subdivision. You can repeat step 3 without rerunning step 2.

#### Refine failed QoI locations

See the [subdivision guide](tools/micromesh_subdivide.md) for the CSV format, independent neighbor rings and hanging-node data. Use IDs from the exact mesh that produced the QoI results.

```powershell
python -m tools.micromesh_subdivide micromesh_density1_bc.vtk --elements 42 --four xy --local
python -m tools.micromesh_subdivide micromesh_density1_bc.vtk --csv failed.csv --rings 1 --node-rings 1 --axis Z 3 --local --output density1_z3.vtk
```

The first command splits only element 42 into four equal bricks. The second splits each selected parent into three equal segments along Z. **Local refinement is a single pass from a conforming mesh.** Abrupt transitions introduce hanging nodes. Use the default conforming mode for solvers that cannot enforce the exported constraints.

## Subdivision illustrations

![Four-way XY subdivision](docs/images/13_four_way_subdivision.svg)

*Conceptual diagram: one parent divided into four children in XY.*

![Three-way Z subdivision](docs/images/14_axial_subdivision.svg)

*Conceptual diagram: one parent divided into three children along Z.*

These diagrams illustrate the requested topology, not captured PyVista output or proof that the subdivision implementation is correct.

## Inspect Hex8 winding by element ID or at random

![Selected Hex8 element with local node numbering](docs/images/08_fem_winding.png)

*Production D1 cell 42: viewer reports PASS and minimum sampled determinant 0.00390625. This screenshot alone is not an independent full-mesh audit.*

```powershell
python -m tools.view_fem_winding micromesh_density1_yz_refined_bc.vtk --cell 42
```

See the [FEM winding viewer guide](tools/view_fem_winding.md) for controls, node order and audit criteria. Run from the project root with `FEM_MICROMESH_ROOT` set. If PowerShell is in the outputs folder, switch back first.

```powershell
Set-Location ..\FEMPyVistaUnstructuredGrid
```

Open element 42 by its zero-based cell ID. Close the window before starting another command.

```powershell
python -m tools.view_fem_winding micromesh_density1_bc.vtk --cell 42
```

Start a repeatable sequence of random elements. Press **R** for each subsequent draw. Change the seed for a different sequence.

```powershell
python -m tools.view_fem_winding micromesh_density3_bc.vtk --seed 123
```

**G** toggles global IDs alongside local labels 0 through 7. **A** shows the whole mesh for mouse selection. **Z** isolates the selected cell. Gold means PASS. Red indicates a failed or unverified cell. The viewer checks every element before displaying the selection. You can use any of the three densities, with or without `_bc`.

## Inspect the result

These examples use the refined mesh. If you stopped after step 2, substitute `micromesh_dirichlet.vtk` in both commands.

```powershell
python -m tools.view_micromesh micromesh_dirichlet_refined.vtk
python -m tools.view_fem_winding micromesh_dirichlet_refined.vtk --audit-only
```

- The [PyVista viewer guide](tools/view_micromesh.md) explains how to inspect the cantilever and stub by region. Region colors do not show nodal constraints.
- The [FEM winding guide](tools/view_fem_winding.md) explains the connectivity audit. Omit `--audit-only` to inspect individual elements and local node indices interactively.

## Examples and Python helpers

Run these examples from the project root or select the matching VS Code debug configuration.

| Example | PowerShell command |
| --- | --- |
| [Build a cantilever grid](examples/build_cantilever_grid.py) | `python -m examples.build_cantilever_grid` |
| [Merge the cantilever and stub](examples/merge_cantilever_and_stub.py) | `python -m examples.merge_cantilever_and_stub` |
| [Verify winding and shared nodes, then export](examples/verify_and_export_hex8_mesh.py) | `python -m examples.verify_and_export_hex8_mesh` |
| [View a saved micromesh](examples/view_micromesh.py) | `python -m examples.view_micromesh cantilever_with_stub.vtu` |

The export example saves `cantilever_with_stub.vtu` when you close its window. The viewer defaults to `micromesh.vtk` when launched without a filename.

Reusable functions: `from tools.hex8_fem import order_hex8_fem, reorder_grid_hex8_fem, verify_grid_hex8_fem`.

## Production meshes for HermiteHex64_Glenn

The beam spans X = 0–4, Y = 0–8 and Z = 0–12 inches. The stub spans Z = −3–0 inches. The production meshes have uniform Cartesian spacing and a 2:1 maximum cell aspect ratio.

| Density | Beam divisions X/Y/Z | Stub divisions X/Y/Z | Beam cells | Stub cells | Total cells | Nodes |
|---|---|---|---:|---:|---:|---:|
| D1 | 8/32/48 | 8/32/12 | 12,288 | 3,072 | 15,360 | 18,117 |
| D2 | 16/64/96 | 16/64/24 | 98,304 | 24,576 | 122,880 | 133,705 |
| D3 | 32/128/192 | 32/128/48 | 786,432 | 196,608 | 983,040 | 1,025,937 |

### Generate a fresh reproduction

Run from the mesh project root. Use a separate output folder to avoid overwriting existing production meshes. The divisions below match inspected production geometry; exact connectivity numbering and checkpoint fingerprint equivalence have not yet been established for direct regeneration.

```powershell
$env:FEM_MICROMESH_ROOT = [IO.Path]::GetFullPath(
    (Join-Path (Get-Location).Path "../FEMPyVistaUnstructuredGrid_Reproduction")
)
foreach ($d in 1..3) {
    $s = [int][Math]::Pow(2, $d - 1)
    $stem = "micromesh_density${d}_yz_refined"
    python -m tools.micromesh_gen --dimensions 4 8 12 --divisions (8*$s) (32*$s) (48*$s) --stub-length 3 --stub-divisions (8*$s) (32*$s) (12*$s) --output "$stem.vtk"
    if ($LASTEXITCODE -ne 0) { throw "Generation failed: D$d" }
    python -m tools.micromesh_dirichlet "$stem.vtk" --release-depth 1 --output "${stem}_bc.vtk"
    if ($LASTEXITCODE -ne 0) { throw "Tagging failed: D$d" }
    python -m tools.view_fem_winding "${stem}_bc.vtk" --audit-only
    if ($LASTEXITCODE -ne 0) { throw "Audit failed: D$d" }
}
```

### Production mesh views

Close each viewer before opening the next. Set `FEM_MICROMESH_ROOT` to the directory containing the meshes you intend to inspect.

#### Density 1

```powershell
python -m tools.view_micromesh micromesh_density1_yz_refined_bc.vtk
```

![Production density 1 mesh](docs/images/02_density1_mesh.png)

#### Density 2

```powershell
python -m tools.view_micromesh micromesh_density2_yz_refined_bc.vtk
```

![Production density 2 mesh](docs/images/03_density2_mesh.png)

#### Density 3

```powershell
python -m tools.view_micromesh micromesh_density3_yz_refined_bc.vtk
```

![Production density 3 mesh](docs/images/04_density3_mesh.png)

### Production boundary-condition views

| Geometric node tags | D1 | D2 | D3 |
|---|---:|---:|---:|
| All six fixed | 2,376 | 17,680 | 136,224 |
| Uy only | 90 | 306 | 1,122 |
| Unrestrained | 15,651 | 115,719 | 888,591 |

These are Hex8 input mesh tags, not the final Hermite support DOF counts or a complete description of the solver's tapered constraints.

#### Density 1 constraints

```powershell
python -m tools.view_micromesh micromesh_density1_yz_refined_bc.vtk --bc
```

![Density 1 Dirichlet tags](docs/images/05_density1_dirichlet.png)

#### Density 2 constraints

```powershell
python -m tools.view_micromesh micromesh_density2_yz_refined_bc.vtk --bc
```

![Density 2 Dirichlet tags](docs/images/06_density2_dirichlet.png)

#### Density 3 constraints

```powershell
python -m tools.view_micromesh micromesh_density3_yz_refined_bc.vtk --bc
```

![Density 3 Dirichlet tags](docs/images/07_density3_dirichlet.png)

### Continue to the companion solver

After verifying the mesh geometry, connectivity, tags and solver compatibility, open the sibling `HermiteHex64_Glenn` workspace. Keep `FEM_MICROMESH_ROOT` pointing to the verified mesh directory. Consult the companion README and `redwood_1500/README.md` for the formulation, loading, solve and convergence procedures. Do not reuse checkpoints with unverified regenerated meshes.

## Publication notes

Screenshots captured 2026-12-27, provisional RC1. Mesh image density assignments follow the supplied capture sequence; boundary-condition counts are visible in the corresponding screenshots. The subdivision graphics are schematics. Keep generated meshes, caches, private archives and personal paths out of the public repository. Review Git history and metadata separately before publication.


## Mesh generation performance development branch

The `perf/mesh-generation` branch keeps the original VTK merge, point order,
element row order, region/BC definitions, and binary VTK round-trip checks.
Winding now uses bounded NumPy batches and all eight Gauss Jacobians. A
second winding pass is skipped only when the reconstructed geometry's
ordered points, offsets, connectivity and cell types match the checked
in-process identity. The subsequent standalone Dirichlet tool still
validates its loaded input. Complete Cartesian incidence is verified using
every original node, every cell slot and every exact corner reference;
this proves face incidence (boundary once, interior twice) and interface
membership. Other conforming inputs retain the explicit face audit.

Every major stage prints start/finish timings and five-second heartbeats;
winding and corner-incidence batches report actual completed cells, percent,
throughput and ETA. Native VTK merge, read/write and other opaque operations
only give elapsed time. The existing vectorized Dirichlet mask is retained.

~~~powershell
python -m tools.benchmark_mesh --cells 4096
python -m unittest tools.test_mesh_performance
# Optional Numba backend; compile overhead is reported separately.
python -m pip install numba
$env:NUMBA_NUM_THREADS = "4"
python -m tools.benchmark_mesh --cells 4096 --numba
$env:FEM_MESH_NUMBA = "1"  # opt in for generator commands
~~~

Short Linux fixture (Python 3.12, NumPy 2.3.5, PyVista 0.49.3, VTK 9.3.1):
4,096 scrambled bricks / 32,768 Gauss points, scalar 1.695 s vs NumPy
0.0318 s (53.3x), four-thread Numba 0.0276 s after 1.741 s warmup.
For a separate 1,920-cell generate + tag + VTK read/write CLI fixture,
wall time including interpreter startup was 4.70 s before vs 2.58 s
after (1.82x). Original point and cell IDs, connectivity, region tags,
Dirichlet data, field data and all stored Jacobians matched exactly in
that VTK fixture. These are small measurements, not D3 predictions.
