# Micromesh Generator — Usage Guide

**Module:** `tools/micromesh_gen.py`

Generate a unified, conforming, axis-aligned Hex8 cantilever and stub mesh with standard FEM winding order. The generator runs without opening a PyVista window and exports a binary VTK mesh.

## 1. Getting started

Open the VS Code workspace and use a PowerShell terminal at the project root (the directory containing `tools`). Install dependencies if necessary:

```powershell
python -m pip install -r requirements.txt
```

Display the built-in command-line help:

```powershell
python -m tools.micromesh_gen --help
```

Generate the default mesh:

```powershell
python -m tools.micromesh_gen
```

This writes `micromesh.vtk` under `FEM_MICROMESH_ROOT` or in the working directory when unset.

## 2. Complete example

```powershell
python -m tools.micromesh_gen `
    --dimensions 4 8 12 `
    --divisions 4 8 12 `
    --stub-length 3 `
    --stub-divisions 4 8 6 `
    --output micromesh.vtk
```

The PowerShell backtick must be the last character on each continued line. All arguments are optional; omitted arguments retain their own defaults.

```text
                 Stub             Cantilever
             6 Z divisions      12 Z divisions
           |--------------|------------------------|
Z         -3              0                       12
                          ^
                     Shared XY plane
```

Both regions occupy X = 0 to 4 and Y = 0 to 8 inches. The cantilever occupies Z = 0 to 12; the stub occupies Z = -3 to 0. Neither region is translated after creation.

## 3. Command-line argument reference

| Argument | Values | Default | Purpose |
|---|---|---|---|
| `--dimensions` | LX LY LZ | 4 8 12 | Cantilever exterior dimensions in inches |
| `--divisions` | NX NY NZ | 4 8 12 | Cantilever element divisions |
| `--stub-length` | LENGTH | 3 | Stub length along negative Z, in inches |
| `--stub-divisions` | NX NY NZ | 4 8 6 | Stub element divisions |
| `--output` | PATH | micromesh.vtk | Output `.vtk` or `.vtu` filename |
| `--help`, `-h` | None | — | Print help and exit |

### 3.1 `--dimensions LX LY LZ`

```powershell
python -m tools.micromesh_gen --dimensions 6 8 24 --output larger_beam.vtk
```

Sets the exterior dimensions, not the element dimensions. Here the beam is 6 × 8 × 24 inches. The stub automatically inherits the beam's X and Y dimensions. With default divisions, beam elements measure 1.5 × 1 × 2 inches. Dimensions must be finite positive numbers; decimals are allowed.

### 3.2 `--divisions NX NY NZ`

```powershell
python -m tools.micromesh_gen --divisions 4 8 24 --output beam_z_refined.vtk
```

Sets the number of elements along each axis, not the number of nodes. There are NX+1, NY+1 and NZ+1 nodal positions along the respective axes. With default dimensions, beam elements measure 1 × 1 × 0.5 inches. All divisions must be positive integers. When changing X or Y divisions, also change the corresponding stub divisions.

### 3.3 `--stub-length LENGTH`

```powershell
python -m tools.micromesh_gen --stub-length 6 --output longer_stub.vtk
```

Extends the stub from Z = -6 to Z = 0, without moving the cantilever. With six default stub Z divisions, stub elements are one inch long in Z. The length must be finite and positive.

### 3.4 `--stub-divisions NX NY NZ`

```powershell
python -m tools.micromesh_gen --stub-divisions 4 8 12 --output stub_z_refined.vtk
```

Sets the stub element counts independently of the beam. With the default three-inch stub length, its elements measure 1 × 1 × 0.25 inches. The Z division count can differ freely from the beam. X and Y counts must match the beam for a conforming interface.

To refine X and Y in both regions:

```powershell
python -m tools.micromesh_gen --divisions 8 16 12 --stub-divisions 8 16 6 --output xy_refined.vtk
```

The generator rejects mismatched interface divisions; it does not create hanging-node constraints or silently adjust the requested counts.

### 3.5 `--output PATH`

```powershell
python -m tools.micromesh_gen --output "meshes/Study 01.vtk"
python -m tools.micromesh_gen --output meshes/study02.vtu
```

Selects the output path. Relative names use `FEM_MICROMESH_ROOT` when set. Missing parent directories are created automatically. `.vtk` is legacy VTK; `.vtu` is XML Unstructured Grid. Both are written in binary mode. Quote paths containing spaces. Use a unique filename for each study because an existing file may be overwritten.

### 3.6 `--help` / `-h`

```powershell
python -m tools.micromesh_gen --help
```

Prints the supported arguments without generating a mesh.

## 4. Verified three-level density study

These are the three meshes successfully generated on December 23, 2026, using Windows PowerShell 5.1. Run the commands from the project root. The beam remains 4 × 8 × 12 inches and the stub remains 3 inches long. Each successive level doubles divisions along all three axes, multiplying the element count by eight.

### 4.1 Density 1

```powershell
python -m tools.micromesh_gen `
    --dimensions 4 8 12 `
    --divisions 8 16 24 `
    --stub-length 3 `
    --stub-divisions 8 16 12 `
    --output micromesh_density1.vtk
```

Recorded successful console output (absolute output path shortened):

```text
Merged nodes: 5661; cells: 4608
Elements reordered: 3072

FEM WINDING VERIFICATION: PASS
Elements verified: 4608
Gauss points verified: 36864
Minimum detJ: 0.00781250
Maximum detJ: 0.01562500
Global nodes: 5661; Hex8 elements: 4608
Shared interface nodes: 153; shared faces: 128
Faces verified: 14816
GLOBAL CONNECTIVITY AND INTERFACE: PASS
EXPORT ROUND-TRIP: PASS
Mesh saved: ...\micromesh_density1.vtk
```

### 4.2 Density 2

```powershell
python -m tools.micromesh_gen `
    --dimensions 4 8 12 `
    --divisions 16 32 48 `
    --stub-length 3 `
    --stub-divisions 16 32 24 `
    --output micromesh_density2.vtk
```

Recorded successful console output (absolute output path shortened):

```text
Merged nodes: 40953; cells: 36864
Elements reordered: 24576

FEM WINDING VERIFICATION: PASS
Elements verified: 36864
Gauss points verified: 294912
Minimum detJ: 0.00097656
Maximum detJ: 0.00195312
Global nodes: 40953; Hex8 elements: 36864
Shared interface nodes: 561; shared faces: 512
Faces verified: 114560
GLOBAL CONNECTIVITY AND INTERFACE: PASS
EXPORT ROUND-TRIP: PASS
Mesh saved: ...\micromesh_density2.vtk
```

### 4.3 Density 3

```powershell
python -m tools.micromesh_gen `
    --dimensions 4 8 12 `
    --divisions 32 64 96 `
    --stub-length 3 `
    --stub-divisions 32 64 48 `
    --output micromesh_density3.vtk
```

Recorded successful console output (absolute output path shortened):

```text
Merged nodes: 311025; cells: 294912
Elements reordered: 196608

FEM WINDING VERIFICATION: PASS
Elements verified: 294912
Gauss points verified: 2359296
Minimum detJ: 0.00012207
Maximum detJ: 0.00024414
Global nodes: 311025; Hex8 elements: 294912
Shared interface nodes: 2145; shared faces: 2048
Faces verified: 900608
GLOBAL CONNECTIVITY AND INTERFACE: PASS
EXPORT ROUND-TRIP: PASS
Mesh saved: ...\micromesh_density3.vtk
```

### 4.4 Density comparison

| Stage | Beam elements | Stub elements | Total elements | Global nodes | Shared interface nodes |
|---|---:|---:|---:|---:|---:|
| D1 | 3,072 | 1,536 | 4,608 | 5,661 | 153 |
| D2 | 24,576 | 12,288 | 36,864 | 40,953 | 561 |
| D3 | 196,608 | 98,304 | 294,912 | 311,025 | 2,145 |

All three runs reported PASS for FEM winding, global connectivity and interface, and export round-trip verification. These results are transcribed from the supplied console logs, not independently rerun.

For matching X/Y divisions, total elements = NX × NY × (NZ + stub_NZ), global nodes = (NX+1) × (NY+1) × (NZ+stub_NZ+1), and interface nodes = (NX+1) × (NY+1).

The maximum element aspect ratio is 2:1 at every level. These are mesh density levels only; they do not establish FEM solution or QoI convergence.

## 5. Console verification

Expected output for the default mesh (output path varies):

```text
Merged nodes: 855; cells: 576
Elements reordered: 384

FEM WINDING VERIFICATION: PASS
Elements verified: 576
Gauss points verified: 4608
Minimum detJ: 0.06250000
Maximum detJ: 0.12500000
Global nodes: 855; Hex8 elements: 576
Shared interface nodes: 45; shared faces: 32
Faces verified: 1928
GLOBAL CONNECTIVITY AND INTERFACE: PASS
EXPORT ROUND-TRIP: PASS
Mesh saved: .../micromesh.vtk
```

The generator checks all elements for standard Hex8 winding, correct cell type and positive Jacobian determinants at eight Gauss points. It checks global node and element counts, valid node references, duplicate or unused nodes, repeated nodes within elements, region counts, shared interface nodes and faces, and exterior/interior face incidence. After writing, it reloads the file and compares coordinates, connectivity, offsets, cell types and the four FEM cell data arrays.

For rectangular bricks, det(J) = dx × dy × dz / 8. The default beam has det(J) = 0.125 in³ and the stub has det(J) = 0.0625 in³.

An example of an invalid command:

```powershell
python -m tools.micromesh_gen --stub-divisions 8 16 6
```

This fails because the default beam has only 4 × 8 X/Y divisions. Check the error message and correct the arguments. A failed export round-trip may leave a file on disk; do not use it as a verified mesh.

## 6. Load the exported mesh

```python
import pyvista as pv
from tools.hex8_fem import verify_grid_hex8_fem

grid = pv.read("micromesh.vtk")
verify_grid_hex8_fem(grid)

points = grid.points
connectivity = grid.cell_connectivity.reshape(-1, 8)
regions = grid.cell_data["region"]

print(points.shape)
print(connectivity.shape)
```

| Stored data | Meaning |
|---|---|
| `grid.points` | Global XYZ coordinates |
| `grid.cell_connectivity` | Global node IDs in FEM winding order |
| `grid.celltypes` | VTK_HEXAHEDRON (12) |
| `grid.cell_data["region"]` | 0 = cantilever; 1 = stub |
| `grid.cell_data["detJ"]` | Eight Gauss-point Jacobian determinants per element |
| `grid.cell_data["min_detJ"]` | Minimum determinant per element |
| `grid.cell_data["max_detJ"]` | Maximum determinant per element |
| `grid.field_data["length_units"]` | Length unit metadata: inches |

The current export round-trip checks the four cell data arrays but does not explicitly verify field data such as length units.

## 7. Optional Python API

```python
from tools.micromesh_gen import generate_mesh

grid = generate_mesh(
    dimensions=(4.0, 8.0, 12.0),
    divisions=(4, 8, 12),
    stub_length=3.0,
    stub_divisions=(4, 8, 6),
)
grid.save("micromesh.vtk", binary=True)
```

The function performs geometry and connectivity checks and returns the grid. The CLI additionally performs the export round-trip verification; calling `grid.save()` directly does not invoke that verification.

## 8. Scope and limitations

The generator supports conforming, axis-aligned rectangular Hex8 meshes. It does not assign boundary conditions, materials or loads, solve the FEM equations, or enforce a separate aspect-ratio limit. Winding and topology checks are not a substitute for solution verification. The default console example in Section 5 is an analytical expectation. Section 4 records the supplied successful runtime logs for Density 1–3.
