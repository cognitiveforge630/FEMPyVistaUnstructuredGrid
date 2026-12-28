
from tools.mesh_paths import export_path
import numpy as np
import pyvista as pv

from tools.hex8_fem import reorder_grid_hex8_fem, verify_grid_hex8_fem





# =========================================
# CANTILEVER
# =========================================

Lx, Ly, Lz = 4.0, 8.0, 12.0
nx, ny, nz = 4, 8, 12

uniform_grid = pv.ImageData(
    dimensions=(nx + 1, ny + 1, nz + 1),
    spacing=(Lx / nx, Ly / ny, Lz / nz),
    origin=(0.0, 0.0, 0.0)
)

cantilever = uniform_grid.cast_to_unstructured_grid()


# =========================================
# STUB
# =========================================

stub_Lz = 3.0
stub_nz = 6

stub_uniform_grid = pv.ImageData(
    dimensions=(nx + 1, ny + 1, stub_nz + 1),
    spacing=(Lx / nx, Ly / ny, stub_Lz / stub_nz),
    origin=(0.0, 0.0, -stub_Lz)
)

stub = stub_uniform_grid.cast_to_unstructured_grid()


# =========================================
# IDENTIFY ELEMENT REGIONS
# =========================================

cantilever.cell_data["region"] = np.zeros(
    cantilever.n_cells, dtype=np.int32
)

stub.cell_data["region"] = np.ones(
    stub.n_cells, dtype=np.int32
)


# =========================================
# MERGE INTO ONE CONTIGUOUS MESH
# =========================================

grid = cantilever.merge(
    stub,
    merge_points=True,
    tolerance=0.0
)

print("\nMERGED GRID")
print(f"Global nodes: {grid.n_points}")
print(f"Global elements: {grid.n_cells}")
print(f"Cell types: {np.unique(grid.celltypes)}")


# =========================================
# CORRECT FEM WINDING ORDER
# =========================================

grid = reorder_grid_hex8_fem(grid)


# =========================================
# VERIFY 100% OF THE ELEMENTS
# =========================================

verify_grid_hex8_fem(grid)


# =========================================
# GLOBAL FEM COORDINATES AND CONNECTIVITY
# =========================================

points = grid.points

connectivity = grid.cell_connectivity.reshape(-1, 8)

regions = grid.cell_data["region"]

print("\nFINAL FEM GRID")
print(f"Global nodes: {grid.n_points}")
print(f"Global elements: {grid.n_cells}")
print(f"Cell types: {np.unique(grid.celltypes)}")
print(f"Points shape: {points.shape}")
print(f"Connectivity shape: {connectivity.shape}")


# =========================================
# VERIFY SHARED INTERFACE NODES
# =========================================

cantilever_nodes = np.unique(
    connectivity[regions == 0]
)

stub_nodes = np.unique(
    connectivity[regions == 1]
)

shared_nodes = np.intersect1d(
    cantilever_nodes,
    stub_nodes
)

expected_shared_nodes = (nx + 1) * (ny + 1)

expected_global_nodes = (
    (nx + 1) * (ny + 1) * (nz + stub_nz + 1)
)

expected_global_cells = nx * ny * (nz + stub_nz)

if grid.n_points != expected_global_nodes:
    raise ValueError("Incorrect global node count.")

if grid.n_cells != expected_global_cells:
    raise ValueError("Incorrect global element count.")

if len(shared_nodes) != expected_shared_nodes:
    raise ValueError("Incorrect shared interface node count.")

if not np.all(grid.points[shared_nodes, 2] == 0.0):
    raise ValueError("Shared nodes are not on Z = 0.")

print(f"Shared interface nodes: {len(shared_nodes)}")
print("INTERFACE CONNECTIVITY: PASS")


# =========================================
# DISPLAY
# =========================================

plotter = pv.Plotter()

plotter.add_mesh(
    grid,
    scalars="region",
    cmap=["steelblue", "orange"],
    categories=True,
    show_edges=True,
    show_scalar_bar=False
)

plotter.add_legend([
    ["Cantilever", "steelblue"],
    ["Stub", "orange"]
])

plotter.add_axes()
plotter.show_bounds()
plotter.show()

# =========================================
# SAVE THE VERIFIED FEM MESH
# =========================================

grid.save(export_path("cantilever_with_stub.vtu"), binary=True)

print("Mesh successfully saved.")