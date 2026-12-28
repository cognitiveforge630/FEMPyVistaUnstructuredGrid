
import numpy as np
import pyvista as pv

# -----------------------------------------
# CANTILEVER
# -----------------------------------------

Lx, Ly, Lz = 4.0, 8.0, 12.0
nx, ny, nz = 4, 8, 12

uniform_grid = pv.ImageData(
    dimensions=(nx + 1, ny + 1, nz + 1),
    spacing=(Lx / nx, Ly / ny, Lz / nz),
    origin=(0.0, 0.0, 0.0)
)

cantilever = uniform_grid.cast_to_unstructured_grid()

# -----------------------------------------
# STUB
# -----------------------------------------

stub_Lz = 3.0
stub_nz = 6

stub_uniform_grid = pv.ImageData(
    dimensions=(nx + 1, ny + 1, stub_nz + 1),
    spacing=(Lx / nx, Ly / ny, stub_Lz / stub_nz),
    origin=(0.0, 0.0, -stub_Lz)
)

stub = stub_uniform_grid.cast_to_unstructured_grid()

# -----------------------------------------
# IDENTIFY ELEMENT REGIONS
# -----------------------------------------

cantilever.cell_data["region"] = np.zeros(
    cantilever.n_cells, dtype=np.int32
)

stub.cell_data["region"] = np.ones(
    stub.n_cells, dtype=np.int32
)

# -----------------------------------------
# MERGE INTO ONE CONTIGUOUS MESH
# -----------------------------------------

grid = cantilever.merge(
    stub,
    merge_points=True,
    tolerance=0.0
)

# -----------------------------------------
# DISPLAY
# -----------------------------------------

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
