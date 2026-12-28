import pyvista as pv

# Exterior dimensions (inches)
Lx = 4.0
Ly = 8.0
Lz = 12.0

# Number of element divisions
nx = 4
ny = 8
nz = 12

# Element dimensions
dx = Lx / nx
dy = Ly / ny
dz = Lz / nz

# Create the initial uniform grid
uniform_grid = pv.ImageData(
    dimensions=(nx + 1, ny + 1, nz + 1),
    spacing=(dx, dy, dz),
    origin=(0.0, 0.0, 0.0)
)

# Convert to an unstructured grid
grid = uniform_grid.cast_to_unstructured_grid()

# Display the grid
plotter = pv.Plotter()
plotter.add_mesh(grid, show_edges=True)
plotter.add_axes()
plotter.show_bounds()
plotter.show()
