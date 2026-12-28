"""View a saved VTK/VTU micromesh, colored by element region."""
import argparse
from tools.mesh_paths import resolve_mesh
from pathlib import Path

import numpy as np
import pyvista as pv


def show_constraints(plotter, grid):
    """Display the stored nodal masks without inferring constraints from geometry."""
    flags = np.asarray(grid.point_data.get('fixed_dofs'))
    if flags.shape != (grid.n_points, 6) or not np.isin(flags, [0, 1]).all():
        raise ValueError('Expected six binary fixed_dofs per node. Run tools.micromesh_dirichlet first.')
    fixed = flags.all(axis=1)
    y_only = (flags == [0, 1, 0, 0, 0, 0]).all(axis=1)
    free = ~flags.any(axis=1)
    if not (fixed | y_only | free).all():
        raise ValueError('Mesh contains unsupported partial restraints beyond Uy-only.')
    plotter.add_mesh(grid, style='wireframe', color='white', opacity=0.12)
    legend = []
    for mask, label, color, size in [
        (fixed, 'All 6 fixed', 'tomato', 5),
        (y_only, 'Uy only', 'cyan', 9),
    ]:
        if mask.any():
            plotter.add_points(grid.points[mask], color=color, point_size=size,
                               render_points_as_spheres=True)
        legend.append([f'{label} ({mask.sum()})', color])
    plotter.add_legend(legend, loc='upper right')
    print(f'Fully fixed: {fixed.sum()}, Uy only: {y_only.sum()}, free: {free.sum()}')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('mesh', nargs='?', type=Path,
                        default=Path('micromesh.vtk'),
                        help='Mesh filename relative to FEM_MICROMESH_ROOT, or an absolute path.')
    parser.add_argument('--bc', action='store_true',
                        help='Show Dirichlet restraints instead of region colors.')
    args = parser.parse_args()
    try:
        args.mesh = resolve_mesh(args.mesh)
    except ValueError as exc:
        parser.error(str(exc))
    if args.mesh.suffix.lower() not in ('.vtk', '.vtu'):
        parser.error('Expected a .vtk or .vtu file.')
    if not args.mesh.is_file():
        parser.error(f'Mesh file not found: {args.mesh}')

    grid = pv.read(args.mesh)
    if not isinstance(grid, pv.UnstructuredGrid):
        parser.error('Expected an unstructured grid.')
    if grid.n_cells == 0 or not np.all(grid.celltypes == pv.CellType.HEXAHEDRON):
        parser.error('Expected a nonempty Hex8 mesh.')
    if 'region' not in grid.cell_data:
        parser.error('Missing region cell data.')
    regions = np.asarray(grid.cell_data['region'])
    if regions.shape != (grid.n_cells,) or set(np.unique(regions)) != {0, 1}:
        parser.error('Expected region IDs 0 (cantilever) and 1 (stub).')

    print(f'Mesh: {args.mesh.resolve()}')
    print(f'Global nodes: {grid.n_points}')
    print(f'Global elements: {grid.n_cells}')
    print(f'Cantilever elements: {np.count_nonzero(regions == 0)}')
    print(f'Stub elements: {np.count_nonzero(regions == 1)}')

    plotter = pv.Plotter()
    if args.bc:
        try:
            show_constraints(plotter, grid)
        except ValueError as exc:
            plotter.close()
            parser.error(str(exc))
    else:
        plotter.add_mesh(grid, scalars='region', preference='cell',
                         cmap=['steelblue', 'orange'], clim=(0, 1),
                         categories=True, show_edges=True, show_scalar_bar=False)
        plotter.add_legend([['Cantilever', 'steelblue'], ['Stub', 'orange']],
                           loc='upper right')
    plotter.add_axes()
    plotter.show_bounds()
    plotter.show()


if __name__ == '__main__':
    main()
