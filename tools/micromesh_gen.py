"""Generate a conforming, axis-aligned Hex8 cantilever and stub mesh."""
import argparse
from tools.mesh_paths import export_path
from pathlib import Path

import numpy as np
import pyvista as pv

from tools.hex8_fem import reorder_grid_hex8_fem, verify_grid_hex8_fem, has_verified_geometry, connectivity
from tools.mesh_progress import Progress, stage


def generate_mesh(dimensions, divisions, stub_length, stub_divisions):
    Lx, Ly, Lz = dimensions
    nx, ny, nz = divisions
    stub_nx, stub_ny, stub_nz = stub_divisions
    if not np.all(np.isfinite([Lx, Ly, Lz, stub_length])) or min(Lx, Ly, Lz, stub_length) <= 0:
        raise ValueError('All dimensions must be finite and positive.')
    if any(not isinstance(n, (int, np.integer)) or n <= 0 for n in (*divisions, *stub_divisions)):
        raise ValueError('All divisions must be positive integers.')
    if (nx, ny) != (stub_nx, stub_ny):
        raise ValueError('Stub X/Y divisions must match cantilever X/Y divisions for a conforming interface.')

    with Progress("build beam structured grid"):
        cantilever = pv.ImageData(
            dimensions=(nx+1, ny+1, nz+1),
            spacing=(Lx/nx, Ly/ny, Lz/nz),
            origin=(0., 0., 0.)
        ).cast_to_unstructured_grid()
    # Build the stub with an explicit exact zero interface coordinate.
    x, y, z = np.meshgrid(
        np.unique(cantilever.points[:, 0]),
        np.unique(cantilever.points[:, 1]),
        np.linspace(-stub_length, 0, stub_nz+1), indexing='ij'
    )
    with Progress("build stub structured grid"):
        stub = pv.StructuredGrid(x, y, z).cast_to_unstructured_grid()
    cantilever.cell_data['region'] = np.zeros(cantilever.n_cells, dtype=np.int32)
    stub.cell_data['region'] = np.ones(stub.n_cells, dtype=np.int32)
    grid = stage("merge beam and stub", cantilever.merge, stub, merge_points=True, tolerance=0.0)
    print(f'Merged nodes: {grid.n_points}; cells: {grid.n_cells}')
    grid, proof = reorder_grid_hex8_fem(grid, return_verified=True)
    validate_connectivity(grid, divisions, stub_divisions, verified=proof)
    grid.field_data['length_units'] = ['inches']
    return grid


def validate_connectivity(grid, divisions, stub_divisions, *, verified=None):
    with Progress("global connectivity and interface"):
        return _validate_connectivity(grid, divisions, stub_divisions, verified)

def _validate_connectivity(grid, divisions, stub_divisions, verified):
    nx, ny, nz = divisions
    sx, sy, sz = stub_divisions
    if not has_verified_geometry(grid, verified):
        verify_grid_hex8_fem(grid)
    else:
        print("Verified winding identity unchanged; no duplicate Gauss pass", flush=True)
    conn = connectivity(grid)
    regions = grid.cell_data['region']
    expected_nodes = (nx+1)*(ny+1)*(nz+sz+1)
    if grid.n_points != expected_nodes or grid.n_cells != nx*ny*nz+sx*sy*sz:
        raise ValueError('Incorrect global node or cell count.')
    if np.any(conn < 0) or np.any(conn >= grid.n_points):
        raise ValueError('Invalid global node reference.')
    # A complete Cartesian cell lattice with all eight exact corner IDs
    # proves node uniqueness/use, face incidence and the shared interface.
    # Fall back to the original explicit face audit for other geometries.
    if tensor_connectivity(grid, conn, regions, divisions, stub_divisions):
        faces = (nx+1)*ny*(nz+sz) + nx*(ny+1)*(nz+sz) + nx*ny*(nz+sz+1)
        print(f'Global nodes: {grid.n_points}; Hex8 elements: {grid.n_cells}')
        print(f'Shared interface nodes: {(nx+1)*(ny+1)}; shared faces: {nx*ny}')
        print(f'Faces verified by complete tensor incidence: {faces}')
        print('GLOBAL CONNECTIVITY AND INTERFACE: PASS')
        return
    if np.unique(conn).size != grid.n_points or np.unique(grid.points, axis=0).shape[0] != grid.n_points:
        raise ValueError('Unused or duplicate global nodes.')
    if np.any(np.diff(np.sort(conn, axis=1), axis=1) == 0):
        raise ValueError('Repeated node within an element.')
    if set(np.unique(regions)) != {0, 1} or np.count_nonzero(regions == 0) != nx*ny*nz or np.count_nonzero(regions == 1) != sx*sy*sz:
        raise ValueError('Incorrect region counts.')
    shared = np.intersect1d(conn[regions == 0], conn[regions == 1])
    plane = np.flatnonzero(grid.points[:,2] == 0)
    if len(shared) != (nx+1)*(ny+1) or not np.array_equal(shared, plane):
        raise ValueError('Incorrect shared interface nodes.')
    # Verify every face: exterior faces once, interior faces twice.
    faces = np.array([[0,1,2,3],[4,5,6,7],[0,1,5,4],[1,2,6,5],[2,3,7,6],[3,0,4,7]])
    face_ids = np.sort(conn[:,faces].reshape(-1,4), axis=1)
    unique_faces, inverse, counts = np.unique(face_ids, axis=0, return_inverse=True, return_counts=True)
    xyz = grid.points[unique_faces]
    lo, hi = grid.points.min(axis=0), grid.points.max(axis=0)
    exterior = np.any(np.all(xyz == lo, axis=1) | np.all(xyz == hi, axis=1), axis=1)
    if np.any(counts != np.where(exterior, 1, 2)):
        raise ValueError('Invalid face incidence: gap, overlap or nonmanifold face.')
    interface = np.all(xyz[:,:,2] == 0, axis=1)
    face_regions = np.repeat(regions, 6)
    if np.count_nonzero(interface) != nx*ny or not np.all(np.bincount(inverse.ravel(), weights=(face_regions == 1), minlength=len(counts))[interface] == 1):
        raise ValueError('Interface faces do not connect both regions.')
    print(f'Global nodes: {grid.n_points}; Hex8 elements: {grid.n_cells}')
    print(f'Shared interface nodes: {len(shared)}; shared faces: {nx*ny}')
    print(f'Faces verified: {len(counts)}')
    print('GLOBAL CONNECTIVITY AND INTERFACE: PASS')


def tensor_connectivity(grid, conn, regions, divisions, stub_divisions):
    nx, ny, nz = divisions
    sx, sy, sz = stub_divisions
    if (nx,ny)!=(sx,sy):
        return False
    p = grid.points
    axes = [np.unique(p[:,i]) for i in range(3)]
    shape = (nx+1,ny+1,nz+sz+1)
    if tuple(map(len,axes))!=shape or axes[2][sz]!=0:
        return False
    if not np.isfinite(p).all():
        raise ValueError("Nonfinite point coordinates")
    idx = np.column_stack([np.searchsorted(a,p[:,i]) for i,a in enumerate(axes)])
    nodes = np.full(shape,-1,dtype=np.int64)
    nodes[tuple(idx.T)] = np.arange(len(p))
    if np.any(nodes<0):
        raise ValueError("Duplicate or missing global nodes")
    lower = idx[conn[:,0]]
    cellshape = (nx,ny,nz+sz)
    if np.any(lower>=cellshape):
        raise ValueError("Invalid lower corner")
    slots = np.full(cellshape,-1,dtype=np.int64)
    slots[tuple(lower.T)] = np.arange(len(conn))
    if np.any(slots<0):
        raise ValueError("Missing or duplicate cells")
    offsets = ((0,0,0),(1,0,0),(1,1,0),(0,1,0),(0,0,1),(1,0,1),(1,1,1),(0,1,1))
    with Progress("exact Cartesian corner incidence",len(conn)) as progress:
        for start in range(0,len(conn),16384):
            end = min(start+16384,len(conn))
            for j,corner in enumerate(offsets):
                if not np.array_equal(conn[start:end,j],nodes[tuple((lower[start:end]+corner).T)]):
                    raise ValueError("Incorrect tensor cell corner")
            progress.done = end
    if not np.array_equal(regions,(lower[:,2]<sz).astype(np.int32)):
        raise ValueError("Incorrect region or interface geometry")
    return True


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--dimensions', nargs=3, type=float, default=(4.,8.,12.), metavar=('LX','LY','LZ'))
    parser.add_argument('--divisions', nargs=3, type=int, default=(4,8,12), metavar=('NX','NY','NZ'))
    parser.add_argument('--stub-length', type=float, default=3.)
    parser.add_argument('--stub-divisions', nargs=3, type=int, default=(4,8,6), metavar=('NX','NY','NZ'))
    parser.add_argument('--output', type=Path, default=Path('micromesh.vtk'))
    args = parser.parse_args()
    if args.output.suffix.lower() not in ('.vtk', '.vtu'):
        parser.error('Output must end in .vtk or .vtu.')
    try:
        grid = generate_mesh(args.dimensions, args.divisions, args.stub_length, args.stub_divisions)
        args.output = export_path(args.output)
        stage("VTK binary export", grid.save, args.output, binary=True)
        loaded = stage("VTK round-trip read", pv.read, args.output)
        with Progress("VTK round-trip data comparison"):
            for name in ('points','cell_connectivity','celltypes','offset'):
                if not np.array_equal(getattr(grid,name), getattr(loaded,name)):
                    raise ValueError(f'Export round-trip mismatch: {name}')
            for name in ('region','detJ','min_detJ','max_detJ'):
                if not np.array_equal(grid.cell_data[name], loaded.cell_data[name]):
                    raise ValueError(f'Export round-trip mismatch: {name}')
            if not np.array_equal(grid.field_data['length_units'], loaded.field_data['length_units']):
                raise ValueError('Export round-trip mismatch: length_units')
        print('EXPORT ROUND-TRIP: PASS')
        print(f'Mesh saved: {args.output.resolve()}')
    except (ValueError, OSError) as exc:
        parser.exit(1, f'ERROR: {exc}\n')


if __name__ == '__main__':
    main()

