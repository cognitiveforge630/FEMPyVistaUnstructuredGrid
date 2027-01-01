"""Assign zero-valued six-DOF Dirichlet conditions to the stub."""
import argparse
from pathlib import Path
import numpy as np
import pyvista as pv
from tools.mesh_paths import resolve_mesh, export_path
from tools.micromesh_gen import validate_connectivity
from tools.mesh_progress import Progress, stage


def validate_mesh(grid, *, verified=None):
    if not isinstance(grid, pv.UnstructuredGrid) or not grid.n_cells or not np.all(grid.celltypes == pv.CellType.HEXAHEDRON):
        raise ValueError('Expected a nonempty Hex8 unstructured grid.')
    x,y,z = (np.unique(grid.points[:,i]) for i in range(3))
    if not (z[0] < 0 < z[-1]) or 0 not in z:
        raise ValueError('Expected stub and beam separated at Z=0.')
    r = np.asarray(grid.cell_data['region'])
    zz = grid.points[grid.cell_connectivity.reshape(-1,8),2]
    if r.shape != (grid.n_cells,) or not np.all(((r==1)&(zz.max(axis=1)<=0))|((r==0)&(zz.min(axis=1)>=0))):
        raise ValueError('Invalid region tags or interface geometry.')
    validate_connectivity(grid,(len(x)-1,len(y)-1,np.count_nonzero(z>0)),(len(x)-1,len(y)-1,np.count_nonzero(z<0)), verified=verified)


def apply_dirichlet(grid, release_depth=1.0):
    if not np.isfinite(release_depth) or release_depth <= 0:
        raise ValueError('Release depth must be positive and finite.')
    p = grid.points
    z = p[:,2]
    fixed = np.zeros((grid.n_points,6),dtype=np.uint8)
    deep = z < -release_depth
    released = (z >= -release_depth)&(z <= 0)
    sides = released & ((p[:,1]==p[:,1].min())|(p[:,1]==p[:,1].max()))
    fixed[deep,:] = 1
    fixed[sides,1] = 1
    grid.point_data['fixed_dofs'] = fixed
    grid.point_data['dirichlet_values'] = np.zeros((grid.n_points,6))
    grid.field_data['release_depth'] = np.array([release_depth])
    print(f'Fully fixed nodes: {deep.sum()}; Y-only fixed nodes: {sides.sum()}; fully free nodes: {(~fixed.any(axis=1)).sum()}')
    print(f'Fixed DOFs: {fixed.sum()}; free DOFs: {fixed.size-fixed.sum()}')
    return grid


def export(grid, source, output):
    if output.suffix.lower() not in ('.vtk','.vtu') or output.resolve()==source.resolve():
        raise ValueError('Use a different output filename ending in .vtk or .vtu.')
    stage("VTK binary export", grid.save, output,binary=True)
    loaded = stage("VTK round-trip read", pv.read, output)
    with Progress("VTK round-trip data comparison"):
        for name in ('points','cell_connectivity','celltypes','offset'):
            if not np.array_equal(getattr(grid,name),getattr(loaded,name)):
                raise ValueError(f'Round-trip mismatch: {name}')
        for attr in ('point_data','cell_data','field_data'):
            a,b = getattr(grid,attr),getattr(loaded,attr)
            if set(a.keys()) != set(b.keys()) or any(not np.array_equal(a[k],b[k]) for k in a.keys()):
                raise ValueError(f'Round-trip mismatch: {attr}')
    print(f'EXPORT ROUND-TRIP: PASS\nMesh saved: {output}')


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('mesh',type=Path)
    p.add_argument('--output',type=Path)
    p.add_argument('--release-depth',type=float,default=1.)
    a=p.parse_args()
    try:
        source=resolve_mesh(a.mesh)
        grid=stage("read raw mesh", pv.read, source)
        stage("validate raw mesh", validate_mesh, grid)
        stage("Dirichlet tagging", apply_dirichlet, grid,a.release_depth)
        export(grid,source,export_path(a.output or Path(source.stem + '_dirichlet' + source.suffix)))
    except (ValueError,OSError,KeyError) as e:
        p.exit(1,f'ERROR: {e}\n')

if __name__=='__main__':
    main()

