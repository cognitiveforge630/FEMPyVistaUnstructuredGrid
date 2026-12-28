"""Refine selected Hex8 cells locally or with conforming cuts."""
import argparse
import csv
import math
from tools.local_hex8 import local_split
from pathlib import Path
import numpy as np
import pyvista as pv
from tools.mesh_paths import resolve_mesh, export_path
from tools.hex8_fem import reorder_grid_hex8_fem
from tools.micromesh_dirichlet import validate_mesh, apply_dirichlet, export


def read_selection(path):
    """Read one or both zero-based ID columns, allowing blank entries."""
    elements, nodes = [], []
    with resolve_mesh(path).open(encoding='utf-8-sig', newline='') as stream:
        reader = csv.DictReader(stream)
        if not {'element_id', 'node_id'}.intersection(reader.fieldnames or []):
            raise ValueError('CSV needs element_id and/or node_id headers.')
        for row in reader:
            if None in row:
                raise ValueError(f'Extra CSV values at line {reader.line_num}.')
            for key, dest in [('element_id', elements), ('node_id', nodes)]:
                value = (row.get(key) or '').strip()
                if value:
                    dest.append(int(value))
    return elements, nodes


def select_cells(grid, ids, nodes, rings, node_rings):
    """Grow the two seed sets separately, then take their union."""
    conn = grid.cell_connectivity.reshape(-1, 8)
    def checked(values, size):
        a = np.asarray(values)
        if a.size and (a.dtype.kind not in 'iu' or a.min()<0 or a.max()>=size):
            raise ValueError(f'Expected integer IDs between 0 and {size-1}.')
        return np.unique(a.astype(int))
    selected = checked(ids, grid.n_cells)
    vertices = checked(nodes, grid.n_points)
    if not (selected.size or vertices.size):
        raise ValueError('Supply element IDs, node IDs or a nonempty CSV.')
    def incident(points):
        mask = np.zeros(grid.n_points, dtype=bool)
        mask[points] = True
        return np.flatnonzero(mask[conn].any(axis=1))
    if selected.size:
        for _ in range(rings):
            selected = incident(conn[selected])
    if vertices.size:
        for _ in range(node_rings):
            vertices = np.unique(conn[incident(vertices)])
        selected = np.union1d(selected, incident(vertices))
    return selected


def subdivide(grid, ids, divisions, rings=0, max_cells=1000000, *,
              nodes=(), node_rings=0, local=False):
    if 'is_hanging' in grid.point_data:
        raise ValueError('Restart from the conforming BC mesh and combine local selections.')
    if len(divisions)!=3 or any(n<1 for n in divisions) or min(rings,node_rings)<0:
        raise ValueError('Positive divisions and nonnegative rings required.')
    selected = select_cells(grid, ids, nodes, rings, node_rings)
    minimum = grid.n_cells + len(selected)*(math.prod(map(int, divisions))-1)
    if minimum > max_cells:
        raise ValueError(f'At least {minimum} cells required; limit {max_cells}.')
    validate_mesh(grid)
    conn=grid.cell_connectivity.reshape(-1,8)
    allowed_point={'fixed_dofs','dirichlet_values'}
    allowed_cell={'region','detJ','min_detJ','max_detJ','parent_element_id'}
    allowed_field={'length_units','release_depth'}
    if set(grid.point_data.keys())-allowed_point or set(grid.cell_data.keys())-allowed_cell or set(grid.field_data.keys())-allowed_field:
        raise ValueError('Unsupported extra mesh data; refusing to discard it.')
    if 'release_depth' not in grid.field_data or 'fixed_dofs' not in grid.point_data or 'dirichlet_values' not in grid.point_data:
        raise ValueError('Apply Dirichlet conditions before refinement.')
    expected=grid.copy(deep=True)
    apply_dirichlet(expected,float(grid.field_data['release_depth'][0]))
    for key in allowed_point:
        if not np.array_equal(expected.point_data[key],grid.point_data[key]):
            raise ValueError('Custom boundary conditions are not supported by this refinement tool.')
    if local:
        new = local_split(grid, selected, divisions)
        return apply_dirichlet(new, float(grid.field_data['release_depth'][0]))
    axes=[np.unique(grid.points[:,i]) for i in range(3)]
    for i,n in enumerate(divisions):
        if n==1: continue
        xyz=grid.points[conn[selected],i]
        intervals=np.unique(np.column_stack((xyz.min(axis=1),xyz.max(axis=1))),axis=0)
        cuts=[np.linspace(lo,hi,n+1)[1:-1] for lo,hi in intervals]
        axes[i]=np.unique(np.concatenate([axes[i],*cuts]))
    count=int(np.prod([len(a)-1 for a in axes],dtype=object))
    if count>max_cells:
        raise ValueError(f'Refinement would create {count} cells; limit {max_cells}.')
    print(f'Selected including rings: {len(selected)}; conforming result: {count} cells')
    xyz=np.meshgrid(*axes,indexing='ij')
    new=pv.StructuredGrid(*xyz).cast_to_unstructured_grid()
    # Map each child to the original tensor-product cell using its lower corner.
    old_axes=[np.unique(grid.points[:,i]) for i in range(3)]
    shape=tuple(len(a)-1 for a in old_axes)
    old_lo=grid.points[conn].min(axis=1)
    old_idx=tuple(np.searchsorted(a,old_lo[:,i]) for i,a in enumerate(old_axes))
    lookup=np.full(shape,-1,dtype=np.int64)
    lookup[old_idx]=np.arange(grid.n_cells)
    if np.any(lookup<0): raise ValueError('Input is not a complete tensor grid.')
    child_lo=new.points[new.cell_connectivity.reshape(-1,8)].min(axis=1)
    idx=tuple(np.searchsorted(a,child_lo[:,i],side='right')-1 for i,a in enumerate(old_axes))
    parents=lookup[idx]
    new.cell_data['region']=grid.cell_data['region'][parents]
    new.cell_data['parent_element_id']=parents
    new.field_data['length_units']=['inches']
    new=reorder_grid_hex8_fem(new)
    validate_mesh(new)
    if 'release_depth' not in grid.field_data or 'fixed_dofs' not in grid.point_data:
        raise ValueError('Apply Dirichlet conditions before refinement.')
    depth=float(grid.field_data['release_depth'][0])
    apply_dirichlet(new,depth)
    return new


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('mesh',type=Path)
    p.add_argument('--elements',nargs='+',type=int,default=[])
    p.add_argument('--nodes',nargs='+',type=int,default=[])
    p.add_argument('--csv',type=Path)
    p.add_argument('--node-rings',type=int,default=0)
    p.add_argument('--local',action='store_true',help='Only split selected parents; requires hanging-node support.')
    g=p.add_mutually_exclusive_group(required=True)
    g.add_argument('--divisions',nargs=3,type=int)
    g.add_argument('--axis',nargs=2,metavar=('AXIS','SEGMENTS'))
    g.add_argument('--four',choices=['xy','xz','yz'])
    p.add_argument('--rings',type=int,default=0)
    p.add_argument('--max-cells',type=int,default=1000000)
    p.add_argument('--output',type=Path)
    a=p.parse_args()
    try:
        source=resolve_mesh(a.mesh)
        grid=pv.read(source)
        if a.csv:
            elements, nodes = read_selection(a.csv)
            a.elements.extend(elements)
            a.nodes.extend(nodes)
        if a.axis:
            axis, count = a.axis
            a.divisions = [1, 1, 1]
            a.divisions[('x','y','z').index(axis.lower())] = int(count)
        div=a.divisions or {'xy':(2,2,1),'xz':(2,1,2),'yz':(1,2,2)}[a.four]
        new=subdivide(grid,a.elements,div,a.rings,a.max_cells,nodes=a.nodes,node_rings=a.node_rings,local=a.local)
        export(new,source,export_path(a.output or Path(source.stem + ('_local' if a.local else '_refined') + source.suffix)))
    except (ValueError,OSError,KeyError) as e:
        p.exit(1,f'ERROR: {e}\n')

if __name__=='__main__':
    main()
