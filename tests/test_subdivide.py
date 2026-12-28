import numpy as np
import pytest
from tools.micromesh_gen import generate_mesh
from tools.micromesh_dirichlet import apply_dirichlet
from tools.micromesh_subdivide import subdivide, select_cells, read_selection
from tools.view_fem_winding import audit


@pytest.fixture(scope="module")
def grid():
    return apply_dirichlet(generate_mesh((4,8,12),(4,8,12),3,(4,8,6)))


@pytest.mark.parametrize("div", [(2,2,1),(2,1,2),(1,2,2),(3,1,1),(1,3,1),(1,1,3)])
def test_split(grid, div):
    mesh = subdivide(grid,[42],div,local=True)
    count = np.prod(div)
    assert mesh.n_cells == grid.n_cells + count - 1
    parents = mesh.cell_data['parent_element_id']
    assert (parents == 42).sum() == count
    np.testing.assert_allclose(mesh.cell_data['min_detJ'][parents==42],
                               grid.cell_data['min_detJ'][42]/count)
    assert all(status=='PASS' for status,_,_ in audit(mesh))
    h = mesh.point_data['is_hanging'].astype(bool)
    assert h.any()
    w = mesh.point_data['hanging_weights'][h]
    ids = mesh.point_data['hanging_master_ids'][h]
    assert np.all((ids[w>0]>=0) & (ids[w>0]<grid.n_points))
    np.testing.assert_allclose(w.sum(axis=1),1)
    np.testing.assert_allclose((mesh.points[ids]*w[:,:,None]).sum(axis=1),mesh.points[h])
    assert np.unique(mesh.points,axis=0).shape == mesh.points.shape
    np.testing.assert_array_equal(mesh.point_data['fixed_dofs'][:grid.n_points],grid.point_data['fixed_dofs'])


def test_csv_neighbors(grid,tmp_path):
    path = tmp_path/'failed.csv'
    path.write_text('element_id,node_id\n42,\n,0\n42,0\n')
    ids,nodes=read_selection(path)
    e=select_cells(grid,ids,[],1,0)
    n=select_cells(grid,[],nodes,0,1)
    assert len(e)==27
    assert len(n)>len(select_cells(grid,[],nodes,0,0))
    np.testing.assert_array_equal(select_cells(grid,ids,nodes,1,1),np.union1d(e,n))
    mesh=subdivide(grid,ids,(2,2,1),1,nodes=nodes,node_rings=1,local=True)
    assert np.unique(mesh.points,axis=0).shape==mesh.points.shape
    assert (mesh.point_data['is_hanging']==0).sum()>grid.n_points
    with pytest.raises(ValueError):
        subdivide(grid,[grid.n_cells],(2,1,1),local=True)
    with pytest.raises(ValueError):
        subdivide(grid,[42],(10000000,1,1),local=True)
