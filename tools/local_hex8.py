"""Local subdivision of axis-aligned Hex8 cells in a conforming tensor mesh."""
from itertools import product
import numpy as np
import pyvista as pv

CORNERS = np.array([[0,0,0],[1,0,0],[1,1,0],[0,1,0],
                    [0,0,1],[1,0,1],[1,1,1],[0,1,1]])


def local_split(grid, selected, divisions):
    """Use integer lattice keys so adjacent children share exact node IDs."""
    div = np.asarray(divisions, dtype=np.int64)
    conn = grid.cell_connectivity.reshape(-1, 8)
    axes = [np.unique(grid.points[:, k]) for k in range(3)]
    shape = np.array([len(a)-1 for a in axes])
    indices = np.column_stack([np.searchsorted(a, grid.points[:, k])
                               for k, a in enumerate(axes)])
    base = indices[conn[:, 0]]
    if (np.prod(shape) != grid.n_cells or np.any(base >= shape)
            or not np.array_equal(indices[conn], base[:, None] + CORNERS)):
        raise ValueError('Local splits require standard XYZ Hex8 tensor cells.')
    lookup = np.full(shape, -1, dtype=int)
    lookup[tuple(base.T)] = np.arange(grid.n_cells)
    if np.any(lookup < 0):
        raise ValueError('Missing tensor cells.')
    split = np.zeros(grid.n_cells, dtype=bool)
    split[selected] = True

    # Enumerate each parent's local nodes once, then merge across parents.
    offsets = np.indices(div + 1).reshape(3, -1).T
    keys = base[selected, None] * div + offsets
    lattice, inverse = np.unique(keys.reshape(-1, 3), axis=0, return_inverse=True)
    original = (lattice % div == 0).all(axis=1)
    node_map = np.empty(shape + 1, dtype=int)
    node_map[tuple(indices.T)] = np.arange(grid.n_points)
    ids = np.empty(len(lattice), dtype=int)
    ids[original] = node_map[tuple((lattice[original] // div).T)]
    fresh = lattice[~original]
    ids[~original] = np.arange(len(fresh)) + grid.n_points
    child_base = np.indices(div).reshape(3, -1).T
    local_ids = np.ravel_multi_index(tuple(np.moveaxis(child_base[:, None] + CORNERS, 2, 0)), div+1)
    children = ids[inverse.reshape(len(selected), -1)[:, local_ids]].reshape(-1, 8)
    cells = np.vstack((conn[~split], children))
    parents = np.r_[np.flatnonzero(~split), np.repeat(selected, len(child_base))]
    coords = np.column_stack([np.interp(fresh[:, k], np.arange(len(a))*div[k], a)
                              for k, a in enumerate(axes)])
    points = np.vstack((grid.points, coords))
    spans = points[cells[:, 6]] - points[cells[:, 0]]
    det = spans.prod(axis=1) / 8
    if not np.all(np.isfinite(det) & (det > 1e-12 * spans.max(axis=1)**3)):
        raise ValueError('Invalid local child Jacobian.')
    new = pv.UnstructuredGrid(np.column_stack((np.full(len(cells), 8), cells)).ravel(),
                              np.full(len(cells), 12, dtype=np.uint8), points)
    new.cell_data['parent_element_id'] = parents
    new.cell_data['region'] = grid.cell_data['region'][parents]
    # Axis-aligned bricks have a constant determinant at all eight Gauss points.
    new.cell_data['detJ'] = np.repeat(det[:, None], 8, axis=1)
    new.cell_data['min_detJ'] = det
    new.cell_data['max_detJ'] = det
    new.field_data['length_units'] = ['inches']

    # Check every incident parent, including diagonally adjacent coarse edges.
    coarse = np.full(len(fresh), -1, dtype=int)
    for side in product((0, 1), repeat=3):
        idx = (fresh - side) // div
        valid = ((idx >= 0) & (idx < shape)).all(axis=1)
        rows = np.flatnonzero(valid)
        neighbors = lookup[tuple(idx[rows].T)]
        keep = ~split[neighbors]
        coarse[rows[keep]] = neighbors[keep]
    hanging = np.flatnonzero(coarse >= 0)
    masters = np.full((len(points), 4), -1, dtype=np.int64)
    weights = np.zeros((len(points), 4))
    if len(hanging):
        owner = coarse[hanging]
        t = (fresh[hanging] - base[owner]*div) / div
        w = np.where(CORNERS, t[:, None], 1-t[:, None]).prod(axis=2)
        row, col = np.nonzero(w)
        slot = (w > 0).cumsum(axis=1)[row, col] - 1
        target = hanging[row] + grid.n_points
        masters[target, slot] = conn[owner[row], col]
        weights[target, slot] = w[row, col]
        if not np.allclose((points[conn[owner]] * w[:, :, None]).sum(axis=1), coords[hanging]):
            raise ValueError('Hanging node interpolation mismatch.')
    new.point_data['hanging_master_ids'] = masters
    new.point_data['hanging_weights'] = weights
    new.point_data['is_hanging'] = (masters[:, 0] >= 0).astype(np.uint8)
    print(f'Local result: {new.n_cells} cells, {len(hanging)} hanging nodes.')
    if len(hanging):
        print('Solver must enforce hanging-node interpolation before solving.')
    return new

