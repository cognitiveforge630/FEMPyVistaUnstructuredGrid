"""Read-only inspection of original Hex8 connectivity in a VTK/VTU mesh."""
import argparse
from itertools import product
from pathlib import Path
from tools.mesh_paths import resolve_mesh
import numpy as np

NATURAL = np.array([[-1,-1,-1],[1,-1,-1],[1,1,-1],[-1,1,-1],
                    [-1,-1,1],[1,-1,1],[1,1,1],[-1,1,1]], dtype=float)
SAMPLES = np.vstack((NATURAL, [[0,0,0]], list(product([-1/np.sqrt(3),1/np.sqrt(3)], repeat=3))))
EDGES = [(0,1),(1,2),(2,3),(3,0),(4,5),(5,6),(6,7),(7,4),(0,4),(1,5),(2,6),(3,7)]


def shape_gradients(natural):
    a,b,c = NATURAL.T
    r,s,t = natural
    d = np.column_stack((a*(1+b*s)*(1+c*t), b*(1+a*r)*(1+c*t), c*(1+a*r)*(1+b*s)))/8
    return d


def jacobian(xyz, natural):
    """Columns are physical tangents to xi, eta and zeta."""
    return (xyz-xyz.mean(axis=0)).T @ shape_gradients(natural)


def inspect_hex8(xyz):
    """Check strict axis-aligned FEM convention and sampled Jacobians separately."""
    xyz = np.asarray(xyz, dtype=float)
    if xyz.shape != (8,3) or not np.isfinite(xyz).all():
        return 'INVALID COORDINATES', np.full(len(SAMPLES), np.nan), np.zeros((3,3))
    lo, hi = xyz.min(axis=0), xyz.max(axis=0)
    expected = np.where(NATURAL > 0, hi, lo)
    js = np.array([jacobian(xyz, p) for p in SAMPLES])
    det = np.linalg.det(js)
    scale = np.max(hi-lo)
    if not np.isfinite(det).all() or np.any(det <= 1e-12*scale**3):
        status = 'INVALID JACOBIAN'
    elif np.array_equal(xyz, expected):
        status = 'PASS'
    elif len(np.unique(xyz, axis=0)) == 8 and np.array_equal(np.unique(xyz, axis=0), np.unique(expected, axis=0)):
        status = 'NONSTANDARD XYZ ORDER'
    else:
        status = 'NON-AXIS-ALIGNED / UNVERIFIED'
    return status, det, js[8]


def audit(grid):
    """Inspect all original cells, never reorder or merge them."""
    results = []
    # Batch the common uniform Hex8 layout, keeping original connectivity.
    if np.all(grid.celltypes == 12) and np.all(np.diff(grid.offset) == 8):
        conn = grid.cell_connectivity.reshape(-1, 8)
        points = np.asarray(grid.points)
        gradients = np.array([shape_gradients(p) for p in SAMPLES])
        for start in range(0, len(conn), 4096):
            xyz = points[conn[start:start+4096]].astype(float)
            lo, hi = xyz.min(axis=1), xyz.max(axis=1)
            expected = np.where(NATURAL > 0, hi[:, None], lo[:, None])
            standard = (xyz == expected).all(axis=(1, 2))
            centered = xyz - xyz.mean(axis=1, keepdims=True)
            js = centered.transpose(0, 2, 1)[:, None] @ gradients
            det = np.linalg.det(js)
            threshold = 1e-12 * (hi-lo).max(axis=1)**3
            passed = standard & np.isfinite(det).all(axis=1) & (det > threshold[:, None]).all(axis=1)
            centers = js[:, 8].copy()
            for i, ok in enumerate(passed):
                results.append(('PASS', det[i], centers[i]) if ok else inspect_hex8(xyz[i]))
        return results
    for i in range(grid.n_cells):
        cell = grid.get_cell(i)
        if int(cell.type) != 12 or len(cell.point_ids) != 8:
            results.append(('UNSUPPORTED CELL TYPE', np.full(len(SAMPLES), np.nan), np.zeros((3,3))))
        else:
            results.append(inspect_hex8(grid.points[cell.point_ids]))
    return results


def main():
    import pyvista as pv
    from collections import Counter
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('mesh', type=Path)
    parser.add_argument('--cell', type=int)
    parser.add_argument('--seed', type=int)
    parser.add_argument('--audit-only', action='store_true')
    args = parser.parse_args()
    try:
        path = resolve_mesh(args.mesh)
    except ValueError as exc:
        parser.error(str(exc))
    if path.suffix.lower() not in ('.vtk','.vtu') or not path.is_file():
        parser.error('Specify an existing .vtk or .vtu mesh.')
    grid = pv.read(path)
    if not isinstance(grid, pv.UnstructuredGrid) or not grid.n_cells:
        parser.error('Expected a nonempty unstructured grid.')
    if args.cell is not None and not 0 <= args.cell < grid.n_cells:
        parser.error('Cell index out of range.')
    results = audit(grid)
    counts = Counter(r[0] for r in results)
    print(f'{path}: {grid.n_cells} cells, {grid.n_points} points')
    for status, count in counts.items(): print(f'{status}: {count}')
    failed = [i for i,r in enumerate(results) if r[0] != 'PASS']
    if failed: print('Nonpassing cell indices:', failed)
    if args.audit_only: return int(bool(failed))
    rng = np.random.default_rng(args.seed)
    plot = pv.Plotter()
    plot.set_background('#20242b')
    context = plot.add_mesh(grid, style='wireframe', color='lightgray', opacity=.25, name='context', pickable=True)
    plot.add_axes()
    state = {'id': 0, 'global': False, 'actors': []}
    def show(i):
        state['id'] = int(i)
        for name in state['actors']: plot.remove_actor(name, render=False)
        state['actors'].clear()
        def mesh(obj, name, **kwargs):
            plot.add_mesh(obj, name=name, pickable=False, reset_camera=False, **kwargs)
            state['actors'].append(name)
        cell = grid.get_cell(i)
        ids = np.asarray(cell.point_ids)
        xyz = np.asarray(grid.points[ids], dtype=float)
        status, det, J = results[i]
        color = 'gold' if status == 'PASS' else 'tomato'
        mesh(grid.extract_cells([i]), 'selected', color=color, opacity=.20, show_edges=True, line_width=3)
        if len(ids)==8 and int(cell.type)==12 and np.isfinite(xyz).all():
            center = xyz.mean(axis=0)
            for k,(a,b) in enumerate(EDGES):
                mesh(pv.Line(xyz[a],xyz[b]), f'edge{k}', color=color, line_width=4)
            labels = [f'{k} (G{g})' if state['global'] else str(k) for k,g in enumerate(ids)]
            plot.add_point_labels(xyz, labels, name='nodes', font_size=16, point_size=12, text_color='white', shape_color='#333333', always_visible=True, pickable=False)
            state['actors'].append('nodes')
            length = .38 * np.min(np.linalg.norm(xyz[[1,3,4]]-xyz[0],axis=1))
            for k,(axis,c) in enumerate(zip(('xi', 'eta', 'zeta'),['red','limegreen','deepskyblue'])):
                v=J[:,k]; norm=np.linalg.norm(v)
                if norm>0 and length>0:
                    mesh(pv.Arrow(start=center, direction=v/norm, scale=length), f'axis{k}', color=c)
                    name=f'axislabel{k}'
                    plot.add_point_labels([center+v/norm*length*1.2], ['ξηζ'[k]], name=name, font_size=14, text_color=c, show_points=False, shape=None, always_visible=True, pickable=False)
                    state['actors'].append(name)
        plot.add_text(f'Cell index: {i} / {grid.n_cells-1}\n{status}\nMin sampled detJ: {np.min(det):.6g}\nR random | N/P next/prev | G global IDs | F next failure\nZ zoom selected | A whole mesh | click to select', position='upper_left', name='info', font_size=11, color='white')
        print(f'Cell {i}: {status}; connectivity {ids.tolist()}; detJ {det.tolist()}')
        if not context.GetVisibility():
            focus(True)
        plot.render()
    def focus(selected):
        context.SetVisibility(not selected)
        plot.reset_camera(bounds=grid.get_cell(state['id']).bounds if selected else grid.bounds)

    def toggle():
        state['global']=not state['global']; show(state['id'])
    def next_failure():
        if failed: show(next((i for i in failed if i>state['id']), failed[0]))
    plot.add_key_event('r', lambda: show(int(rng.integers(grid.n_cells))))
    plot.add_key_event('n', lambda: show((state['id']+1)%grid.n_cells))
    plot.add_key_event('p', lambda: show((state['id']-1)%grid.n_cells))
    plot.add_key_event('g', toggle)
    plot.add_key_event('f', next_failure)
    plot.add_key_event('z', lambda: focus(True))
    plot.add_key_event('a', lambda: focus(False))
    # Hardware cell picker preserves the original dataset cell index.
    def picked(_point, picker):
        i=picker.GetCellId()
        if 0<=i<grid.n_cells: show(i)
    plot.enable_surface_point_picking(callback=picked, picker='cell', use_picker=True, left_clicking=True, show_point=False, show_message=False)
    show(args.cell if args.cell is not None else int(rng.integers(grid.n_cells)))
    focus(args.cell is not None or args.seed is not None)
    plot.show()
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
