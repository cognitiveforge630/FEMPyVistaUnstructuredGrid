"""Conforming directional refinement of the three tagged Glenn study meshes."""

import csv
import json
from hashlib import sha256
from pathlib import Path
import os
import numpy as np
import pyvista as pv
from tools.micromesh_subdivide import read_selection, select_cells
from tools.micromesh_dirichlet import apply_dirichlet, export

ROOT = Path(
    os.environ.get(
        "FEM_MICROMESH_ROOT",
        Path(__file__).resolve().parents[2] / "FEMPyVistaUnstructuredGrid_Outputs",
    )
)
CORNERS = np.array(
    [
        [0, 0, 0],
        [1, 0, 0],
        [1, 1, 0],
        [0, 1, 0],
        [0, 0, 1],
        [1, 0, 1],
        [1, 1, 1],
        [0, 1, 1],
    ]
)


def check(ok):
    if not ok:
        raise ValueError("Invalid study mesh, selection or child mapping")


def refine(level):
    source = ROOT / f"micromesh_density{level}_bc.vtk"
    csvpath = ROOT / f"D{level}_refine.csv"
    check(
        csvpath.with_suffix(".sha256").read_text().split()
        == [sha256(p.read_bytes()).hexdigest() for p in (source, csvpath)]
    )
    g = pv.read(source)
    cells, nodes = read_selection(csvpath)
    seeds = select_cells(g, cells, nodes, 0, 0)
    selected = select_cells(g, seeds, [], 1, 0)
    conn = g.cell_connectivity.reshape(-1, 8)
    axes = [np.unique(x) for x in g.points.T]
    lo = g.points[conn[:, 0]]
    ijk = np.stack([np.searchsorted(a, v) for a, v in zip(axes, lo.T)], axis=1)
    lookup = np.full(tuple(len(a) - 1 for a in axes), -1, int)
    lookup[tuple(ijk.T)] = np.arange(g.n_cells)
    check(lookup.min() >= 0 and lookup.size == g.n_cells and np.all(g.celltypes == 12))
    for j, c in enumerate(CORNERS):
        check(
            all(
                np.array_equal(g.points[conn[:, j], k], a[ijk[:, k] + c[k]])
                for k, a in enumerate(axes)
            )
        )
    beam = g["region"] == 0
    check(np.array_equal(beam, lo[:, 2] >= 0))
    # Measure each slab before cutting. Save widths, adjacent ratios and failure incidence.
    new_axes = []
    with (ROOT / f"D{level}_axes.csv").open("w", newline="") as f:
        w = csv.writer(f)
        w.writerow(
            [
                "axis",
                "start",
                "end",
                "previous_width_ratio",
                "beam_cells",
                "failed_or_projected",
                "selected_with_ring",
                "bisect",
            ]
        )
        for k, a in enumerate(axes):
            widths = np.diff(a)
            chosen = selected[beam[selected]] if k == 2 else selected
            cut = np.isin(np.arange(len(widths)), ijk[chosen, k]) & (k != 0)
            for j, h in enumerate(widths):
                ratio = max(h / widths[j - 1], widths[j - 1] / h) if j else 1
                w.writerow(
                    [
                        "XYZ"[k],
                        a[j],
                        a[j + 1],
                        ratio,
                        (ijk[beam, k] == j).sum(),
                        (ijk[cells, k] == j).sum(),
                        (ijk[selected, k] == j).sum(),
                        int(cut[j]),
                    ]
                )
            new_axes.append(np.sort(np.r_[a, (a[:-1] + widths / 2)[cut]]))
    # Cartesian closure extends each selected plane. Validate all brick corners in bulk.
    check(all(len(np.unique(np.diff(a))) == 1 for a in new_axes))
    shape = tuple(map(len, new_axes))
    xyz = np.stack(np.meshgrid(*new_axes, indexing="ij"), axis=-1).reshape(-1, 3)
    nodes3d = np.arange(len(xyz)).reshape(shape)
    first = nodes3d[:-1, :-1, :-1].ravel()
    new_conn = first[:, None] + nodes3d[tuple(CORNERS.T)]
    parent = lookup[
        tuple(
            np.searchsorted(a, v, side="right") - 1 for a, v in zip(axes, xyz[first].T)
        )
    ]
    check(np.all(np.bincount(parent, minlength=g.n_cells) == np.where(beam, 4, 2)))
    h = np.array([a[1] - a[0] for a in new_axes])
    for j, c in enumerate(CORNERS):
        check(np.array_equal(xyz[new_conn[:, j]], xyz[first] + h * c))
    grid = pv.UnstructuredGrid(
        np.column_stack([np.full(len(first), 8), new_conn]),
        np.full(len(first), 12, np.uint8),
        xyz,
    )
    grid.cell_data["parent_element_id"] = parent
    grid.cell_data["region"] = g["region"][parent]
    det = h.prod() / 8
    check(det > 0)
    grid.cell_data["detJ"] = np.full((len(first), 8), det)
    for key in ("min_detJ", "max_detJ"):
        grid.cell_data[key] = np.full(len(first), det)
    grid.field_data["length_units"] = ["inches"]
    apply_dirichlet(grid, float(g.field_data["release_depth"][0]))
    old = nodes3d[tuple(np.searchsorted(a, v) for a, v in zip(new_axes, g.points.T))]
    for key in ("fixed_dofs", "dirichlet_values"):
        check(np.array_equal(grid[key][old], g[key]))
    path = ROOT / f"micromesh_density{level}_yz_refined_bc.vtk"
    export(grid, source, path)
    report = dict(
        level=level,
        source_cells=g.n_cells,
        failed_or_projected=len(cells),
        node_ids=len(nodes),
        seeds=len(seeds),
        with_ring=len(selected),
        beam_with_ring=int(beam[selected].sum()),
        total=len(first),
        beam=int(beam[parent].sum()),
        spacing=h.tolist(),
    )
    print(report)
    return report


if __name__ == "__main__":
    reports = [refine(i) for i in (1, 2, 3)]
    (ROOT / "yz_refinement.json").write_text(json.dumps(reports, indent=2))
