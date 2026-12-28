"""Nested Z-only diagnostic. Preserve the current stub and outer Y restraints."""

import numpy as np
import pyvista as pv
from tools.qoi_refine import ROOT, CORNERS
from tools.micromesh_dirichlet import apply_dirichlet, export


def generate():
    source = ROOT / "micromesh_density1_bc.vtk"
    g = pv.read(source)
    x, y, z0 = map(np.unique, g.points.T)
    if tuple(g.bounds) != (0, 4, 0, 8, -3, 12) or len(x) != 9 or len(y) != 17:
        raise ValueError("Expected original D1")
    # Match the fine end spacing through the released stub.
    z = np.r_[-3:2:0.0625, 2:3:0.125, 3:9:0.25, 9:10:0.125, 10:12:0.0625, 12.0]
    for level, target in enumerate((0.25, 0.125, 0.0625), 1):
        z = np.sort(np.r_[z, ((z[1:] + z[:-1]) / 2)[np.diff(z) > target]])
        xyz = np.stack(np.meshgrid(x, y, z, indexing="ij"), axis=-1).reshape(-1, 3)
        ids = np.arange(len(xyz)).reshape(len(x), len(y), len(z))
        c = ids[:-1, :-1, :-1].ravel()[:, None] + ids[tuple(CORNERS.T)]
        grid = pv.UnstructuredGrid(
            np.c_[np.full(len(c), 8), c], np.full(len(c), 12, np.uint8), xyz
        )
        grid.cell_data["region"] = (xyz[c[:, 0], 2] < 0).astype(np.int32)
        grid.field_data["length_units"] = ["inches"]
        det = np.prod(xyz[c[:, 6]] - xyz[c[:, 0]], axis=1) / 8
        grid.cell_data["detJ"] = np.repeat(det[:, None], 8, axis=1)
        for key in ("min_detJ", "max_detJ"):
            grid.cell_data[key] = det
        apply_dirichlet(grid, 1.0)
        old = ids[tuple(np.searchsorted(a, v) for a, v in zip((x, y, z), g.points.T))]
        if not np.array_equal(xyz[old], g.points) or not np.array_equal(
            grid["fixed_dofs"][old], g["fixed_dofs"]
        ):
            raise ValueError("D1 boundary mismatch")
        export(grid, source, ROOT / f"axial_trial_{level}_bc.vtk")


if __name__ == "__main__":
    generate()
