
import numpy as np
import pyvista as pv
from itertools import product


# =========================================
# STANDARD FEM HEX8 WINDING ORDER
# =========================================

def order_hex8_fem(nodes, tol=1e-12):

    nodes = np.asarray(nodes, dtype=float)

    if nodes.shape != (8, 3):
        raise ValueError("Expected an (8, 3) node array.")

    if not np.all(np.isfinite(nodes)):
        raise ValueError("Nonfinite node coordinates.")

    if not np.isfinite(tol) or tol < 0:
        raise ValueError("Invalid tolerance.")

    natural = np.array([
        [-1, -1, -1],
        [ 1, -1, -1],
        [ 1,  1, -1],
        [-1,  1, -1],
        [-1, -1,  1],
        [ 1, -1,  1],
        [ 1,  1,  1],
        [-1,  1,  1],
    ], dtype=float)

    # Identify corners relative to centroid.

    center = nodes.mean(axis=0)
    relative = nodes - center

    if np.any(relative == 0):
        raise ValueError("Ambiguous corner identification.")

    signs = np.where(relative > 0, 1, -1)

    indices = []

    for corner in natural:

        matches = np.where(
            np.all(signs == corner, axis=1)
        )[0]

        if len(matches) != 1:
            raise ValueError(
                "Could not uniquely identify HEX8 corners."
            )

        indices.append(matches[0])

    indices = np.asarray(indices, dtype=int)

    ordered_xyz = nodes[indices].copy()

    # Verify that the element is an axis-aligned brick.

    lower = nodes.min(axis=0)
    upper = nodes.max(axis=0)

    expected_xyz = np.where(
        natural > 0, upper, lower
    )

    if not np.array_equal(ordered_xyz, expected_xyz):
        raise ValueError(
            "Element is not an axis-aligned rectangular brick."
        )

    # Generate eight Gauss integration points.

    g = 1.0 / np.sqrt(3.0)

    gauss_points = np.array(
        list(product([-g, g], repeat=3))
    )

    detJ = np.empty(8, dtype=float)

    sx = natural[:, 0]
    sy = natural[:, 1]
    sz = natural[:, 2]

    # Calculate Jacobian determinants.

    for k, (xi, eta, zeta) in enumerate(gauss_points):

        dN_dxi = (
            sx * (1 + eta * sy) * (1 + zeta * sz)
        ) / 8.0

        dN_deta = (
            sy * (1 + xi * sx) * (1 + zeta * sz)
        ) / 8.0

        dN_dzeta = (
            sz * (1 + xi * sx) * (1 + eta * sy)
        ) / 8.0

        dN = np.column_stack([
            dN_dxi,
            dN_deta,
            dN_dzeta
        ])

        J = (ordered_xyz - center).T @ dN

        detJ[k] = np.linalg.det(J)

    # Validate Jacobian determinants.

    if not np.all(np.isfinite(detJ)):
        raise ValueError("Nonfinite Jacobian determinant.")

    length_scale = np.max(
        np.ptp(ordered_xyz, axis=0)
    )

    threshold = tol * length_scale**3

    if np.any(detJ <= threshold):
        raise ValueError(
            "Invalid HEX8 Jacobian: "
            f"minimum detJ = {detJ.min():.6e}"
        )

    return ordered_xyz, indices, detJ


# =========================================
# REORDER THE ENTIRE UNSTRUCTURED GRID
# =========================================

def reorder_grid_hex8_fem(grid):

    if grid.n_cells == 0:
        raise ValueError("Grid contains no elements.")

    valid_types = [
        pv.CellType.VOXEL,
        pv.CellType.HEXAHEDRON
    ]

    if not np.all(np.isin(grid.celltypes, valid_types)):
        raise ValueError("Unsupported element types.")

    # Preserve global nodal coordinates and IDs.

    points = grid.points.copy()

    # Allocate new connectivity.

    cells = np.empty(
        (grid.n_cells, 9),
        dtype=np.int64
    )

    cells[:, 0] = 8

    jacobians = np.empty(
        (grid.n_cells, 8),
        dtype=float
    )

    reordered_count = 0

    # Reorder every element in the mesh.

    for cell_id in range(grid.n_cells):

        cell = grid.get_cell(cell_id)

        global_ids = np.asarray(
            cell.point_ids,
            dtype=np.int64
        )

        xyz = points[global_ids]

        try:

            ordered_xyz, indices, detJ = (
                order_hex8_fem(xyz)
            )

        except ValueError as exc:

            raise ValueError(
                f"Element {cell_id}: {exc}"
            ) from exc

        # Reorder global node references.

        cells[cell_id, 1:] = global_ids[indices]

        jacobians[cell_id] = detJ

        if not np.array_equal(indices, np.arange(8)):
            reordered_count += 1

    # All elements are now VTK_HEXAHEDRON.

    celltypes = np.full(
        grid.n_cells,
        pv.CellType.HEXAHEDRON,
        dtype=np.uint8
    )

    # Reconstruct the unstructured grid.

    fem_grid = pv.UnstructuredGrid(
        cells.ravel(),
        celltypes,
        points
    )

    # Preserve existing mesh data.

    for name in grid.point_data:
        fem_grid.point_data[name] = (
            grid.point_data[name].copy()
        )

    for name in grid.cell_data:
        fem_grid.cell_data[name] = (
            grid.cell_data[name].copy()
        )

    for name in grid.field_data:
        fem_grid.field_data[name] = (
            grid.field_data[name].copy()
        )

    # Store Jacobian information.

    fem_grid.cell_data["detJ"] = jacobians

    fem_grid.cell_data["min_detJ"] = (
        jacobians.min(axis=1)
    )

    fem_grid.cell_data["max_detJ"] = (
        jacobians.max(axis=1)
    )

    print(f"Elements reordered: {reordered_count}")

    return fem_grid


# =========================================
# VERIFY FEM WINDING ORDER
# =========================================

def verify_grid_hex8_fem(grid):

    if grid.n_cells == 0:
        raise ValueError("Grid contains no elements.")

    expected_order = np.arange(8)

    minimum_detJ = np.inf
    maximum_detJ = -np.inf

    for cell_id in range(grid.n_cells):

        cell = grid.get_cell(cell_id)

        if cell.type != pv.CellType.HEXAHEDRON:
            raise ValueError(
                f"Element {cell_id}: Incorrect cell type."
            )

        xyz = grid.points[cell.point_ids]

        _, indices, detJ = order_hex8_fem(xyz)

        if not np.array_equal(indices, expected_order):
            raise ValueError(
                f"Element {cell_id}: Incorrect FEM winding."
            )

        minimum_detJ = min(minimum_detJ, detJ.min())
        maximum_detJ = max(maximum_detJ, detJ.max())

    print("\nFEM WINDING VERIFICATION: PASS")
    print(f"Elements verified: {grid.n_cells}")
    print(f"Gauss points verified: {grid.n_cells * 8}")
    print(f"Minimum detJ: {minimum_detJ:.8f}")
    print(f"Maximum detJ: {maximum_detJ:.8f}")

    return True
