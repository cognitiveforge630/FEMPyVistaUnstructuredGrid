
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



# Bounded batches preserve original rows and use all eight Gauss points.
from tools.mesh_progress import Progress
from hashlib import sha256
from time import perf_counter
from dataclasses import dataclass
import os

NATURAL = np.array([[-1,-1,-1],[1,-1,-1],[1,1,-1],[-1,1,-1],
                    [-1,-1,1],[1,-1,1],[1,1,1],[-1,1,1]])
CODES = ((NATURAL > 0) * [1,2,4]).sum(axis=1)
G = 1 / np.sqrt(3.)
DN = np.array([np.column_stack((NATURAL[:,0]*(1+y*NATURAL[:,1])*(1+z*NATURAL[:,2]),
                                NATURAL[:,1]*(1+x*NATURAL[:,0])*(1+z*NATURAL[:,2]),
                                NATURAL[:,2]*(1+x*NATURAL[:,0])*(1+y*NATURAL[:,1])))/8
               for x,y,z in product([-G,G], repeat=3)])
BATCH = 16384

def _numpy_indices(relative):
    codes = ((relative > 0) * [1,2,4]).sum(axis=2)
    return np.argsort(codes, axis=1)[:, CODES]

# Opt-in parallel corner indexing; NumPy is the dependency-free default.
# No fastmath, no change to the determinant or acceptance calculation.
try:
    from numba import njit, prange
except ImportError:
    njit = None
if njit is not None:
    @njit(parallel=True, cache=False)
    def _parallel_indices(relative):
        out = np.empty((len(relative), 8), np.int64)
        for i in prange(len(relative)):
            lookup = np.full(8, -1, np.int64)
            for j in range(8):
                code = int(relative[i,j,0]>0) + 2*int(relative[i,j,1]>0) + 4*int(relative[i,j,2]>0)
                lookup[code] = j
            for k in range(8):
                out[i,k] = lookup[CODES[k]]
        return out

def checked_batch(xyz, tol=1e-12, parallel=False, profile=None):
    start = perf_counter()
    xyz = np.asarray(xyz, dtype=float)
    if xyz.ndim != 3 or xyz.shape[1:] != (8,3) or not np.isfinite(xyz).all():
        raise ValueError("Invalid or nonfinite Hex8 coordinates")
    center = xyz.mean(axis=1)
    relative = xyz - center[:,None,:]
    if np.any(relative == 0):
        raise ValueError("Ambiguous corner identification")
    if parallel:
        if njit is None:
            raise RuntimeError("FEM_MESH_NUMBA=1 requires numba")
        indices = _parallel_indices(relative)
        if np.any(indices < 0):
            raise ValueError("Missing or duplicate Hex8 corners")
    else:
        indices = _numpy_indices(relative)
    ordered = np.take_along_axis(xyz, indices[:,:,None], axis=1)
    lo, hi = xyz.min(axis=1), xyz.max(axis=1)
    expected = np.where(NATURAL[None,:,:]>0, hi[:,None,:], lo[:,None,:])
    if not np.array_equal(ordered, expected) or np.any(hi <= lo):
        raise ValueError("Element is not an axis-aligned rectangular brick")
    if profile is not None:
        profile[0] += perf_counter()-start
    start = perf_counter()
    rel = ordered - center[:,None,:]
    det = np.empty((len(xyz),8))
    for k, dn in enumerate(DN):
        det[:,k] = np.linalg.det(rel.transpose(0,2,1) @ dn)
    threshold = tol * (hi-lo).max(axis=1)**3
    if not np.isfinite(det).all():
        raise ValueError("Nonfinite Jacobian determinant")
    near = np.any(np.abs(det-threshold[:,None]) <= 1e-12*threshold[:,None], axis=1)
    for i in np.flatnonzero(near):
        _, indices[i], det[i] = order_hex8_fem(xyz[i], tol=tol)
    if np.any(det <= threshold[:,None]):
        raise ValueError("Invalid HEX8 Jacobian")
    if profile is not None:
        profile[1] += perf_counter()-start
    return indices, det

def connectivity(grid, allow_voxel=False):
    types = [pv.CellType.HEXAHEDRON, pv.CellType.VOXEL] if allow_voxel else [pv.CellType.HEXAHEDRON]
    n = grid.n_cells
    if not n or not np.all(np.isin(grid.celltypes, types)):
        raise ValueError("Empty grid or unsupported element types")
    c = np.asarray(grid.cell_connectivity)
    if (c.shape != (8*n,) or not np.array_equal(grid.offset, np.arange(n+1)*8)
            or c.dtype.kind not in "iu" or c.min()<0 or c.max()>=grid.n_points):
        raise ValueError("Invalid Hex8 connectivity")
    return c.reshape(-1,8)

def _checks(grid, reorder):
    conn = connectivity(grid, allow_voxel=reorder)
    output = np.empty_like(conn) if reorder else None
    jacobians = np.empty((grid.n_cells,8))
    count = 0
    profile = [0.,0.]
    with Progress("winding and eight Gauss Jacobians", grid.n_cells) as progress:
        for start in range(0, len(conn), BATCH):
            end = min(start+BATCH, len(conn))
            ids = conn[start:end]
            try:
                index, det = checked_batch(grid.points[ids], parallel=os.getenv("FEM_MESH_NUMBA")=="1", profile=profile)
            except ValueError as exc:
                raise ValueError(f"Elements {start}:{end}: {exc}") from exc
            changed = np.any(index != np.arange(8), axis=1)
            if reorder:
                output[start:end] = np.take_along_axis(ids,index,axis=1)
                count += np.count_nonzero(changed)
            elif changed.any():
                raise ValueError(f"Element {start+np.flatnonzero(changed)[0]}: Incorrect FEM winding")
            jacobians[start:end] = det
            progress.done = end
    print(f"[mesh] winding/brick classification {profile[0]:.3f}s | eight Gauss Jacobians {profile[1]:.3f}s", flush=True)
    return output, jacobians, count

def geometry_identity(grid):
    """Content identity includes ordering, offsets, coordinates and cell types."""
    h = sha256()
    for arr in (grid.points,grid.cell_connectivity,grid.offset,grid.celltypes):
        a = np.ascontiguousarray(arr)
        h.update(str((a.dtype.str,a.shape)).encode())
        h.update(memoryview(a).cast("B"))
    return h.hexdigest()

@dataclass(frozen=True)
class _VerifiedGeometry:
    digest: str

def has_verified_geometry(grid, proof):
    return isinstance(proof, _VerifiedGeometry) and proof.digest == geometry_identity(grid)

def _report(grid, jacobians):
    print("FEM WINDING VERIFICATION: PASS", flush=True)
    print(f"Elements verified: {grid.n_cells}; Gauss points verified: {grid.n_cells*8}", flush=True)
    print(f"Minimum detJ: {jacobians.min():.8f}; Maximum detJ: {jacobians.max():.8f}", flush=True)

def reorder_grid_hex8_fem(grid, *, return_verified=False):
    conn, det, count = _checks(grid, True)
    cells = np.empty((grid.n_cells,9),dtype=np.int64)
    cells[:,0], cells[:,1:] = 8, conn
    types = np.full(grid.n_cells,pv.CellType.HEXAHEDRON,dtype=np.uint8)
    with Progress("reconstruct ordered VTK grid"):
        fem = pv.UnstructuredGrid(cells.ravel(),types,grid.points.copy())
        for attr in ("point_data","cell_data","field_data"):
            for key in getattr(grid,attr):
                getattr(fem,attr)[key] = getattr(grid,attr)[key].copy()
        fem.cell_data["detJ"] = det
        fem.cell_data["min_detJ"] = det.min(axis=1)
        fem.cell_data["max_detJ"] = det.max(axis=1)
        # Only the exact constructed and checked ordering can reuse this proof.
        if not (np.array_equal(fem.points,grid.points) and
                np.array_equal(connectivity(fem),conn)):
            raise ValueError("VTK reconstruction changed verified geometry")
        token = _VerifiedGeometry(geometry_identity(fem))
    print(f"Elements reordered: {count}", flush=True)
    if return_verified:
        _report(fem,det)
        return fem, token
    return fem

def verify_grid_hex8_fem(grid):
    _, det, _ = _checks(grid, False)
    _report(grid,det)
    return True
