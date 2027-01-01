"""Short mesh-only benchmark against the retained scalar reference."""
import argparse
from time import perf_counter
import numpy as np
from tools.hex8_fem import checked_batch, order_hex8_fem

def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--cells",type=int,default=4096)
    p.add_argument("--numba",action="store_true")
    args=p.parse_args()
    if not 1<=args.cells<=20000:
        p.error("Short benchmark supports 1..20000 cells")
    rng=np.random.default_rng(123)
    corners=np.array([[0,0,0],[1,0,0],[1,1,0],[0,1,0],[0,0,1],[1,0,1],[1,1,1],[0,1,1]])
    xyz=np.array([corners[rng.permutation(8)]*[.125,.0625,.0625]+rng.integers(-20,20,3) for _ in range(args.cells)])
    start=perf_counter()
    ref=[order_hex8_fem(x) for x in xyz]
    scalar=perf_counter()-start
    if args.numba:
        start=perf_counter()
        checked_batch(xyz[:16],parallel=True)
        print(f"Numba warmup: {perf_counter()-start:.3f}s")
    start=perf_counter()
    idx,det=checked_batch(xyz,parallel=args.numba)
    elapsed=perf_counter()-start
    np.testing.assert_array_equal(idx,np.array([r[1] for r in ref]))
    np.testing.assert_allclose(det,np.array([r[2] for r in ref]),rtol=1e-12,atol=0)
    print(f"PASS: {len(xyz)} cells, all {len(xyz)*8} determinants; scalar {scalar:.4f}s, batch {elapsed:.4f}s, speedup {scalar/elapsed:.2f}x")
if __name__=="__main__":
    main()
