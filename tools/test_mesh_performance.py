"""Short regression tests; no D3 allocation."""
import unittest
import numpy as np
import pyvista as pv
from tools.hex8_fem import checked_batch, order_hex8_fem, geometry_identity, verify_grid_hex8_fem
from tools.micromesh_gen import generate_mesh, validate_connectivity
from tools.micromesh_dirichlet import apply_dirichlet

class Tests(unittest.TestCase):
    def test_scalar_equivalence(self):
        r=np.random.default_rng(32)
        corners=np.array([[0,0,0],[1,0,0],[1,1,0],[0,1,0],[0,0,1],[1,0,1],[1,1,1],[0,1,1]])
        xyz=np.array([corners[r.permutation(8)]*r.uniform(.1,2,3)+r.uniform(-10,10,3) for _ in range(64)])
        i,d=checked_batch(xyz)
        for j,x in enumerate(xyz):
            _,ref,det=order_hex8_fem(x)
            np.testing.assert_array_equal(i[j],ref)
            np.testing.assert_allclose(d[j],det,rtol=1e-12,atol=0)
        for bad in (xyz[:1]*0, xyz[:1].copy(), xyz[:1].copy()):
            if np.any(bad):
                bad[0,1]=bad[0,0]
            with self.assertRaises(ValueError):
                checked_batch(bad)

    def test_geometry_validation(self):
        div=(4,8,12)
        stub=(4,8,3)
        g=generate_mesh((4,8,12),div,3,stub)
        apply_dirichlet(g)
        self.assertTrue(verify_grid_hex8_fem(g))
        self.assertEqual(g.n_cells,480)
        ident=geometry_identity(g)
        bad=g.copy(deep=True)
        bad.points[0,0]+=.1
        self.assertNotEqual(geometry_identity(bad),ident)
        with self.assertRaises(ValueError):
            validate_connectivity(bad,div,stub,verified=ident)
        bad=g.copy(deep=True)
        bad.cell_data["region"][0]=1-bad.cell_data["region"][0]
        with self.assertRaises(ValueError):
            validate_connectivity(bad,div,stub)

if __name__=="__main__":
    unittest.main()
