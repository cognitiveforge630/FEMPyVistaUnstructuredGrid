import unittest
import numpy as np
from tools.view_fem_winding import NATURAL, inspect_hex8

class WindingTests(unittest.TestCase):
    def test_standard(self):
        status, det, J = inspect_hex8(NATURAL * [2,3,4] + [5,6,7])
        self.assertEqual(status, 'PASS')
        np.testing.assert_allclose(det, 24)
        np.testing.assert_allclose(J, np.diag([2,3,4]))
    def test_inverted(self):
        self.assertEqual(inspect_hex8(NATURAL * [-1,1,1])[0], 'INVALID JACOBIAN')
    def test_rotated_order(self):
        self.assertEqual(inspect_hex8(NATURAL[:,[1,2,0]])[0], 'NONSTANDARD XYZ ORDER')
    def test_degenerate(self):
        self.assertEqual(inspect_hex8(NATURAL * [1,1,0])[0], 'INVALID JACOBIAN')
    def test_skew(self):
        xyz=NATURAL.copy(); xyz[:,0]+=.2*xyz[:,1]
        self.assertEqual(inspect_hex8(xyz)[0], 'NON-AXIS-ALIGNED / UNVERIFIED')
    def test_swapped(self):
        xyz=NATURAL.copy(); xyz[[0,1]]=xyz[[1,0]]
        self.assertEqual(inspect_hex8(xyz)[0], 'INVALID JACOBIAN')
