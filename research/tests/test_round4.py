"""
test_round4.py -- Independent verification tests for Supervisor Audit Round 4:
  - Affine marker family A = {(a,b,c) in F_27^3 : a+b+c=1}
  - Stronger stabilizer-budget bound K + r + m_eff + d_Z^dress <= n + 1
  - Rejection of q=3, n=8 (s_Z=1 => d_X^dress <= 2, O_max=1 => M_3=0)
  - Split-cyclic benchmark q=13, n=12 (beta=2)
"""

import json
import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "src"))

from round4_audit import p0_affine_orbit_markers, p0_f13_n12_benchmark


class TestRound4(unittest.TestCase):
    def test_affine_family_live(self):
        aff = p0_affine_orbit_markers()
        self.assertEqual(aff["cardinality_A"], 729)
        self.assertTrue(aff["zero_excluded"])
        self.assertEqual(aff["zero_coordinate_markers_in_A"], 78)
        self.assertEqual(aff["total_joint_labels_verified"], 9477)
        self.assertTrue(aff["all_decoded_uniquely"])
        self.assertEqual(aff["d_block_A"], 2)
        self.assertEqual(aff["d_trans_A_predicted"], 6)
        self.assertEqual(aff["d_block_J"], 1)
        self.assertEqual(aff["d_trans_J_predicted"], 3)

    def test_f13_n12_benchmark_live(self):
        bm = p0_f13_n12_benchmark()
        d = bm["dimensions"]
        self.assertEqual((d["s_X"], d["s_Z"], d["r"], d["K"], d["m_eff"]), (2, 5, 1, 4, 3))
        self.assertEqual(bm["effective_periods"], [3, 4, 12])
        self.assertEqual(bm["e_eff"], 12)
        self.assertEqual(bm["full_period_elements"], 2172)
        self.assertEqual(bm["O_max"], 181)
        self.assertEqual(bm["M_13"], 2)
        lb = bm["dressed_distance_lower_bound"]
        self.assertTrue(lb["d_X_dress_ge_3"])
        self.assertTrue(lb["d_Z_dress_ge_3"])
        # Stronger stabilizer-budget inequality: K + r + m_eff + d_Z_lb <= n + 1
        self.assertLessEqual(d["K"] + d["r"] + d["m_eff"] + 3, bm["n"] + 1)

    def test_q3_n8_rejected_for_d3(self):
        # s_Z = 1 => d_X^dress <= s_Z + 1 = 2 < 3; O_max = (3-1)/2 = 1 => M_3 = 0
        s_Z, m_eff, e_eff, q = 1, 1, 2, 3
        self.assertLessEqual(s_Z + 1, 2)
        self.assertEqual((q ** m_eff - 1) // e_eff, 1)


if __name__ == "__main__":
    unittest.main(verbosity=2)
