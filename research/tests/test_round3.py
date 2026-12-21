"""
test_round3.py -- Specification-level regression tests for Supervisor Audit Round 3.
"""

import json
import unittest


class TestRound3Specifications(unittest.TestCase):
    def test_wp7d_dressed_bare_fixed_distances(self):
        with open("research/data/round3_results.json") as fp:
            d = json.load(fp)["wp7d_wp7e"]["distances"]
        self.assertEqual((d["d_Dx"]["min_wt"], d["d_Dx"]["count"]), (3, 104))
        self.assertEqual((d["d_Cx"]["min_wt"], d["d_Cx"]["count"]), (4, 26))
        self.assertEqual((d["d_Cz"]["min_wt"], d["d_Cz"]["count"]), (4, 26))
        # Dressed C(S) \ G = (3, 3)
        self.assertEqual((d["d_X_dress_SZp_minus_GX"]["min_wt"], d["d_X_dress_SZp_minus_GX"]["count"]), (3, 104))
        self.assertEqual((d["d_Z_dress_SXp_minus_GZ"]["min_wt"], d["d_Z_dress_SXp_minus_GZ"]["count"]), (3, 104))
        # Bare C(G) \ S = (4, 4)
        self.assertEqual((d["d_X_bare_Cx_minus_SX"]["min_wt"], d["d_X_bare_Cx_minus_SX"]["count"]), (4, 26))
        self.assertEqual((d["d_Z_bare_Cz_minus_SZ"]["min_wt"], d["d_Z_bare_Cz_minus_SZ"]["count"]), (4, 26))
        # Fixing Z-gauge -> (4, 3); fixing X-gauge -> (3, 4)
        self.assertEqual((d["d_X_fixed_Z_Cx_minus_Dxp"]["min_wt"], d["d_Z_fixed_Z_Dx_minus_Cxp"]["min_wt"]), (4, 3))
        self.assertEqual((d["d_X_fixed_X_Dx_minus_Czp"]["min_wt"], d["d_Z_fixed_X_Cz_minus_Dxp"]["min_wt"]), (3, 4))

    def test_wp7e_all_26_nonzero_cosets(self):
        with open("research/data/round3_results.json") as fp:
            cs = json.load(fp)["wp7d_wp7e"]["wp7e_coset_summary"]
        self.assertEqual(cs["total_cosets"], 27)
        self.assertEqual(cs["nonzero_coset_min_wts"], [3])
        self.assertEqual(cs["nonzero_coset_wt3_counts"], [4])

    def test_wp8a_all_four_previous_candidates_sX_zero(self):
        with open("research/data/round3_results.json") as fp:
            cands = json.load(fp)["wp8a_audit"]
        self.assertEqual(len(cands), 4)
        for c in cands:
            self.assertEqual(c["s_X"], 0)
            self.assertTrue(c["d_Z_dress_eq_1_forced"])
            self.assertEqual(c["M_complete_qary"], 0)
            # Stabilizer-budget inequality: K + r + m_eff <= n
            self.assertLessEqual(c["K"] + c["r"] + c["m_eff"], c["n"])


if __name__ == "__main__":
    unittest.main(verbosity=2)
