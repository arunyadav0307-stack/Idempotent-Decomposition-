"""
test_round7.py -- Round 7 regression tests:
  - Exact offset-distance histograms for A, B, U (1,991 relative pairs)
  - Exact capacity-distance trade-off C_off(D)
  - Analytical witnesses for Cases 2, 3, 4 and enhanced A_4 family
  - Complete 46,368 fixed-marker single-physical-Pauli recovery (X, Z, mixed XZ)
"""

import json
import unittest


class TestRound7(unittest.TestCase):
    def setUp(self):
        with open("research/data/round7_distance_spectrum.json") as fp:
            self.spec = json.load(fp)
        with open("research/data/round7_full_pauli_results.json") as fp:
            self.pauli = json.load(fp)

    def test_histograms_and_1991_pairs(self):
        self.assertEqual(self.spec["marker_offset_pairs_covered"], 1991)
        self.assertEqual(self.spec["hist_A"], {"3": 156, "4": 12, "5": 1})
        self.assertEqual(self.spec["hist_B"], {"3": 12})
        self.assertEqual(self.spec["hist_U"], {"3": 168, "4": 12, "5": 1})

    def test_capacity_distance_tradeoff(self):
        self.assertEqual(
            self.spec["C_off"],
            {"1": 181, "2": 181, "3": 181, "4": 13, "5": 1, "6": 0},
        )

    def test_analytical_witnesses(self):
        aw = self.spec["analytical_witnesses"]
        self.assertEqual(aw["case4_B_139"]["syn"], [0, 0, 3, 0, 0])
        self.assertEqual(aw["case3_A_a_nz_S0"]["ratio_ell5_ell3"], 7)
        self.assertEqual(aw["case2_A_b_nz_S0"]["ratio_ell5_ell4"], 10)
        self.assertEqual(aw["enhanced_A4_zero_sum_support"]["syn"][:3], [0, 0, 0])
        self.assertEqual(aw["enhanced_A4_zero_sum_support"]["syn"][4], 0)
        self.assertNotEqual(aw["enhanced_A4_zero_sum_support"]["syn"][3], 0)

    def test_all_46368_pauli_cases_zero_failures(self):
        p = self.pauli
        self.assertEqual(p["total_executed"], 46368)
        self.assertEqual(p["pure_X"], 3312)
        self.assertEqual(p["pure_Z"], 3312)
        self.assertEqual(p["mixed_XZ"], 39744)
        self.assertEqual(p["offset_failures"], 0)
        self.assertEqual(p["msg_failures"], 0)
        self.assertEqual(p["logical_failures"], 0)

    def test_symmetry_coverage_counts(self):
        p = self.pauli
        self.assertEqual(p["symmetry_covered_across_169_A"], 7836192)
        self.assertEqual(p["symmetry_covered_across_181_U"], 8392608)

    def test_core_and_ancilla_partition(self):
        p = self.pauli
        self.assertEqual(p["core_cases"] + p["ancilla_cases"], 46368)
        self.assertEqual(p["in_window_cases"] + p["out_of_window_cases"], 46368)


if __name__ == "__main__":
    unittest.main(verbosity=2)
