"""
test_round2.py -- Independent cross-consistency regression tests for
Supervisor Audit Round 2 (WP7A, WP7B, WP7C, WP5B, WP8).
"""

import json
import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "src"))

from round2_wp7c_distances import (
    exact_dual_gen,
    hamming_weight,
    is_in_cyclic_code,
    poly_gcd,
    poly_lcm_monic,
    wp7c_exhaustive_distances,
)


class TestRound2CrossConsistency(unittest.TestCase):
    def test_wp7a_pigeonhole_obstruction(self):
        """13 * 3^9 = 255,879 > 3^9 = 19,683: M=9, W=12 is impossible from V=(D_x/C_x)^3."""
        v_size = 3 ** 9
        required = 13 * v_size
        self.assertEqual(v_size, 19683)
        self.assertEqual(required, 255879)
        self.assertGreater(required, v_size)
        o_max = (27 ** 3 - 1) // 13
        self.assertEqual(o_max, 1514)
        self.assertLessEqual(3 ** 6, o_max)
        self.assertLess(o_max, 3 ** 7)

    def test_wp7b_and_wp7c_live_recomputation(self):
        """Recompute exact distances and m_eff=0 live and verify against stored JSON."""
        live = wp7c_exhaustive_distances()
        with open("research/data/round2_results.json") as fp:
            saved = json.load(fp)["wp7c_distances"]
        self.assertEqual(live["m_eff_unfixed"], 0)
        self.assertEqual(live["codewords_enumerated_Dx"], 59049)
        self.assertEqual(live["m_eff_unfixed"], saved["m_eff_unfixed"])
        self.assertEqual(live["codewords_enumerated_Dx"], saved["codewords_enumerated_Dx"])
        d = live["distances"]
        self.assertEqual(d["d_Dx_min"]["min_wt"], 3)
        self.assertEqual(d["d_Dx_min"]["count"], 104)
        self.assertEqual(d["d_Cx_min"]["min_wt"], 4)
        self.assertEqual(d["d_Cx_min"]["count"], 26)
        self.assertEqual(d["d_X_dress_Dx_minus_Cz_perp"]["min_wt"], 3)
        self.assertEqual(d["d_Z_dress_Cz_minus_Cx_perp"]["min_wt"], 4)
        self.assertEqual(d["d_X_fixed_Cx_minus_Dx_perp"]["min_wt"], 4)
        self.assertEqual(d["d_Z_fixed_Dx_minus_Cx_perp"]["min_wt"], 3)
        for key in d:
            self.assertEqual(d[key]["min_wt"], saved["distances"][key]["min_wt"])
            self.assertEqual(d[key]["count"], saved["distances"][key]["count"])

    def test_wp5b_exact_within_3sigma(self):
        """Check empirical rate is within 3 standard errors of exact binomial probability."""
        with open("research/data/round2_results.json") as fp:
            wp5b = json.load(fp)["wp5b_prob_validation"]
        self.assertEqual(wp5b["trials_per_p"], 100000)
        n = wp5b["trials_per_p"]
        for row in wp5b["results"]:
            p = row["exact_t1"]
            se = (p * (1.0 - p) / n) ** 0.5
            self.assertLessEqual(row["abs_err_t1"], 3.0 * se)

    def test_wp8_found_candidate(self):
        with open("research/data/round2_results.json") as fp:
            wp8 = json.load(fp)["wp8_search"]
        self.assertGreaterEqual(len(wp8["found_examples"]), 1)
        f3_13 = [e for e in wp8["found_examples"] if e["q"] == 3 and e["n"] == 13]
        self.assertEqual(len(f3_13), 1)
        ex = f3_13[0]
        self.assertGreater(ex["K"], 0)
        self.assertGreater(ex["r"], 0)
        self.assertGreater(ex["m_eff"], 0)
        self.assertEqual(ex["e_eff"], 13)


if __name__ == "__main__":
    unittest.main(verbosity=2)
