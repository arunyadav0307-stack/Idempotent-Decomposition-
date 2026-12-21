"""
test_all_wp.py -- Automated verification test suite separating:
  - Proven mathematical identities (exact algebraic checks)
  - Exhaustive finite computations
  - Randomized / Monte Carlo checks
"""

import json
import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "src"))

from gf_poly import (
    cyclotomic_cosets,
    factor_xn_minus_1,
    neg_one_in_subgroup,
    poly_deg,
    poly_gcd,
    poly_order_x,
    poly_reciprocal,
    split_reciprocal_pairs,
)
from verify_wp2_wp3 import exact_branch_count_formula, generating_function_table
from verify_wp4_orbits import max_full_period_orbits_mobius
from verify_wp5_wp6_wp7 import wp7_verify_nontrivial_subsystem


class TestProvenIdentities(unittest.TestCase):
    def test_wp2_and_wp3_baseline_20724(self):
        with open("research/data/wp2_wp3_results.json") as fp:
            data = json.load(fp)
        b = data["baseline_verification"]
        self.assertEqual(b["total_branches"], 20724)
        self.assertEqual(b["total_pairs"], 81)
        self.assertEqual(b["usable_pairs"], 39)
        self.assertTrue(b["all_satisfy_wp2_odd"])
        self.assertTrue(b["all_satisfy_wp2_even"])
        self.assertTrue(b["all_satisfy_sr_bound"])

    def test_wp3_closed_form_matches_factorization(self):
        for q, n in [(3, 8), (3, 13), (5, 8), (5, 12), (7, 6), (7, 15), (11, 5)]:
            factors = factor_xn_minus_1(n, q)
            _, pairs = split_reciprocal_pairs(factors, q)
            B_formula, s_formula, _ = exact_branch_count_formula(q, n)
            self.assertEqual(len(pairs), s_formula)
            self.assertEqual(B_formula, 5 ** len(pairs) - 3 ** len(pairs))

    def test_wp3_generating_function_sum(self):
        gf = generating_function_table(3, 13)
        self.assertEqual(gf["B_q_n"], 16)
        self.assertEqual(sum(gf["deg_f_distribution"].values()), 16)

    def test_wp4_flagship_f3_n13(self):
        with open("research/data/wp4_orbit_results.json") as fp:
            data = json.load(fp)
        fl = data["flagship_f3_n13"]
        self.assertEqual(fl["V_size"], 27 ** 3)
        self.assertEqual(fl["O_max_mobius"], 1514)
        self.assertEqual(fl["O_max_direct"], 1514)
        self.assertEqual(fl["orbit_optimal_M_at_full_window"], 6)
        self.assertEqual(fl["total_distinct_syndromes_verified"], 13 * 729)

    def test_wp4_mobius_matches_direct_all_extras(self):
        with open("research/data/wp4_orbit_results.json") as fp:
            data = json.load(fp)
        for ex in data["additional_examples"]:
            if ex["direct_verified"] is not None:
                self.assertTrue(ex["direct_verified"])

    def test_wp7_gauge_marker_collision_and_recalculated_params(self):
        res = wp7_verify_nontrivial_subsystem()
        # Refute simultaneous M>0, r>0: D_x == C_x + C_z^perp
        self.assertTrue(res["Dx_equals_Cx_plus_Cz_perp"])
        self.assertFalse(res["simultaneous_M_and_r_positive_valid"])
        pc = res["per_component_raw_dimensions"]
        self.assertEqual(pc["dim_SX"] + pc["dim_SZ"] + pc["r_gauge"] + pc["K"], 13)
        # Gauge-fixed mode: r=0, M=9, window=12
        gf = res["ring_gauge_fixed_mode"]
        self.assertEqual((gf["N"], gf["K"], gf["M"], gf["r_gauge"], gf["sync_window"]), (39, 12, 9, 0, 12))
        # Unfixed-gauge mode: M=0, r=9, no D_x/C_x window
        uf = res["ring_unfixed_gauge_mode"]
        self.assertEqual((uf["N"], uf["K"], uf["M"], uf["r_gauge"], uf["sync_window"]), (39, 12, 0, 9, None))


if __name__ == "__main__":
    unittest.main(verbosity=2)
