"""
test_round5_f13.py -- Comprehensive Round 5 regression tests for:
  - F_13, n=12 exact MDS certificates (2,002 minors)
  - Exact bare, dressed, and gauge-fixed distances & multiplicities
  - Effective quotient, period histogram, affine markers, 2,028 joint labels
  - Hybrid-sector weight-3 witness
  - Coherent padded-stream two-stage recovery (2,028 noiseless + 1,728 single-X)
  - Byte-for-byte preservation of all 5 original repository ZIP files
"""

import hashlib
import json
import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "src"))

from round5_f13_exact import N, Q, T_VALS, ell, mod_inv, mode_vec
from round5_stream_recovery import decode_single_x_error_aux, extract_window, pad_word


EXPECTED_ZIP_SHA256 = {
    "Audit 1 Idempotent Decomposition and Synchronizable Hybrid Subsystem Quantum Codes over.zip":
        "f78457485edcc95831bb58083e0af8d90336d2ed70813765e9360d403ee41b45",
    "Audit 2 P2_idempotent_Decomposition_Synchronizable_hybrid_quantum_codes_over__q_v.zip":
        "e992c89436565c7a3fce7db1beb06247b97cb9b76b7fbe7884846aa8ca6c0613",
    "Idempotent Decomposition and Synchronizable Hybrid Subsystem Quantum Codes over.zip":
        "f49fe5dcaea729067cbfd759b8e4f036df7d931d4951307b64de764659198a67",
    "P2_idempotent_Decomposition_Synchronizable_hybrid_quantum_codes_over__q_v.zip":
        "e992c89436565c7a3fce7db1beb06247b97cb9b76b7fbe7884846aa8ca6c0613",
    "Quantum Synchronizable.zip":
        "03b7b761caee621add73d4ec93766858ecf3c63f4d95f54ec86d30b9966a1224",
}


class TestRound5F13AndStream(unittest.TestCase):
    def setUp(self):
        with open("research/data/round5_f13_results.json") as fp:
            self.f13 = json.load(fp)
        with open("research/data/round5_stream_results.json") as fp:
            self.stream = json.load(fp)

    def test_mds_minor_certificates_2002(self):
        mc = self.f13["minor_certificates"]
        self.assertEqual(mc["S_X_binom_12_2"], 66)
        self.assertEqual(mc["S_Z_binom_12_5"], 792)
        self.assertEqual(mc["G_X_binom_12_3"], 220)
        self.assertEqual(mc["G_Z_binom_12_6"], 924)
        self.assertEqual(mc["total_minors_checked"], 2002)
        self.assertTrue(mc["all_nonsingular"])

    def test_exact_distances_and_multiplicities(self):
        d = self.f13["distances"]
        self.assertEqual((d["d_X_dress"], d["d_Z_dress"]), (6, 3))
        self.assertEqual((d["d_X_bare"], d["d_Z_bare"]), (7, 4))
        self.assertEqual(d["d_Z_fixed"], [7, 3])
        self.assertEqual(d["d_X_fixed"], [6, 4])
        m = self.f13["mds_multiplicities"]
        self.assertEqual(m["dressed_X_wt6"], 11088)
        self.assertEqual(m["dressed_Z_wt3"], 2640)
        self.assertEqual(m["bare_X_wt7"], 9504)
        self.assertEqual(m["bare_Z_wt4"], 5940)

    def test_commutation_rank_and_dimensions(self):
        self.assertEqual(self.f13["commutation_rank"], 1)
        dims = self.f13["dimensions"]
        self.assertEqual((dims["s_X"], dims["s_Z"], dims["r"], dims["K"], dims["m_eff"]), (2, 5, 1, 4, 3))

    def test_period_histogram_and_affine_markers(self):
        self.assertEqual(self.f13["period_histogram"], {"1": 1, "3": 12, "4": 12, "12": 2172})
        self.assertEqual(self.f13["O_max"], 181)
        self.assertEqual(self.f13["M_13"], 2)
        self.assertEqual(self.f13["affine_markers_verified"], 169)
        self.assertEqual(self.f13["joint_labels_verified"], 2028)

    def test_hybrid_sector_witness_live(self):
        e = [0] * N
        e[T_VALS.index(1)] = 11
        e[T_VALS.index(12)] = 3
        e[T_VALS.index(5)] = 1
        self.assertEqual([ell(j, e) for j in [1, 2, 3, 4, 5]], [0, 0, 3, 2, 0])
        self.assertEqual(sum(1 for x in e if x != 0), 3)

    def test_padding_window_indexing_live(self):
        x = list(range(N))
        p = pad_word(x, a_l=6, a_r=5)
        self.assertEqual(len(p), 23)
        self.assertEqual(extract_window(p, 0, a_l=6), x)
        self.assertEqual(extract_window(p, 1, a_l=6), [x[-1]] + x[:-1])
        self.assertEqual(extract_window(p, -1, a_l=6), x[1:] + [x[0]])

    def test_aux_single_error_decoder_live(self):
        for pos in range(N):
            t = T_VALS[pos]
            for val in range(1, Q):
                s1 = (val * t) % Q
                s2 = (val * t * t) % Q
                self.assertEqual(decode_single_x_error_aux(s1, s2), (pos, val))

    def test_stream_recovery_counts(self):
        self.assertEqual(self.stream["noiseless_cases_verified"], 2028)
        self.assertEqual(self.stream["single_X_error_cases_verified"], 1728)

    def test_original_zip_files_preserved(self):
        for name, expected in EXPECTED_ZIP_SHA256.items():
            h = hashlib.sha256(Path(name).read_bytes()).hexdigest()
            self.assertEqual(h, expected, f"Modified original zip: {name}")


if __name__ == "__main__":
    unittest.main(verbosity=2)
