"""
test_round6.py -- Round 6 regression tests:
  - Complete 181-orbit transversal U = A union B (all 2,172 full-period elements)
  - Zero-message offset-only distance d_offset,X(m_0) = 5 with Vandermonde witness
  - Full 23-qudit padded position-offset coverage (276 pairs)
  - Overleaf ZIP integrity & source consistency
"""

import json
import sys
import unittest
import zipfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "src"))

from round6_complete import (
    wp6b_complete_181_transversal,
    wp6e_zero_message_offset_distance,
    wp6h_full_padded_23_pauli_check,
)


class TestRound6(unittest.TestCase):
    def test_wp6b_complete_181_transversal_live(self):
        r = wp6b_complete_181_transversal()
        self.assertEqual(r["size_A"], 169)
        self.assertEqual(r["size_B"], 12)
        self.assertEqual(r["size_U"], 181)
        self.assertEqual(r["joint_full_period_elements_verified"], 2172)
        self.assertTrue(r["all_2172_decoded_uniquely"])

    def test_wp6e_zero_message_offset_distance_5_live(self):
        r = wp6e_zero_message_offset_distance()
        self.assertEqual(r["d_offset_X_m0"], 5)
        self.assertEqual(r["witness_weight"], 5)
        self.assertEqual(r["syndrome_ell_1_to_5"][:4], [0, 0, 0, 0])
        self.assertNotEqual(r["syndrome_ell_1_to_5"][4], 0)

    def test_wp6h_padded_23_position_offset_coverage(self):
        r = wp6h_full_padded_23_pauli_check()
        self.assertEqual(r["n_pad"], 23)
        self.assertEqual(r["total_position_offset_pairs"], 276)
        self.assertEqual(r["core_X_position_offset_pairs"], 144)
        self.assertEqual(r["ancilla_X_position_offset_pairs"], 132)
        self.assertTrue(r["non_spreading_after_inverse_padding"])

    def test_overleaf_zip_integrity_and_source_match(self):
        zpath = Path("research/revised_qsc_overleaf.zip")
        self.assertTrue(zpath.exists())
        with zipfile.ZipFile(zpath, "r") as zf:
            self.assertIsNone(zf.testzip())
            names = set(zf.namelist())
            self.assertIn("revised_qsc.tex", names)
            self.assertIn("references.bib", names)
            src_tex = Path("research/manuscript/revised_qsc.tex").read_bytes()
            src_bib = Path("research/manuscript/references.bib").read_bytes()
            self.assertEqual(zf.read("revised_qsc.tex"), src_tex)
            self.assertEqual(zf.read("references.bib"), src_bib)

    def test_round6_json_matches_live(self):
        with open("research/data/round6_results.json") as fp:
            saved = json.load(fp)
        self.assertEqual(saved["wp6b_complete_transversal"]["size_U"], 181)
        self.assertEqual(saved["wp6e_offset_distance_m0"]["d_offset_X_m0"], 5)
        self.assertEqual(saved["wp6h_padded_23_check"]["total_position_offset_pairs"], 276)


if __name__ == "__main__":
    unittest.main(verbosity=2)
