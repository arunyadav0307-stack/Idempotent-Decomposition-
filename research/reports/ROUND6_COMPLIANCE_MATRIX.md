# Round 6 Compliance Matrix

| Work Package | Status | Evidence / Artifact | Remaining Limitation |
|---|---|---|---|
| **WP6A** Round 5 completeness audit | **VERIFIED** | Checked all Round 5 files, baseline 25/25 pass, `f6de4d9` ancestry OK | None |
| **WP6B** Complete 181-orbit transversal $U = A \cup B$ | **PROVED & COMPUTATIONALLY VERIFIED** | `round6_complete.py`: $|A|=169, |B|=12, |U|=181$, all 2,172 full-period elements decoded uniquely (`0.0021s`) | None |
| **WP6E** Zero-message offset distance $d_{\mathrm{offset},X}(m_0)=5$ | **PROVED & COMPUTATIONALLY VERIFIED** | Weight-5 Vandermonde witness, $\mathrm{syn}=[0,0,0,0,1]$ | Full distribution across all 169 messages open |
| **WP6H** Full 23-qudit padded position–offset check | **COMPUTATIONALLY VERIFIED** | 276 pos–offset pairs (144 core + 132 ancilla), non-spreading inverse padding | Full mixed-Pauli circuit fault tolerance not claimed |
| **WP6L** Literature & DOI verification | **EXTERNAL VERIFICATION PENDING** | Local `references.bib` (16 entries) | Live DOI resolution not run |
| **WP6N** LaTeX PDF compilation | **NOT RUN** | No TeX binary in sandbox | `research/revised_qsc_overleaf.zip` verified intact |
| **WP6O** Regression test suite | **30 / 30 PASSING** | `test_all_wp.py` (6), `test_round2.py` (4), `test_round3.py` (3), `test_round4.py` (3), `test_round5_f13.py` (9), `test_round6.py` (5) | None |
