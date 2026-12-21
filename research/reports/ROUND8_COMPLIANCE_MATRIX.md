# Round 8 Compliance Matrix

| Round 8 Task | Status | Evidence / Artifact | Notes |
|---|---|---|---|
| **1. Manuscript integration** (Rounds 3–7 + test/script pointers) | **DONE** | `research/manuscript/revised_qsc.tex` | Added complete $\F_{13}, n=12$ section (MDS 2,002 minors, $U=A\cup B$, $d_{\mathrm{off}}$ spectrum, $C_{\mathrm{off}}(D)$, 46,368 Pauli recovery) + Limitations section. Local `pdflatex` is NOT installed in this sandbox (`NOT RUN` here). |
| **2. Relation to prior work** (A/B/C honesty) | **DONE** | `research/manuscript/revised_qsc.tex` (`\subsection*{Relation to prior work}`) | Transcribed exact A/B/C classification against Fujiwara (2013), Fujiwara–Tonchev–Wong (2013), Liu/Dai ring QSC papers, Massey (1964), and Tansuwannont–Nemec (2026). |
| **3. Fix misleading test docstring** (`test_round2.py`) | **DONE** | `research/tests/test_round2.py::test_wp7b_and_wp7c_live_recomputation` | Now actually calls `wp7c_exhaustive_distances()` live and asserts exact match with `research/data/round2_results.json`. |
| **4. Scope `[[39,12:9,9]]_3` distance gap** | **DONE** | `research/manuscript/revised_qsc.tex` (Limitations) | Explicitly withdrawn because $H_x=D_x$; exact distances computed for the valid modes (`dressed (3,3), bare (4,4), Z-fix (4,3), X-fix (3,4)`). |
| **5. External DOI verification** (remaining 13 entries) | **PENDING** | No outbound web/DOI resolution access in this sandbox | Explicitly listed in Limitations & `Q1_PUBLICATION_GATE.md`; 3 entries spot-checked by independent reviewer. |
| **6. Regenerate Overleaf ZIP + extend test** | **DONE** | `research/revised_qsc_overleaf.zip`, `test_round6.py::test_overleaf_zip_integrity_and_source_match` | Checks byte-for-byte match for both `revised_qsc.tex` AND `references.bib`. |
