# Q1 Publication Gate — Final Status (Round 11)

| Gate | Status | Evidence / Notes |
|---|---|---|
| **Mathematical core (WP2–WP4, WP7, WP8B)** | **PROVED & VERIFIED** | Sharp reciprocal degree bounds, $B(q,n)=5^s-3^s$, M\"obius orbit capacity $O_{\max}$, stabilizer-budget bound $K+r+m_{\mathrm{eff}}+d_Z^{\mathrm{dress}}\le n+1$. |
| **Asymmetric subsystem claim (`[[39,12:9,9]]_3`)** | **CLOSED (WITHDRAWN)** | Retracted in Round 1/2 (`H_x=D_x`); exact distances over all `59,049` codewords of `D_x` verified live in `test_round2.py`. |
| **$\mathbb{F}_{13}, n=12$ split-cyclic benchmark (Rounds 5–7)** | **PROVED & COMPUTATIONALLY VERIFIED** | `2,002` MDS minors, complete `181`-orbit transversal `U=A\cup B`, exact offset-distance spectrum (`1,991` pairs), $C_{\mathrm{off}}(D)$, and `46,368/46,368` single-physical-Pauli recovery (0 failures). |
| **Manuscript integration (Rounds 8–10)** | **CLOSED** | `research/manuscript/revised_qsc.tex` integrates WP2–WP7, Relation to Prior Work (A/B/C honesty), the full $\mathbb{F}_{13},n=12$ benchmark, and Limitations. |
| **Overleaf ZIP integrity** | **VERIFIED** | `research/revised_qsc_overleaf.zip` is byte-identical to live `revised_qsc.tex` and `references.bib` (`test_round6.py::test_overleaf_zip_integrity_and_source_match`). |
| **Original repository preservation** | **VERIFIED** | All 5 original `.zip` files match their original SHA-256 hashes (`test_round5_f13.py::test_original_zip_files_preserved`). |
| **Bibliography & citation integrity (16/16)** | **CLOSED (16/16 VERIFIED)** | 2 corrected in Rounds 9–10 (`DuMaLiu2023`, `DinhEtAl2021`); remaining 14 independently verified clean against live sources. |
| **LaTeX compilation** | **EXTERNALLY VERIFIED, LOCAL COMPILE UNAVAILABLE** | Fresh sandbox check (`which` / `dpkg -l`) confirmed no TeX binary here; independent external reviewer compiled HEAD `de4b0ce` cleanly (`pdflatex -> bibtex -> pdflatex x2`, 7 pages, 0 warnings, 0 unresolved citations). |
| **Regression test suite** | **36 / 36 PASSING** | All 7 test suites pass with pure Python standard library. |
| **Fault-tolerant / multi-error recovery** | **OUT OF SCOPE (DOCUMENTED)** | Explicitly scoped in manuscript Limitations section (coherent access, common displacement, ideal recovery gates). |

## Final Editorial Recommendation

**Ready for submission review (with standard human co-author final read-through).**
All computational, bibliographic (`16/16`), and manuscript-integration gates are closed, with zero known errors remaining. Only genuine human peer review and final author proofreading (plus choosing target venue formatting) remain before submission.
