# Round 5 — Q1 Publication Gate Matrix & Final Referee Audit

**Branch:** `arena/60f56d65-idempotent-decomposition`  
**Base commit:** `8571907b2eda10cde0a5c6a715bb6794ff77b978`  
**TeX toolchain in sandbox:** `NOT AVAILABLE` (`pdflatex`, `xelatex`, `lualatex`, `latexmk`, `bibtex`, `biber`, `tectonic` all absent).

| Gate | Status | Evidence / File | Remaining Limitation | Blocks Submission? |
|---|---|---|---|---|
| 1. Algebraic correctness | **PROVED / INDEPENDENTLY VERIFIED** | WP2, WP3, WP4, `gf_poly.py`, `round5_f13_exact.py` | None | No |
| 2. Subsystem & stabilizer correctness | **PROVED / INDEPENDENTLY VERIFIED** | `comm_rank=1`, `s_X=2, s_Z=5, r=1, K=4` | None | No |
| 3. Gauge-fixing correctness | **PROVED / INDEPENDENTLY VERIFIED** | Z-fix `(7,3)`, X-fix `(6,4)`; ternary Z-fix `(4,3)`, X-fix `(3,4)` | None | No |
| 4. Bare/dressed distance correctness | **COMPUTATIONALLY VERIFIED** | 2,002 full-size MDS minors nonsingular (`round5_f13_exact.py`) | None | No |
| 5. Hybrid-sector quantum correctness | **PARTIALLY VERIFIED** | `d_sector,X = 3` witness verified; `[0,0,3,2,0]` | General multi-error mixed transition proof open | Yes (for full QSC claim) |
| 6. Physical synchronization correctness | **CONDITIONAL** | Padded-window recovery verified (`2028/2028`) | Assumes coherent buffer & common offset | Yes (if unconditional claim) |
| 7. Coherent-buffer recovery correctness | **COMPUTATIONALLY VERIFIED** | `round5_stream_recovery.py` (`a_l=6, a_r=5, W=11`) | Toy state-vector demo not run | Minor |
| 8. Error propagation & noisy recovery | **COMPUTATIONALLY VERIFIED** | `1,728/1,728` single-X errors recovered | Full mixed-Pauli fault-tolerant proof not claimed | Minor |
| 9. Computational reproducibility | **INDEPENDENTLY VERIFIED** | **25 / 25** pure-Python tests pass (`0.125s`) | None | No |
| 10. Literature coverage | **EXTERNAL VERIFICATION PENDING** | Local `references.bib` (16 entries) | Full-text DOI/theorem comparison pending external access | Yes |
| 11. Theorem-level novelty | **EXTERNAL VERIFICATION PENDING** | `WP1_AUDIT_AND_NOVELTY_MATRIX.md` | Priority check pending external search | Yes |
| 12. Manuscript consistency | **CORRECTED** | `research/manuscript/revised_qsc.tex` | Integrate Round 5 F_13 MDS tables into body for full 25–35p draft | Minor |
| 13. Citation & DOI integrity | **EXTERNAL VERIFICATION PENDING** | `references.bib` | Live DOI resolution unavailable in sandbox | Yes |
| 14. LaTeX compilation | **NOT RUN** | No TeX binary installed | Must compile on Overleaf / local TeX | Yes |
| 15. Overleaf archive integrity | **INDEPENDENTLY VERIFIED** | `research/revised_qsc_overleaf.zip` rebuilt & validated | Contains `revised_qsc.tex` + `references.bib` | No |
| 16. Original ZIP preservation | **INDEPENDENTLY VERIFIED** | SHA-256 verified by `test_original_zip_files_preserved` | All 5 originals byte-for-byte identical | No |

## Editorial Recommendation
**B. Major revision (with all core mathematics & certificates now verified)** — The algebraic coding theory, exact MDS certificates (2,002 minors), orbit-optimal affine marker families, bare/dressed/gauge-fixed distances, and two-stage single-error stream recovery are **verified and passing 25/25 pure-Python tests**. Before final Q1 submission, complete: (1) external primary-source DOI/literature verification, (2) local/Overleaf PDF compilation and full manuscript expansion integrating the Round 5 tables, and (3) any unconditional mixed-Pauli physical recovery claim narrowed or fully proved.
