# Round 7 Compliance Matrix

| Work Package | Status | Evidence / Artifact | Remaining Limitation |
|---|---|---|---|
| **R7.1** Exact fixed-message offset-distance spectrum | **PROVED & COMPUTATIONALLY VERIFIED** | `hist_A={3:156,4:12,5:1}`, `hist_B={3:12}`, `hist_U={3:168,4:12,5:1}` | None |
| **R7.2** Independent computational certificates | **COMPUTATIONALLY VERIFIED** | `round7_distance_spectrum.py` (`0.3924s`), 1,991 relative pairs | None |
| **R7.3** Exact capacity–distance trade-off $C_{\mathrm{off}}(D)$ | **PROVED & COMPUTATIONALLY VERIFIED** | `181` ($D\le 3$), `13` ($D=4$, $A_4$), `1` ($D=5$), `0` ($D\ge 6$) | None |
| **R7.4** Full quantum-sector transition theorem | **PROVED** | `d_X^dress=6, d_Z^dress=3`; $A_4$ has $d_{\mathrm{joint}}=4$ while quantum $d=3$ | None |
| **R7.5** Complete 46,368 single-physical-Pauli recovery | **COMPUTATIONALLY VERIFIED** | `round7_full_pauli_recovery.py` (`0.5992s`): X=3312, Z=3312, XZ=39744, 0 failures | Fault tolerance not claimed |
| **R7.6** Coherent stream theorem & window-only obstruction | **CONDITIONAL** | Padded coherent buffer model documented | Full LaTeX integration pending |
| **R7.7** Stabilizer-budget proof | **PROVED** | `prop:wp8b`: $K+r+m_{\mathrm{eff}}+d_Z^{\mathrm{dress}}\le n+1$ | None |
| **Regression Suite** | **36 / 36 PASSING** | All 7 test files pass | Local `pdflatex` NOT RUN |
