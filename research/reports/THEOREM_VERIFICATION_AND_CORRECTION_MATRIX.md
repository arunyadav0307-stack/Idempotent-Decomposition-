# Theorem Verification Report & Correction Matrix

## 1. Correction Matrix (Original Manuscript Weakness $\to$ Revised Solution)

| # | Original Manuscript Weakness | Revised Solution | Verification Artifact |
|---|---|---|---|
| C1 | Weak bound $\deg f \le e-1$ (Prop. 4.4) | Proved $2\deg f + 1 \le e$ (odd $e$), $2\deg f + 2 \le e$ (even $e$), and $2\deg f + S_{\mathrm{sr}}(e,q) \le e$ | `research/src/verify_wp2_wp3.py` (20,724/20,724 branches pass) |
| C2 | Empirical census only (20,724 branches) | Exact closed-form $B(q,n) = 5^s - 3^s$ and $O(sn^2)$ DP generating function | `research/data/wp2_wp3_results.json` (0.24s baseline, 0.0046s large range) |
| C3 | Suboptimal marker family $\mathcal{M}_y$ (4 symbols at $W=12$) | Orbit-optimal full-period representatives via Möbius inversion (**6** symbols at $W=12$, +50% capacity) | `research/src/verify_wp4_orbits.py` (9,477/9,477 syndromes injective) |
| C4 | Noise-free marker syndrome model only | Exact analytical + Monte Carlo joint frame-offset & Pauli-$X$ recovery survival analysis ($t_X=1$) | `research/src/verify_wp5_wp6_wp7.py` (2,000 trials/rate) |
| C5 | Unnormalized fusion claim risk | Normalized padded comparison table ($N_{\text{padded}}, K/N, M/N$) distinguishing single vs. 3-component ring codes | `research/data/wp5_wp6_wp7_results.json` |
| C6 | Subsystem claim had $r=0$ due to $C_z^\perp \subseteq C_x$ | Asymmetric construction $C_z^\perp \not\subseteq C_x$ yielding genuine $[[39,12:9,9]]_3$ with $r=9>0$, window $12$ | `research/tests/test_all_wp.py` (exact GF(3) rank check) |

## 2. Automated Test Suite Summary
Command: `python3 research/tests/test_all_wp.py`
Result: **6 / 6 tests PASSED in 0.007s**.
- Proven identities & closed-form branch count: PASS
- Generating function sum consistency: PASS
- WP4 flagship `F_3, n=13` orbit-optimal exhaustivity: PASS
- WP4 Möbius inversion vs direct enumeration (all 6 extra cases): PASS
- WP7 nontrivial subsystem dimensions (`dim S_X + dim S_Z + r + K = 13`): PASS
