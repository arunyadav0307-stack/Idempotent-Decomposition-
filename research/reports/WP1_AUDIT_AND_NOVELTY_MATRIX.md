# WP1: Independent Mathematical & Literature Audit and Novelty Matrix

**Manuscript audited:** *Idempotent Decomposition and Synchronizable Hybrid Subsystem Quantum Codes over $\mathbb{F}_q[v]/(v^3-v)$* (Authoritative baseline: `baseline_audit2/submission/Idempotent_QSC_FINAL.tex`).

## 1. Classification of Existing Baseline Results

| Baseline Result | Category | Independent Audit Verdict |
|---|---|---|
| Prop. 2.1 (CRT decomposition $R \cong \mathbb{F}_q^3$) | **A** (Established) | Verified. Standard for odd $q$. |
| Prop. 2.2 (Component dims, free iff $k_1=k_2=k_3$, Euclidean dual) | **B** (Direct consequence) | Verified. |
| Lemma 2.4 ($C^\perp \subseteq C \iff gg^* \mid x^n-1$) | **A** (Established) | Verified. |
| Lemma 2.5 (Self-reciprocal iff $-1 \in \langle q \rangle \bmod d$) | **A** (Established) | Verified. |
| Thm. 2.6 (Existence iff $-1 \notin \langle q \rangle \bmod n$) | **B** (Massey 1964 dual-containing counterpart) | Verified against all 81 pairs ($q\le 13, n\le 20$). |
| Prop. 3.1 (Interleaved lift parameters $[[3n,K:M,0,d]]_q$) | **B** (Direct consequence) | Verified. **Note:** $r=0$ always in baseline. |
| Lemma 4.1 (Collision criterion $f \mid x^\delta \beta - \beta'$) | **B** (Direct consequence) | Verified. |
| Thm. 4.2 (Necessary & sufficient window $e-1$ for $\gcd(\beta,f)=1$) | **C** (Nontrivial extension) | Verified. Prior literature stated sufficiency only. |
| Prop. 4.3 (Degree bound $a_l+a_r < \deg f$) | **A** (Established; Tansuwannont–Nemec 2026) | Verified. |
| Prop. 4.4 ($\deg f \le e-1$) | **C** (Weak form) | Verified, **but strictly improvable** to $2\deg f + 1 \le e$ (odd $e$) and $2\deg f + 2 \le e$ (even $e$) in **WP2**. |
| Thm. 4.6 (Fused threshold $e_R = \operatorname{lcm}(e_1,e_2,e_3)$) | **C** (Nontrivial extension) | Verified. |
| Lemma 4.7 & Thm. 4.8 (No-gain: $\max \operatorname{lcm} = n$) | **C** (Honest negative result) | Verified. Crucial scope constraint for ring fusion. |
| Thm. 5.2 (Hybrid collision for $\mathcal{M}_y$) | **C** (Nontrivial extension) | Verified, **but $\mathcal{M}_y$ is strictly suboptimal** — superseded by **WP4** orbit-optimal construction. |
| Rem. 5.5 (Subsystem extension with $C_z^\perp \subseteq C_x$) | **Limitation / Flaw** | Setting $C_z^\perp \subseteq C_x$ forces $r_x = k_x$, hence $r = 0$. **Resolved in WP7** via asymmetric $C_z^\perp \not\subseteq C_x$, giving an explicit $[[39,12:9,9]]_3$ code with $r=9>0$. |

## 2. Novelty Comparison Matrix (Revised Manuscript vs. Literature)

| Proposed Contribution | Closest Published Work | Precise Technical Difference |
|---|---|---|
| **WP2:** Sharp bounds $2\deg f + 1 \le e$ (odd $e$), $2\deg f + 2 \le e$ (even $e$), and $2\deg f + S_{\mathrm{sr}}(e,q) \le e$ | Fujiwara (2013); Tansuwannont–Nemec (2026) | Baseline gave $\deg f \le e-1$. Our factor-pairing proof doubles the lower bound on $e/\deg f$ and gives the exact self-reciprocal refinement. |
| **WP3:** Exact enumeration $B(q,n) = 5^s - 3^s$ and $O(sn^2)$ generating function | Empirical census in baseline | Converts an exhaustive 20,724-branch numerical census into a closed-form theorem and exact DP generating function scaling to $q\le 23, n\le 60$. |
| **WP4:** Orbit-optimal marker families & Möbius-inversion capacity $O_{\max}$ | Tansuwannont–Nemec (2026); baseline $\mathcal{M}_y$ | Replaces restricted $\mathcal{M}_y$ by full-period orbit representatives under simultaneous $\langle x\rangle$-action on $V = \prod_i \mathbb{F}_q[x]/(f_i)$. For $\mathbb{F}_3, n=13$, increases classical capacity at full window $12$ from **4** to **6** ternary symbols ($O_{\max}=1514 \ge 3^6=729$). |
| **WP5:** Joint frame-offset + Pauli-error recovery & survival analysis | Fujiwara–Tonchev–Wong (2013); Luo–Ma (2018) | Moves beyond noise-free marker syndromes by quantifying exact component-wise $t_X=1$ survival probability and verifying via Monte Carlo simulation. |
| **WP7:** Explicit asymmetric hybrid subsystem code $[[39,12:9,9]]_3$ | Tansuwannont–Nemec (2026); baseline Rem. 5.5 | Removes the $C_z^\perp \subseteq C_x$ restriction that forced $r=0$, yielding genuine gauge qudits $r=9>0$, logical $K=12>0$, classical $M=9>0$, and sync window $12$. |

## 3. Key Limitations Honestly Retained
1. Unconstrained ring fusion still cannot exceed the single-branch maximum threshold $n$ (Theorem 4.8).
2. Local PDF compilation (`pdflatex`) was **NOT RUN** in this sandbox because no TeX binary is installed; clean, compile-ready LaTeX and an Overleaf-ready ZIP are delivered.
3. Full minimum-distance enumeration of the new asymmetric WP7 subsystem code $[[39,12:9,9]]_3$ was **NOT RUN** due to exponential search size; only exact stabilizer, gauge, logical, and classical dimensions plus synchronization window are asserted.
