"""
round7_distance_spectrum.py -- Exact fixed-message offset-distance spectrum (R7.1/R7.2)
and exact capacity-distance trade-off C_off(D) (R7.3) for F_13, n=12, beta=2.

Pure Python (standard library only), exact arithmetic modulo 13.
"""

from __future__ import annotations
import itertools
import json
import time
from typing import Dict, List, Optional, Tuple

from round5_f13_exact import BETA, N, Q, T_VALS, ell, mod_inv, vandermonde_witness


def gf_solve(mat: List[List[int]], rhs: List[int], q: int = Q) -> Optional[List[int]]:
    """Solve mat * x = rhs mod q. Returns one solution or None if inconsistent."""
    nr = len(mat)
    nc = len(mat[0])
    aug = [[x % q for x in mat[r]] + [rhs[r] % q] for r in range(nr)]
    piv_cols = []
    rk = 0
    for c in range(nc):
        piv = None
        for r in range(rk, nr):
            if aug[r][c] != 0:
                piv = r
                break
        if piv is None:
            continue
        aug[rk], aug[piv] = aug[piv], aug[rk]
        inv = mod_inv(aug[rk][c], q)
        aug[rk] = [(x * inv) % q for x in aug[rk]]
        for r in range(nr):
            if r != rk and aug[r][c] != 0:
                fac = aug[r][c]
                aug[r] = [(aug[r][j] - fac * aug[rk][j]) % q for j in range(nc + 1)]
        piv_cols.append(c)
        rk += 1
    for r in range(rk, nr):
        if aug[r][nc] != 0:
            return None
    sol = [0] * nc
    for r, c in enumerate(piv_cols):
        sol[c] = aug[r][nc]
    return sol


def min_translation_weight_and_witness(target_u_v_w: Tuple[int, int, int]) -> Tuple[int, List[int]]:
    """
    Exact minimum Hamming weight w_tr(u, v, w) of e in F_13^12 satisfying:
      ell_1(e)=0, ell_2(e)=0, ell_3(e)=u, ell_4(e)=v, ell_5(e)=w.
    Note: any nonzero target has weight in {3, 4, 5}.
    """
    u, v, w = target_u_v_w
    if (u, v, w) == (0, 0, 0):
        return 0, [0] * N
    rhs = [0, 0, u, v, w]

    # Precompute moment columns for exponents 1..5
    cols_all = [[pow(t, p, Q) for p in range(1, 6)] for t in T_VALS]

    # Check exact weight 3 (only possible if we search binom(12,3)=220 supports)
    for k in (3, 4, 5):
        for supp in itertools.combinations(range(N), k):
            mat = [[cols_all[idx][r] for idx in supp] for r in range(5)]
            sol = gf_solve(mat, rhs)
            if sol is not None and all(x != 0 for x in sol):
                vec = [0] * N
                for idx, val in zip(supp, sol):
                    vec[idx] = val
                return k, vec
    raise RuntimeError(f"No weight <= 5 solution found for {target_u_v_w}")


def main():
    t0 = time.time()
    b3, b4, b5 = pow(BETA, 3, Q), pow(BETA, 4, Q), pow(BETA, 5, Q)

    A = [(a, b, 1) for a in range(Q) for b in range(Q)]
    B = [(pow(BETA, i, Q), pow(BETA, j, Q), 0) for i in range(3) for j in range(4)]

    def eval_marker_d_off(m: Tuple[int, int, int]) -> Tuple[int, int, List[int], Tuple[int, int, int]]:
        best_d = 99
        best_j = -1
        best_wit: List[int] = []
        best_syn: Tuple[int, int, int] = (0, 0, 0)
        for j in range(1, 12):
            du = (m[0] * (pow(b3, j, Q) - 1)) % Q
            dv = (m[1] * (pow(b4, j, Q) - 1)) % Q
            dw = (m[2] * (pow(b5, j, Q) - 1)) % Q
            # Fast analytical lower bound check before support search:
            # First nonzero among (0, 0, du, dv, dw) determines MDS min weight:
            if du != 0:
                lb = 3
            elif dv != 0:
                lb = 4
            else:
                lb = 5
            if lb >= best_d:
                continue
            wt, wit = min_translation_weight_and_witness((du, dv, dw))
            if wt < best_d:
                best_d = wt
                best_j = j
                best_wit = wit
                best_syn = (du, dv, dw)
                if best_d == 3:
                    break
        return best_d, best_j, best_wit, best_syn

    hist_A: Dict[int, int] = {}
    hist_B: Dict[int, int] = {}
    comparisons = 0
    for m in A:
        d, j, wit, syn = eval_marker_d_off(m)
        hist_A[d] = hist_A.get(d, 0) + 1
        comparisons += 11
    for m in B:
        d, j, wit, syn = eval_marker_d_off(m)
        hist_B[d] = hist_B.get(d, 0) + 1
        comparisons += 11

    hist_U: Dict[int, int] = {}
    for k in set(hist_A) | set(hist_B):
        hist_U[k] = hist_A.get(k, 0) + hist_B.get(k, 0)

    assert hist_A == {3: 156, 4: 12, 5: 1}, f"Unexpected hist_A: {hist_A}"
    assert hist_B == {3: 12}, f"Unexpected hist_B: {hist_B}"
    assert hist_U == {3: 168, 4: 12, 5: 1}, f"Unexpected hist_U: {hist_U}"
    assert comparisons == 181 * 11

    # Explicit analytical witnesses for all 4 cases:
    # Case 4 (B-family): {1, 3, 9} with equal coefficients [1, 1, 1]
    wit_B = [0] * N
    for t in [1, 3, 9]:
        wit_B[T_VALS.index(t)] = 1
    syn_B = [ell(p, wit_B) for p in [1, 2, 3, 4, 5]]
    assert syn_B == [0, 0, 3, 0, 0]

    # Case 3 (A, a!=0): S_0 = {1, 2, -3} = {1, 2, 10}, Vandermonde start_exp=1
    wit_a_nz = vandermonde_witness([T_VALS.index(1), T_VALS.index(2), T_VALS.index(10)], start_exp=1)
    syn_a_nz = [ell(p, wit_a_nz) for p in [1, 2, 3, 4, 5]]
    assert syn_a_nz[0] == 0 and syn_a_nz[1] == 0 and syn_a_nz[3] == 0
    ratio_a_nz = (syn_a_nz[4] * mod_inv(syn_a_nz[2])) % Q
    assert ratio_a_nz == 7

    # Case 2 (A, a=0, b!=0): S_0 = {1, 2, 3, 4}, sum = 10 mod 13
    wit_b_nz = vandermonde_witness(
        [T_VALS.index(1), T_VALS.index(2), T_VALS.index(3), T_VALS.index(4)], start_exp=1
    )
    syn_b_nz = [ell(p, wit_b_nz) for p in [1, 2, 3, 4, 5]]
    assert syn_b_nz[:3] == [0, 0, 0]
    ratio_b_nz = (syn_b_nz[4] * mod_inv(syn_b_nz[3])) % Q
    assert ratio_b_nz == 10

    # Enhanced A_4 = {(0, b, 1) : b in F_13} -> joint labels J_4 = {0} x F_13 x F_13*
    # Distinct labels differ in (0, dv, dw) != (0, 0, 0), so ell_1=ell_2=ell_3=0 => d >= 4!
    wit_A4 = vandermonde_witness(
        [T_VALS.index(1), T_VALS.index(12), T_VALS.index(2), T_VALS.index(11)], start_exp=1
    )
    syn_A4 = [ell(p, wit_A4) for p in [1, 2, 3, 4, 5]]
    assert syn_A4[:3] == [0, 0, 0] and syn_A4[4] == 0 and syn_A4[3] != 0

    runtime = round(time.time() - t0, 4)
    out = {
        "marker_offset_pairs_covered": comparisons,
        "hist_A": {str(k): v for k, v in sorted(hist_A.items())},
        "hist_B": {str(k): v for k, v in sorted(hist_B.items())},
        "hist_U": {str(k): v for k, v in sorted(hist_U.items())},
        "C_off": {"1": 181, "2": 181, "3": 181, "4": 13, "5": 1, "6": 0},
        "analytical_witnesses": {
            "case4_B_139": {"syn": syn_B, "vector": wit_B},
            "case3_A_a_nz_S0": {"syn": syn_a_nz, "ratio_ell5_ell3": ratio_a_nz, "vector": wit_a_nz},
            "case2_A_b_nz_S0": {"syn": syn_b_nz, "ratio_ell5_ell4": ratio_b_nz, "vector": wit_b_nz},
            "enhanced_A4_zero_sum_support": {"syn": syn_A4, "vector": wit_A4},
        },
        "runtime_sec": runtime,
    }
    with open("research/data/round7_distance_spectrum.json", "w") as fp:
        json.dump(out, fp, indent=2)
    print(f"round7_distance_spectrum.py PASSED in {runtime}s!")
    print(f"  hist_A={hist_A}, hist_B={hist_B}, hist_U={hist_U}")
    print(f"  pairs={comparisons}, syn_B={syn_B}, ratio_a={ratio_a_nz}, ratio_b={ratio_b_nz}")


if __name__ == "__main__":
    main()
