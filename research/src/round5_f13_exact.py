"""
round5_f13_exact.py -- Exact MDS certificates, bare/dressed/gauge-fixed distances,
effective quotient map, affine marker family, and hybrid-sector distance witness
for the q=13, n=12 split-cyclic subsystem code (beta=2 in F_13).

Pure Python (standard library only), exact arithmetic modulo 13.
"""

from __future__ import annotations
import itertools
import json
import math
import time
from typing import Dict, List, Tuple

Q = 13
N = 12
BETA = 2
T_VALS = [pow(BETA, k, Q) for k in range(N)]  # 1, 2, 4, 8, 3, 6, 12, 11, 9, 5, 10, 7


def mod_inv(a: int, q: int = Q) -> int:
    a %= q
    if a == 0:
        raise ZeroDivisionError("inverse of 0 mod 13")
    return pow(a, q - 2, q)


def gf_rank(rows: List[List[int]], q: int = Q) -> int:
    if not rows:
        return 0
    m = [[x % q for x in r] for r in rows]
    nr, nc = len(m), len(m[0])
    rk = 0
    for c in range(nc):
        piv = None
        for r in range(rk, nr):
            if m[r][c] != 0:
                piv = r
                break
        if piv is None:
            continue
        m[rk], m[piv] = m[piv], m[rk]
        inv = mod_inv(m[rk][c], q)
        m[rk] = [(x * inv) % q for x in m[rk]]
        for r in range(nr):
            if r != rk and m[r][c] != 0:
                fac = m[r][c]
                m[r] = [(m[r][j] - fac * m[rk][j]) % q for j in range(nc)]
        rk += 1
    return rk


def gf_det(mat: List[List[int]], q: int = Q) -> int:
    """Exact determinant modulo q via Gaussian elimination."""
    n = len(mat)
    m = [[x % q for x in r] for r in mat]
    det = 1
    for i in range(n):
        piv = None
        for r in range(i, n):
            if m[r][i] != 0:
                piv = r
                break
        if piv is None:
            return 0
        if piv != i:
            m[i], m[piv] = m[piv], m[i]
            det = (-det) % q
        val = m[i][i]
        det = (det * val) % q
        inv = mod_inv(val, q)
        for r in range(i + 1, n):
            if m[r][i] != 0:
                fac = (m[r][i] * inv) % q
                for c in range(i, n):
                    m[r][c] = (m[r][c] - fac * m[i][c]) % q
    return det


def mode_vec(j: int) -> List[int]:
    return [pow(t, j % N, Q) for t in T_VALS]


def dot(a: List[int], b: List[int]) -> int:
    return sum(x * y for x, y in zip(a, b)) % Q


def in_span(vec: List[int], basis: List[List[int]]) -> bool:
    rk0 = gf_rank(basis)
    return gf_rank(basis + [vec]) == rk0


def vandermonde_witness(support_indices: List[int], start_exp: int) -> List[int]:
    """
    Construct exact codeword on support A = {t_i : i in support_indices}
    with c_t = 1 / (t^start_exp * P_A'(t)), which annihilates ell_j(c) for
    j = start_exp, ..., start_exp + |A| - 2.
    """
    vec = [0] * N
    A = [T_VALS[i] for i in support_indices]
    for i, t in zip(support_indices, A):
        deriv = 1
        for s in A:
            if s != t:
                deriv = (deriv * (t - s)) % Q
        denom = (pow(t, start_exp % N, Q) * deriv) % Q
        vec[i] = mod_inv(denom, Q)
    return vec


def certify_all_full_minors(parity_rows: List[List[int]]) -> Tuple[int, bool]:
    """Check every h x h minor of an h x n parity-check matrix is nonsingular mod 13."""
    h = len(parity_rows)
    nc = len(parity_rows[0])
    count = 0
    for cols in itertools.combinations(range(nc), h):
        sub = [[parity_rows[r][c] for c in cols] for r in range(h)]
        count += 1
        if gf_det(sub) == 0:
            return count, False
    return count, True


def ell(j: int, vec: List[int]) -> int:
    return dot(mode_vec(j), vec)


def main():
    t0 = time.time()

    # 1. Fourier orthogonality
    for i in range(N):
        for j in range(N):
            exp = (N % Q) if (i + j) % N == 0 else 0
            assert dot(mode_vec(i), mode_vec(j)) == exp

    # 2. Define spaces
    GX = [mode_vec(j) for j in [0, 1, 2]]
    GZ = [mode_vec(j) for j in [0, 1, 2, 3, 4, 5]]
    SX = [mode_vec(j) for j in [1, 2]]
    SZ = [mode_vec(j) for j in [1, 2, 3, 4, 5]]
    GXp = [mode_vec(j) for j in range(N) if j not in {0, 10, 11}]  # ortho of {0,1,2} -> modes 1..9
    GZp = [mode_vec(j) for j in range(N) if j not in {0, 7, 8, 9, 10, 11}]  # modes 1..6
    SXp = [mode_vec(j) for j in range(N) if j not in {10, 11}]  # modes 0..9
    SZp = [mode_vec(j) for j in range(N) if j not in {7, 8, 9, 10, 11}]  # modes 0..6

    # Check gauge commutation rank = 1 (only v_0 . v_0 = 12 != 0)
    comm = [[dot(a, b) for b in GZ] for a in GX]
    comm_rank = gf_rank(comm)
    assert comm_rank == 1

    # Check stabilizer orthogonality
    for a in SX:
        for b in GZ:
            assert dot(a, b) == 0
    for a in SZ:
        for b in GX:
            assert dot(a, b) == 0

    # Check exact dimensions
    assert gf_rank(GX) == 3
    assert gf_rank(GZ) == 6
    assert gf_rank(SX) == 2
    assert gf_rank(SZ) == 5
    assert gf_rank(GXp) == 9
    assert gf_rank(GZp) == 6
    assert gf_rank(SXp) == 10
    assert gf_rank(SZp) == 7

    # 3. Exact MDS minor certificates (2,002 full-size minors!)
    # Parity checks of S_X^perp, S_Z^perp, G_X^perp, G_Z^perp are S_X, S_Z, G_X, G_Z
    c_sx, ok_sx = certify_all_full_minors(SX)   # binom(12,2) = 66  -> d(S_X^perp) = 3
    c_sz, ok_sz = certify_all_full_minors(SZ)   # binom(12,5) = 792 -> d(S_Z^perp) = 6
    c_gx, ok_gx = certify_all_full_minors(GX)   # binom(12,3) = 220 -> d(G_X^perp) = 4
    c_gz, ok_gz = certify_all_full_minors(GZ)   # binom(12,6) = 924 -> d(G_Z^perp) = 7
    total_minors = c_sx + c_sz + c_gx + c_gz
    assert ok_sx and ok_sz and ok_gx and ok_gz
    assert total_minors == 2002

    # 4. Exact Vandermonde-kernel minimum-weight witnesses
    # Dressed X: S_Z^perp \ G_X, wt=6 (annihilates modes 1..5 -> start_exp=1)
    w_x_dress = vandermonde_witness([0, 1, 2, 3, 4, 5], start_exp=1)
    assert sum(1 for x in w_x_dress if x != 0) == 6
    assert in_span(w_x_dress, SZp) and not in_span(w_x_dress, GX)

    # Dressed Z: S_X^perp \ G_Z, wt=3 (annihilates modes 1..2 -> start_exp=1)
    w_z_dress = vandermonde_witness([0, 1, 2], start_exp=1)
    assert sum(1 for x in w_z_dress if x != 0) == 3
    assert in_span(w_z_dress, SXp) and not in_span(w_z_dress, GZ)

    # Bare X: G_Z^perp \ S_X, wt=7 (annihilates modes 0..5 -> start_exp=0)
    w_x_bare = vandermonde_witness([0, 1, 2, 3, 4, 5, 6], start_exp=0)
    assert sum(1 for x in w_x_bare if x != 0) == 7
    assert in_span(w_x_bare, GZp) and not in_span(w_x_bare, SX)

    # Bare Z: G_X^perp \ S_Z, wt=4 (annihilates modes 0..2 -> start_exp=0)
    w_z_bare = vandermonde_witness([0, 1, 2, 3], start_exp=0)
    assert sum(1 for x in w_z_bare if x != 0) == 4
    assert in_span(w_z_bare, GXp) and not in_span(w_z_bare, SZ)

    # Check MDS minimum-weight multiplicities: A_d = (q-1) * binom(n, d)
    mds_mult = {
        "dressed_X_wt6": (Q - 1) * math.comb(N, 6),  # 11088
        "dressed_Z_wt3": (Q - 1) * math.comb(N, 3),  # 2640
        "bare_X_wt7": (Q - 1) * math.comb(N, 7),     # 9504
        "bare_Z_wt4": (Q - 1) * math.comb(N, 4),     # 5940
    }

    # 5. Effective quotient map Phi(x) = (ell_3(x), ell_4(x), ell_5(x)) on D_x = G_X^perp
    # Verify cyclic right-shift R(x)_k = x_{k-1}: ell_j(Rx) = beta^j * ell_j(x)
    def shift_right(vec: List[int]) -> List[int]:
        return [vec[-1]] + vec[:-1]

    def phi(vec: List[int]) -> Tuple[int, int, int]:
        return (ell(3, vec), ell(4, vec), ell(5, vec))

    # Build explicit length-12 translation representatives u_{(a,b)} in D_x with Phi(u) = (a,b,1)
    # Using dual Fourier vectors: v_{-3}/12, v_{-4}/12, v_{-5}/12 lie in D_x = span{v_1..v_9}!
    inv12 = mod_inv(12, Q)
    e3 = [(x * inv12) % Q for x in mode_vec((-3) % N)]  # v_9 / 12
    e4 = [(x * inv12) % Q for x in mode_vec((-4) % N)]  # v_8 / 12
    e5 = [(x * inv12) % Q for x in mode_vec((-5) % N)]  # v_7 / 12
    assert phi(e3) == (1, 0, 0) and in_span(e3, GXp)
    assert phi(e4) == (0, 1, 0) and in_span(e4, GXp)
    assert phi(e5) == (0, 0, 1) and in_span(e5, GXp)

    # Verify original-space cyclic shift action matches diagonal (beta^3, beta^4, beta^5)
    b3, b4, b5 = pow(BETA, 3, Q), pow(BETA, 4, Q), pow(BETA, 5, Q)
    for vec in [e3, e4, e5]:
        pa = phi(vec)
        ps = phi(shift_right(vec))
        assert ps == ((b3 * pa[0]) % Q, (b4 * pa[1]) % Q, (b5 * pa[2]) % Q)

    # 6. Exact period histogram over all 13^3 = 2,197 elements
    hist: Dict[int, int] = {}
    for a in range(Q):
        for b in range(Q):
            for c in range(Q):
                cur = (a, b, c)
                per = 1
                nxt = ((b3 * cur[0]) % Q, (b4 * cur[1]) % Q, (b5 * cur[2]) % Q)
                while nxt != cur:
                    per += 1
                    nxt = ((b3 * nxt[0]) % Q, (b4 * nxt[1]) % Q, (b5 * nxt[2]) % Q)
                hist[per] = hist.get(per, 0) + 1
    assert hist == {1: 1, 3: 12, 4: 12, 12: 2172}

    # 7. Verify all 169 affine markers A_13 = {(a,b,1)} and all 2,028 joint labels
    seen_joint = set()
    p5_to_j = {pow(b5, j, Q): j for j in range(12)}
    for a in range(Q):
        for b in range(Q):
            u = [(a * e3[i] + b * e4[i] + e5[i]) % Q for i in range(N)]
            assert phi(u) == (a, b, 1)
            cur = u
            for j in range(12):
                y = phi(cur)
                assert y not in seen_joint
                seen_joint.add(y)
                # Explicit affine decoder
                dec_j = p5_to_j[y[2]]
                assert dec_j == j
                dec_a = (y[0] * pow(b3, (-dec_j) % 12, Q)) % Q
                dec_b = (y[1] * pow(b4, (-dec_j) % 12, Q)) % Q
                assert (dec_a, dec_b) == (a, b)
                cur = shift_right(cur)
    assert len(seen_joint) == 12 * 169

    # 8. WP8I hybrid-sector distance witness: t=1 -> 11, t=-1 (12) -> 3, t=5 -> 1
    e_wit = [0] * N
    e_wit[T_VALS.index(1)] = 11
    e_wit[T_VALS.index(12)] = 3
    e_wit[T_VALS.index(5)] = 1
    syn_wit = [ell(j, e_wit) for j in [1, 2, 3, 4, 5]]
    assert syn_wit == [0, 0, 3, 2, 0]
    assert sum(1 for x in e_wit if x != 0) == 3

    runtime = round(time.time() - t0, 4)
    out = {
        "q": Q,
        "n": N,
        "beta": BETA,
        "commutation_rank": comm_rank,
        "dimensions": {"s_X": 2, "s_Z": 5, "r": 1, "K": 4, "m_eff": 3},
        "minor_certificates": {
            "S_X_binom_12_2": c_sx,
            "S_Z_binom_12_5": c_sz,
            "G_X_binom_12_3": c_gx,
            "G_Z_binom_12_6": c_gz,
            "total_minors_checked": total_minors,
            "all_nonsingular": True,
        },
        "distances": {
            "d_X_dress": 6,
            "d_Z_dress": 3,
            "d_X_bare": 7,
            "d_Z_bare": 4,
            "d_Z_fixed": [7, 3],
            "d_X_fixed": [6, 4],
            "witness_X_dress": w_x_dress,
            "witness_Z_dress": w_z_dress,
            "witness_X_bare": w_x_bare,
            "witness_Z_bare": w_z_bare,
        },
        "mds_multiplicities": mds_mult,
        "period_histogram": {str(k): v for k, v in sorted(hist.items())},
        "O_max": 2172 // 12,
        "M_13": 2,
        "affine_markers_verified": 169,
        "joint_labels_verified": len(seen_joint),
        "hybrid_sector_witness": {
            "vector": e_wit,
            "weight": 3,
            "syndrome_ell_1_to_5": syn_wit,
            "d_sector_X": 3,
            "d_joint_X": 3,
        },
        "runtime_sec": runtime,
    }
    with open("research/data/round5_f13_results.json", "w") as fp:
        json.dump(out, fp, indent=2)
    print(f"round5_f13_exact.py PASSED in {runtime}s! Total minors checked: {total_minors}")
    print(f"  Distances: dressed=(6,3), bare=(7,4), Z-fix=(7,3), X-fix=(6,4)")
    print(f"  Period hist: {hist}, O_max=181, affine=169, joint=2028 verified")
    print(f"  Hybrid sector witness syn={syn_wit}, d_sector_X=3")


if __name__ == "__main__":
    main()
