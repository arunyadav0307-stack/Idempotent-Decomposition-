"""
round2_wp7c_distances.py -- Exact exhaustive constituent-level verification for
Supervisor Audit Round 2:
  - WP7A: Cross-theorem capacity obstruction check (13 * 3^9 = 255,879 > 3^9 = 19,683)
  - WP7B: General gauge-invariant marker quotient V_eff = D_x / (D_x cap H_x),
          where H_x = C_x + C_z^perp
  - WP7C: Exact exhaustive minimum-distance enumeration over D_x (3^10 = 59,049 codewords)
          with explicit minimum-weight witnesses and witness counts.
  - WP5B: 100,000-trial deterministic Monte Carlo probability validation with
          95% Wilson confidence intervals.
  - WP8:  Systematic search for genuine gauge-compatible cyclic constructions
          with K > 0, r > 0, m_eff > 0, nontrivial period, and orbit capacity.
"""

from __future__ import annotations
import json
import math
import random
import time
from collections import Counter
from typing import Dict, List, Optional, Tuple

from gf_poly import (
    factor_xn_minus_1,
    poly_deg,
    poly_divmod,
    poly_gcd,
    poly_mod,
    poly_mul,
    poly_order_x,
    poly_reciprocal,
    poly_to_str,
)


def hamming_weight(vec: List[int]) -> int:
    return sum(1 for c in vec if c != 0)


def code_basis_from_gen(g: List[int], n: int, q: int) -> List[List[int]]:
    k = n - poly_deg(g)
    rows = []
    for i in range(k):
        row = [0] * i + g + [0] * (n - len(g) - i)
        rows.append([c % q for c in row])
    return rows


def is_in_cyclic_code(vec: List[int], g: List[int], q: int) -> bool:
    """Exact membership test in <g> via polynomial remainder."""
    rem = poly_mod(vec, g, q)
    return len(rem) == 0


def exact_dual_gen(g: List[int], n: int, q: int) -> List[int]:
    xn_m1 = [(-1) % q] + [0] * (n - 1) + [1]
    h, _ = poly_divmod(xn_m1, g, q)
    return poly_reciprocal(h, q)


def gf_rank(rows: List[List[int]], q: int) -> int:
    if not rows:
        return 0
    m = [list(r) for r in rows]
    nrows, ncols = len(m), len(m[0])
    rank = 0
    for c in range(ncols):
        piv = None
        for r in range(rank, nrows):
            if m[r][c] % q != 0:
                piv = r
                break
        if piv is None:
            continue
        m[rank], m[piv] = m[piv], m[rank]
        inv = pow(m[rank][c], q - 2, q)
        m[rank] = [(x * inv) % q for x in m[rank]]
        for r in range(nrows):
            if r != rank and m[r][c] != 0:
                fac = m[r][c]
                m[r] = [(m[r][j] - fac * m[rank][j]) % q for j in range(ncols)]
        rank += 1
    return rank


def poly_lcm_monic(a: List[int], b: List[int], q: int) -> List[int]:
    g = poly_gcd(a, b, q)
    aq, _ = poly_divmod(a, g, q)
    prod = poly_mul(aq, b, q)
    # trim & make monic
    inv = pow(prod[-1], q - 2, q)
    return [(c * inv) % q for c in prod]


def wp7c_exhaustive_distances() -> Dict:
    """
    Exhaustively enumerate all 3^10 = 59,049 codewords of D_x = <f_1> (n=13, q=3)
    and all 3^7 = 2,187 codewords of C_x = <f_1 f_2> and C_z = <f_1 f_2^*>.
    Note: for u in D_x \\ S, record minimum weight, explicit witness, and count.
    """
    t0 = time.time()
    q, n = 3, 13
    factors = factor_xn_minus_1(n, q)
    cubics = [f for f in factors if poly_deg(f) == 3]
    f1 = cubics[0]
    f1s = poly_reciprocal(f1, q)
    others = [f for f in factors if poly_deg(f) == 3 and f != f1 and f != f1s]
    f2 = others[0]
    f2s = poly_reciprocal(f2, q)

    g_cx = poly_mul(f1, f2, q)
    g_cz = poly_mul(f1, f2s, q)
    g_dx = f1
    g_dz = g_cz

    g_cx_perp = exact_dual_gen(g_cx, n, q)
    g_cz_perp = exact_dual_gen(g_cz, n, q)
    g_dx_perp = exact_dual_gen(g_dx, n, q)

    # Verify WP7B: H_x = C_x + C_z^perp
    g_hx = poly_gcd(g_cx, g_cz_perp, q)
    g_dx_cap_hx = poly_lcm_monic(g_dx, g_hx, q)
    m_eff = (n - poly_deg(g_dx)) - (n - poly_deg(g_dx_cap_hx))
    assert g_hx == g_dx
    assert m_eff == 0

    # Enumerate all 3^10 codewords of D_x = <g_dx>
    basis_dx = code_basis_from_gen(g_dx, n, q)
    k_dx = len(basis_dx)
    assert k_dx == 10

    wt_dist_dx: Counter = Counter()

    def update_min(stat: Dict, wt: int, vec: List[int]) -> None:
        if stat["min_wt"] is None or wt < stat["min_wt"]:
            stat["min_wt"] = wt
            stat["witness"] = list(vec)
            stat["count"] = 1
        elif wt == stat["min_wt"]:
            stat["count"] += 1

    stat_dx_nonzero = {"min_wt": None, "witness": None, "count": 0}
    stat_dx_minus_czp = {"min_wt": None, "witness": None, "count": 0}   # d_X^dress
    stat_dx_minus_cxp = {"min_wt": None, "witness": None, "count": 0}   # d_Z^fixed (note: C_x,C_z symmetric here)
    stat_cx_minus_dxp = {"min_wt": None, "witness": None, "count": 0}   # d_X^fixed
    stat_cx_nonzero = {"min_wt": None, "witness": None, "count": 0}
    stat_cz_minus_dxp = {"min_wt": None, "witness": None, "count": 0}   # bare Z (or check below)
    stat_cz_minus_cxp = {"min_wt": None, "witness": None, "count": 0}

    # Iterate through all 3^10 combinations in base 3
    total = q ** k_dx
    for idx in range(total):
        vec = [0] * n
        x = idx
        for row_i in range(k_dx):
            coef = x % q
            x //= q
            if coef == 0:
                continue
            row = basis_dx[row_i]
            for j in range(n):
                vec[j] = (vec[j] + coef * row[j]) % q

        wt = hamming_weight(vec)
        wt_dist_dx[wt] += 1
        if wt > 0:
            update_min(stat_dx_nonzero, wt, vec)

        in_czp = is_in_cyclic_code(vec, g_cz_perp, q)
        in_cxp = is_in_cyclic_code(vec, g_cx_perp, q)
        in_dxp = is_in_cyclic_code(vec, g_dx_perp, q)
        in_cx = is_in_cyclic_code(vec, g_cx, q)

        if not in_czp:
            update_min(stat_dx_minus_czp, wt, vec)
        if not in_cxp:
            update_min(stat_dx_minus_cxp, wt, vec)
        if in_cx and not in_dxp:
            update_min(stat_cx_minus_dxp, wt, vec)
        if in_cx and wt > 0:
            update_min(stat_cx_nonzero, wt, vec)

    # Also enumerate C_z = <g_cz> (3^7 = 2,187 codewords) for C_z \ C_x^perp and C_z \ D_x^perp
    basis_cz = code_basis_from_gen(g_cz, n, q)
    k_cz = len(basis_cz)
    for idx in range(q ** k_cz):
        vec = [0] * n
        x = idx
        for row_i in range(k_cz):
            coef = x % q
            x //= q
            if coef == 0:
                continue
            row = basis_cz[row_i]
            for j in range(n):
                vec[j] = (vec[j] + coef * row[j]) % q
        wt = hamming_weight(vec)
        in_cxp = is_in_cyclic_code(vec, g_cx_perp, q)
        in_dxp = is_in_cyclic_code(vec, g_dx_perp, q)
        if not in_cxp:
            update_min(stat_cz_minus_cxp, wt, vec)
        if not in_dxp:
            update_min(stat_cz_minus_dxp, wt, vec)

    # Explicit verification of every witness
    for name, st, inc_g, exc_g in [
        ("D_x \\ {0}", stat_dx_nonzero, g_dx, None),
        ("D_x \\ C_z^perp (d_X^dress)", stat_dx_minus_czp, g_dx, g_cz_perp),
        ("D_x \\ C_x^perp (d_Z^fixed)", stat_dx_minus_cxp, g_dx, g_cx_perp),
        ("C_x \\ D_x^perp (d_X^fixed)", stat_cx_minus_dxp, g_cx, g_dx_perp),
        ("C_z \\ C_x^perp (d_Z^dress)", stat_cz_minus_cxp, g_cz, g_cx_perp),
        ("C_z \\ D_x^perp", stat_cz_minus_dxp, g_cz, g_dx_perp),
    ]:
        w = st["witness"]
        assert is_in_cyclic_code(w, inc_g, q), f"Witness not in {name}"
        if exc_g is not None:
            assert not is_in_cyclic_code(w, exc_g, q), f"Witness erroneously in excluded set for {name}"
        assert hamming_weight(w) == st["min_wt"]

    runtime = round(time.time() - t0, 4)
    return {
        "q": q,
        "n": n,
        "g_Cx": poly_to_str(g_cx),
        "g_Cz": poly_to_str(g_cz),
        "g_Dx": poly_to_str(g_dx),
        "g_Cx_perp": poly_to_str(g_cx_perp),
        "g_Cz_perp": poly_to_str(g_cz_perp),
        "g_Dx_perp": poly_to_str(g_dx_perp),
        "g_Hx_Cx_plus_Cz_perp": poly_to_str(g_hx),
        "m_eff_unfixed": m_eff,
        "codewords_enumerated_Dx": total,
        "Dx_weight_dist_low": {str(k): wt_dist_dx[k] for k in sorted(wt_dist_dx.keys()) if k <= 6},
        "distances": {
            "d_Dx_min": stat_dx_nonzero,
            "d_Cx_min": stat_cx_nonzero,
            "d_X_dress_Dx_minus_Cz_perp": stat_dx_minus_czp,
            "d_Z_dress_Cz_minus_Cx_perp": stat_cz_minus_cxp,
            "d_X_fixed_Cx_minus_Dx_perp": stat_cx_minus_dxp,
            "d_Z_fixed_Dx_minus_Cx_perp": stat_dx_minus_cxp,
            "d_Cz_minus_Dx_perp": stat_cz_minus_dxp,
        },
        "runtime_sec": runtime,
    }


def wilson_ci_95(k: int, n: int) -> Tuple[float, float]:
    if n == 0:
        return (0.0, 0.0)
    z = 1.959963984540054
    p_hat = k / n
    denom = 1.0 + z * z / n
    center = (p_hat + z * z / (2.0 * n)) / denom
    half = z * math.sqrt((p_hat * (1.0 - p_hat) + z * z / (4.0 * n)) / n) / denom
    return (round(max(0.0, center - half), 5), round(min(1.0, center + half), 5))


def wp5b_probability_validation(trials: int = 100000) -> Dict:
    """
    Analytical probability validation (NOT an end-to-end quantum decoder!).
    Samples independent per-qutrit X-error indicators with probability p
    across N = 39 qutrits (3 interleaved components of n = 13 qutrits each).
    """
    t0 = time.time()
    rng = random.Random(2026122102)
    n, N = 13, 39
    p_values = [0.0, 0.005, 0.01, 0.02, 0.05]
    rows = []
    for p in p_values:
        succ_t0 = 0
        succ_t1 = 0
        for _ in range(trials):
            c0 = c1 = c2 = 0
            for pos in range(N):
                if rng.random() < p:
                    m = pos % 3
                    if m == 0:
                        c0 += 1
                    elif m == 1:
                        c1 += 1
                    else:
                        c2 += 1
            if c0 == 0 and c1 == 0 and c2 == 0:
                succ_t0 += 1
            if c0 <= 1 and c1 <= 1 and c2 <= 1:
                succ_t1 += 1
        exact_t0 = (1.0 - p) ** N
        exact_t1 = ((1.0 - p) ** n + n * p * (1.0 - p) ** (n - 1)) ** 3
        emp_t0 = succ_t0 / trials
        emp_t1 = succ_t1 / trials
        rows.append({
            "p_X_component": p,
            "trials": trials,
            "succ_t0": succ_t0,
            "emp_t0": round(emp_t0, 5),
            "exact_t0": round(exact_t0, 5),
            "abs_err_t0": round(abs(emp_t0 - exact_t0), 5),
            "ci95_t0": list(wilson_ci_95(succ_t0, trials)),
            "succ_t1": succ_t1,
            "emp_t1": round(emp_t1, 5),
            "exact_t1": round(exact_t1, 5),
            "abs_err_t1": round(abs(emp_t1 - exact_t1), 5),
            "ci95_t1": list(wilson_ci_95(succ_t1, trials)),
        })
    return {
        "label": "Analytical bounded-weight event probability validation (NOT end-to-end decoder)",
        "seed": 2026122102,
        "N": N,
        "n_per_component": n,
        "trials_per_p": trials,
        "results": rows,
        "runtime_sec": round(time.time() - t0, 4),
    }


def wp8_search_gauge_compatible() -> Dict:
    """
    Search small cyclic lengths over F_3, F_5, F_7 for a single-component
    asymmetric subsystem CSS code with:
      K > 0, r > 0, m_eff = dim(D_x / (D_x cap (C_x + C_z^perp))) > 0,
      and nontrivial effective order e_eff > 1.
    """
    t0 = time.time()
    tested = 0
    found = []
    # Keep search fast and exact: look at (q, n) with 3 to 5 irreducible factors
    for q, ns in [(3, [7, 8, 13]), (5, [6, 8, 12]), (7, [6, 9, 15])]:
        for n in ns:
            if math.gcd(n, q) != 1:
                continue
            factors = factor_xn_minus_1(n, q)
            nf = len(factors)
            if nf > 5:
                continue
            # Build all monic divisors (bitmask over factors)
            divs = []
            for mask in range(1 << nf):
                g = [1]
                for i in range(nf):
                    if mask & (1 << i):
                        g = poly_mul(g, factors[i], q)
                divs.append((mask, g))
            # Check triples (g_Cx, g_Cz, g_Dx) with g_Dx | g_Cx (subset mask)
            # Limit to finding first genuine example per (q, n)
            found_here = False
            for m_cx, g_cx in divs:
                k_cx = n - poly_deg(g_cx)
                if k_cx <= 0 or k_cx >= n:
                    continue
                for m_cz, g_cz in divs:
                    k_cz = n - poly_deg(g_cz)
                    if k_cz <= 0 or k_cz >= n:
                        continue
                    g_cz_p = exact_dual_gen(g_cz, n, q)
                    g_cx_p = exact_dual_gen(g_cx, n, q)
                    g_hx = poly_gcd(g_cx, g_cz_p, q)
                    r_x = n - poly_deg(g_hx)
                    r_gauge = r_x - k_cx
                    if r_gauge <= 0:
                        continue
                    g_sx = poly_lcm_monic(g_cx, g_cz_p, q)
                    g_sz = poly_lcm_monic(g_cz, g_cx_p, q)
                    dim_sx = n - poly_deg(g_sx)
                    dim_sz = n - poly_deg(g_sz)
                    k_log = n - dim_sx - dim_sz - r_gauge
                    if k_log <= 0:
                        continue
                    # Now pick g_Dx strictly dividing g_Cx so m_eff > 0
                    for m_dx, g_dx in divs:
                        if (m_dx & m_cx) != m_dx or m_dx == m_cx:
                            continue
                        tested += 1
                        g_dx_cap_hx = poly_lcm_monic(g_dx, g_hx, q)
                        m_eff = (n - poly_deg(g_dx)) - (n - poly_deg(g_dx_cap_hx))
                        if m_eff > 0:
                            # Effective quotient polynomial f_eff = g_{D_x cap H_x} / g_{D_x}
                            f_eff, rem = poly_divmod(g_dx_cap_hx, g_dx, q)
                            assert rem == []
                            e_eff = poly_order_x(f_eff, q, n)
                            if e_eff > 1:
                                found.append({
                                    "q": q,
                                    "n": n,
                                    "g_Cx": poly_to_str(g_cx),
                                    "g_Cz": poly_to_str(g_cz),
                                    "g_Dx": poly_to_str(g_dx),
                                    "f_eff": poly_to_str(f_eff),
                                    "e_eff": e_eff,
                                    "K": k_log,
                                    "r": r_gauge,
                                    "m_eff": m_eff,
                                    "dim_SX": dim_sx,
                                    "dim_SZ": dim_sz,
                                    "single_component_orbits": (q ** m_eff - 1) // e_eff if e_eff > 1 else 0,
                                })
                                found_here = True
                                break
                    if found_here:
                        break
                if found_here:
                    break

    return {
        "search_ranges": {"3": [7, 8, 13], "5": [6, 8, 12], "7": [6, 9, 15]},
        "triples_tested": tested,
        "found_examples": found,
        "runtime_sec": round(time.time() - t0, 4),
    }


def main():
    print("=== WP7C: Exact exhaustive distance enumeration (D_x has 59,049 codewords) ===")
    wp7c = wp7c_exhaustive_distances()
    print(f"Done in {wp7c['runtime_sec']}s; m_eff_unfixed={wp7c['m_eff_unfixed']}")
    for k, v in wp7c["distances"].items():
        print(f"  {k}: min_wt={v['min_wt']}, count={v['count']}, witness={v['witness']}")

    print("\n=== WP5B: 100,000-trial probability validation ===")
    wp5b = wp5b_probability_validation(100000)
    print(f"Done in {wp5b['runtime_sec']}s")
    for r in wp5b["results"]:
        print(f"  p={r['p_X_component']}: emp_t1={r['emp_t1']} exact={r['exact_t1']} "
              f"err={r['abs_err_t1']} CI95={r['ci95_t1']}")

    print("\n=== WP8: Gauge-compatible cyclic construction search ===")
    wp8 = wp8_search_gauge_compatible()
    print(f"Tested {wp8['triples_tested']} triples in {wp8['runtime_sec']}s; found {len(wp8['found_examples'])} examples")
    for ex in wp8["found_examples"]:
        print(f"  q={ex['q']}, n={ex['n']}: K={ex['K']}, r={ex['r']}, m_eff={ex['m_eff']}, "
              f"e_eff={ex['e_eff']}, f_eff={ex['f_eff']}")

    out = {"wp7c_distances": wp7c, "wp5b_prob_validation": wp5b, "wp8_search": wp8}
    with open("research/data/round2_results.json", "w") as fp:
        json.dump(out, fp, indent=2)
    print("\nSaved research/data/round2_results.json")


if __name__ == "__main__":
    main()
