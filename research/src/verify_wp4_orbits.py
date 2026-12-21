"""
verify_wp4_orbits.py -- Exact verification of WP4: Orbit-optimal synchronization
and classical message capacity under the simultaneous cyclic action on
V = prod_i F_q[x]/(f_i).

Includes:
  1. Möbius inversion formula for full-period orbits vs direct enumeration.
  2. Exhaustive construction and injectivity verification of 729 = 3^6
     orbit representatives for the flagship F_3, n=13, f(x)=2+2x+x^3,
     V = (F_27)^3 code (6 ternary symbols vs 4 in the baseline, full window 12).
  3. Explicit encoding/decoding round-trip verification.
"""

from __future__ import annotations
import json
import math
import time
from typing import Dict, List, Tuple

from gf_poly import (
    divisors,
    mobius,
    poly_deg,
    poly_gcd,
    poly_mod,
    poly_mul,
    poly_order_x,
    poly_to_str,
)


def max_full_period_orbits_mobius(fs: List[List[int]], q: int, bound_n: int) -> Tuple[int, int]:
    """
    Exact count of full-period orbits (period e_R = lcm(e_i)) via Möbius inversion:
      O_max = (1 / e_R) * sum_{d | e_R} mu(e_R / d) * prod_i q^{deg gcd(f_i, x^d - 1)}.
    Returns (e_R, O_max).
    """
    es = [poly_order_x(f, q, bound_n) for f in fs]
    e_R = 1
    for e in es:
        e_R = math.lcm(e_R, e)

    total = 0
    for d in divisors(e_R):
        mu = mobius(e_R // d)
        if mu == 0:
            continue
        # x^d - 1 mod f_i
        fix_count = 1
        for f in fs:
            xd_minus_1 = [(-1) % q] + [0] * (d - 1) + [1]
            g = poly_gcd(f, xd_minus_1, q)
            deg_g = max(0, poly_deg(g))
            fix_count *= q ** deg_g
        total += mu * fix_count

    assert total % e_R == 0, f"Divisibility failed: {total} mod {e_R}"
    return e_R, total // e_R


def int_to_poly_tuple(idx: int, degs: List[int], q: int) -> Tuple[Tuple[int, ...], ...]:
    """Bijection from [0, prod q^{d_i}) to fixed-length coefficient tuples."""
    out = []
    x = idx
    for d in degs:
        coeffs = []
        for _ in range(d):
            coeffs.append(x % q)
            x //= q
        out.append(tuple(coeffs))
    return tuple(out)


def shift_poly_vec(coeffs: Tuple[int, ...], f: List[int], q: int) -> Tuple[int, ...]:
    """Multiply polynomial (given as fixed-length tuple of deg < deg(f)) by x mod f."""
    d = poly_deg(f)
    # x * coeffs
    p_list = [0] + list(coeffs)
    rem = poly_mod(p_list, f, q)
    # pad to length d
    rem = rem + [0] * (d - len(rem))
    return tuple(rem)


def verify_flagship_f3_n13() -> Dict:
    """
    Flagship test example:
      q = 3, n = 13, f(x) = 2 + 2x + x^3 (irreducible, ord_x(f) = 13).
      V = (F_27)^3, |V| = 19,683.
      Exact full-period orbits = (19683 - 1) / 13 = 1,514.
      Since 3^6 = 729 <= 1514 < 2187 = 3^7, 6 ternary symbols fit with FULL 12-cell window!
    """
    t0 = time.time()
    q = 3
    n = 13
    f = [2, 2, 0, 1]  # 2 + 2x + x^3
    fs = [f, f, f]
    degs = [3, 3, 3]

    e_R, o_max_mobius = max_full_period_orbits_mobius(fs, q, n)
    assert e_R == 13
    assert o_max_mobius == 1514

    # Direct orbit enumeration over all 19,683 elements of V
    visited = set()
    canonical_reps = []
    orbit_sizes = {}

    total_space = 27 ** 3
    for idx in range(total_space):
        v = int_to_poly_tuple(idx, degs, q)
        if v in visited:
            continue
        orbit = []
        cur = v
        while cur not in visited:
            visited.add(cur)
            orbit.append(cur)
            cur = tuple(shift_poly_vec(cur[i], fs[i], q) for i in range(3))
        sz = len(orbit)
        orbit_sizes[sz] = orbit_sizes.get(sz, 0) + 1
        if sz == e_R:
            canonical_reps.append(min(orbit))

    assert len(canonical_reps) == 1514
    assert orbit_sizes == {1: 1, 13: 1514}

    # Select first 729 = 3^6 canonical representatives for 6 ternary message symbols
    reps_729 = canonical_reps[:729]

    # Exhaustive injectivity check of (alpha, m) -> x^alpha * rep[m]
    seen_syndromes: Dict[Tuple[Tuple[int, ...], ...], Tuple[int, int]] = {}
    for m, rep in enumerate(reps_729):
        cur = rep
        for alpha in range(e_R):
            assert cur not in seen_syndromes, f"Collision at (alpha={alpha}, m={m})"
            seen_syndromes[cur] = (alpha, m)
            cur = tuple(shift_poly_vec(cur[i], fs[i], q) for i in range(3))

    assert len(seen_syndromes) == 13 * 729

    # Decoding round-trip check
    for m in [0, 1, 42, 365, 728]:
        for alpha in [0, 1, 6, 12]:
            cur = reps_729[m]
            for _ in range(alpha):
                cur = tuple(shift_poly_vec(cur[i], fs[i], q) for i in range(3))
            dec_alpha, dec_m = seen_syndromes[cur]
            assert (dec_alpha, dec_m) == (alpha, m)

    runtime = round(time.time() - t0, 4)
    return {
        "q": q,
        "n": n,
        "f": poly_to_str(f),
        "V_size": total_space,
        "e_R": e_R,
        "full_window": e_R - 1,
        "orbit_size_distribution": {str(k): v for k, v in sorted(orbit_sizes.items())},
        "O_max_mobius": o_max_mobius,
        "O_max_direct": len(canonical_reps),
        "baseline_M_at_full_window": 4,
        "orbit_optimal_M_at_full_window": 6,
        "num_selected_messages": len(reps_729),
        "total_distinct_syndromes_verified": len(seen_syndromes),
        "sample_representatives_first_5": [list(list(c) for c in r) for r in reps_729[:5]],
        "runtime_sec": runtime,
    }


def verify_additional_examples() -> List[Dict]:
    """Verify Möbius inversion on smaller cases with mixed/different component periods."""
    cases = [
        # (q, n, list of f polynomials)
        (5, 8, [[2, 0, 1]]),                     # x^2 + 2, ord = 8
        (5, 8, [[2, 0, 1], [3, 1]]),             # orders (8, 4) -> lcm 8
        (7, 6, [[4, 1], [5, 1]]),                # orders (3, 6) -> lcm 6
        (11, 5, [[7, 1], [7, 1]]),               # orders (5, 5) -> lcm 5
        (3, 13, [[2, 2, 0, 1]]),                 # single component: (27 - 1)/13 = 2
        (3, 13, [[2, 2, 0, 1], [2, 2, 0, 1]]),   # two components: (27^2 - 1)/13 = 56
    ]
    results = []
    for q, n, fs in cases:
        e_R, o_max_mob = max_full_period_orbits_mobius(fs, q, n)
        degs = [poly_deg(f) for f in fs]
        total_v = q ** sum(degs)
        # Direct verification if |V| <= 5000
        direct_ok = None
        if total_v <= 5000:
            visited = set()
            full_orbits = 0
            for idx in range(total_v):
                v = int_to_poly_tuple(idx, degs, q)
                if v in visited:
                    continue
                orbit_len = 0
                cur = v
                while cur not in visited:
                    visited.add(cur)
                    orbit_len += 1
                    cur = tuple(shift_poly_vec(cur[i], fs[i], q) for i in range(len(fs)))
                if orbit_len == e_R:
                    full_orbits += 1
            assert full_orbits == o_max_mob, f"Mismatch: {full_orbits} != {o_max_mob}"
            direct_ok = True
        results.append({
            "q": q,
            "n": n,
            "fs": [poly_to_str(f) for f in fs],
            "e_R": e_R,
            "V_size": total_v,
            "O_max_mobius": o_max_mob,
            "floor_log_q_O_max": int(math.log(o_max_mob, q)) if o_max_mob > 0 else 0,
            "direct_verified": direct_ok,
        })
    return results


def main():
    flagship = verify_flagship_f3_n13()
    print(f"Flagship (F_3, n=13, V=(F_27)^3): O_max={flagship['O_max_direct']}, "
          f"M={flagship['orbit_optimal_M_at_full_window']} ternary symbols "
          f"(up from {flagship['baseline_M_at_full_window']}!), "
          f"exhaustively verified {flagship['total_distinct_syndromes_verified']} syndromes "
          f"in {flagship['runtime_sec']}s")

    extras = verify_additional_examples()
    for ex in extras:
        print(f"  q={ex['q']}, n={ex['n']}, e_R={ex['e_R']}, |V|={ex['V_size']}, "
              f"O_max={ex['O_max_mobius']}, M_opt={ex['floor_log_q_O_max']}, direct={ex['direct_verified']}")

    out = {"flagship_f3_n13": flagship, "additional_examples": extras}
    with open("research/data/wp4_orbit_results.json", "w") as fp:
        json.dump(out, fp, indent=2)
    print("Saved research/data/wp4_orbit_results.json")


if __name__ == "__main__":
    main()
