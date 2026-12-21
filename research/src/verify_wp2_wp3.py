"""
verify_wp2_wp3.py -- Computational verification of WP2 (sharp degree bounds)
and WP3 (exact branch enumeration formula B(q,n) = 5^s - 3^s, generating functions,
and threshold distributions).
"""

from __future__ import annotations
import json
import math
import time
from collections import Counter
from typing import Dict, List, Tuple

from gf_poly import (
    cyclotomic_cosets,
    factor_xn_minus_1,
    neg_one_in_subgroup,
    poly_deg,
    poly_mul,
    poly_order_x,
    split_reciprocal_pairs,
)


def exact_branch_count_formula(q: int, n: int) -> Tuple[int, int, int]:
    """
    Return (B, s, num_self_recip) using the closed-form theorem B(q,n) = 5^s - 3^s.
    Requires only the q-cyclotomic cosets modulo n (no polynomial factorization!).
    """
    cosets = cyclotomic_cosets(n, q)
    coset_set = set(cosets)
    num_sr = 0
    num_nsr_total = 0
    for c in cosets:
        neg_c = tuple(sorted((-x) % n for x in c))
        if neg_c == c:
            num_sr += 1
        else:
            num_nsr_total += 1
    assert num_nsr_total % 2 == 0
    s = num_nsr_total // 2
    return (5 ** s - 3 ** s), s, num_sr


def self_recip_degree_sum(e: int, q: int) -> int:
    """Sum of degrees of all self-reciprocal irreducible factors of x^e - 1 over F_q."""
    total = 0
    for c in cyclotomic_cosets(e, q):
        neg_c = tuple(sorted((-x) % e for x in c))
        if neg_c == c:
            total += len(c)
    return total


def census_and_wp2_check(primes: List[int], max_n: int) -> Dict:
    """
    Run WP2 sharp bound checks and WP3 exact enumeration validation.
    For small s (<= 6), also enumerate every branch by its pair choices to
    verify 2*deg(f) + 1 <= e (odd e), 2*deg(f) + 2 <= e (even e), and the
    exact self-reciprocal bound 2*deg(f) + S_sr(e, q) <= e.
    """
    t0 = time.time()
    total_pairs = 0
    usable_pairs = 0
    total_branches = 0
    all_satisfy_wp2_odd = True
    all_satisfy_wp2_even = True
    all_satisfy_sr_bound = True
    equality_odd_cases = []
    equality_even_cases = []
    equality_sr_cases = []
    per_q = {}

    for q in primes:
        q_pairs = 0
        q_usable = 0
        q_branches = 0
        for n in range(2, max_n + 1):
            if math.gcd(n, q) != 1:
                continue
            total_pairs += 1
            q_pairs += 1
            B, s, num_sr = exact_branch_count_formula(q, n)
            nogo = neg_one_in_subgroup(q, n)
            assert (B == 0) == nogo, f"Mismatch at (q={q}, n={n})"
            if B == 0:
                continue
            usable_pairs += 1
            q_usable += 1
            total_branches += B
            q_branches += B

            # Exhaustive pair-level check for all (q,n) with B <= 20000
            if B <= 20000:
                cosets = cyclotomic_cosets(n, q)
                pairs = []
                seen = set()
                for c in cosets:
                    if c in seen:
                        continue
                    neg_c = tuple(sorted((-x) % n for x in c))
                    if neg_c != c:
                        d = len(c)
                        # order of x mod irreducible factor corresponding to c
                        ord_c = n // math.gcd(n, c[0])
                        pairs.append((d, ord_c))
                        seen.add(c)
                        seen.add(neg_c)
                assert len(pairs) == s

                # Enumerate 5^s assignments using base-5 digits:
                # 0: neither; 1: p in C only (in f); 2: p* in C only (in f);
                # 3: p in C and D; 4: p* in C and D.
                count_enum = 0
                for code in range(5 ** s):
                    x = code
                    has_f = False
                    deg_f = 0
                    e_f = 1
                    for j in range(s):
                        digit = x % 5
                        x //= 5
                        if digit in (1, 2):
                            has_f = True
                            deg_f += pairs[j][0]
                            e_f = math.lcm(e_f, pairs[j][1])
                    if not has_f:
                        continue
                    count_enum += 1

                    # WP2 checks
                    if e_f % 2 == 1:
                        if 2 * deg_f + 1 > e_f:
                            all_satisfy_wp2_odd = False
                        if 2 * deg_f + 1 == e_f and len(equality_odd_cases) < 15:
                            equality_odd_cases.append({"q": q, "n": n, "e": e_f, "deg_f": deg_f})
                    else:
                        if 2 * deg_f + 2 > e_f:
                            all_satisfy_wp2_even = False
                        if 2 * deg_f + 2 == e_f and len(equality_even_cases) < 15:
                            equality_even_cases.append({"q": q, "n": n, "e": e_f, "deg_f": deg_f})

                    s_sr = self_recip_degree_sum(e_f, q)
                    if 2 * deg_f + s_sr > e_f:
                        all_satisfy_sr_bound = False
                    if 2 * deg_f + s_sr == e_f and len(equality_sr_cases) < 15:
                        equality_sr_cases.append({"q": q, "n": n, "e": e_f, "deg_f": deg_f, "S_sr": s_sr})

                assert count_enum == B, f"Enum count {count_enum} != {B} at ({q},{n})"

        per_q[str(q)] = {
            "pairs": q_pairs,
            "usable_pairs": q_usable,
            "branches": q_branches,
        }

    runtime = time.time() - t0
    return {
        "primes": primes,
        "max_n": max_n,
        "total_pairs": total_pairs,
        "usable_pairs": usable_pairs,
        "total_branches": total_branches,
        "all_satisfy_wp2_odd": all_satisfy_wp2_odd,
        "all_satisfy_wp2_even": all_satisfy_wp2_even,
        "all_satisfy_sr_bound": all_satisfy_sr_bound,
        "equality_odd_sample": equality_odd_cases,
        "equality_even_sample": equality_even_cases,
        "equality_sr_sample": equality_sr_cases,
        "per_q": per_q,
        "runtime_sec": round(runtime, 4),
    }


def generating_function_table(q: int, n: int) -> Dict:
    """
    Compute the exact generating function coefficients of branches by (deg_C, deg_D, deg_f)
    using dynamic programming over the s non-self-reciprocal pairs (NO 5^s enumeration!).
    Factor for pair j of degree d:
        P_j(u, v) = 1 + 2*u^d + 2*u^d*v^d
    where u tracks deg(g_C) and v tracks deg(g_D).
    Then deg(f) = deg(g_C) - deg(g_D).
    Subtracting the trivial C = D term (1 + 2*u^d*v^d) gives proper branches.
    Complexity: O(s * n^2).
    """
    cosets = cyclotomic_cosets(n, q)
    pair_degs = []
    seen = set()
    for c in cosets:
        if c in seen:
            continue
        neg_c = tuple(sorted((-x) % n for x in c))
        if neg_c != c:
            pair_degs.append(len(c))
            seen.add(c)
            seen.add(neg_c)

    dp: Dict[Tuple[int, int], int] = {(0, 0): 1}
    for d in pair_degs:
        new_dp: Dict[Tuple[int, int], int] = {}
        for (c_deg, d_deg), cnt in dp.items():
            # choice 0: neither
            key = (c_deg, d_deg)
            new_dp[key] = new_dp.get(key, 0) + cnt
            # choice 1,2: in C only (2 choices)
            key = (c_deg + d, d_deg)
            new_dp[key] = new_dp.get(key, 0) + 2 * cnt
            # choice 3,4: in C and D (2 choices)
            key = (c_deg + d, d_deg + d)
            new_dp[key] = new_dp.get(key, 0) + 2 * cnt
        dp = new_dp

    # Filter to proper branches: c_deg > d_deg
    deg_f_dist: Counter = Counter()
    total_proper = 0
    for (c_deg, d_deg), cnt in dp.items():
        if c_deg > d_deg:
            deg_f_dist[c_deg - d_deg] += cnt
            total_proper += cnt

    s = len(pair_degs)
    assert total_proper == 5 ** s - 3 ** s
    return {
        "q": q,
        "n": n,
        "s": s,
        "B_q_n": total_proper,
        "deg_f_distribution": dict(sorted(deg_f_dist.items())),
    }


def main():
    # 1. Exact reproduction of the baseline 20,724 branches (q in {3,5,7,11,13}, n <= 20)
    res_baseline = census_and_wp2_check([3, 5, 7, 11, 13], 20)
    print(f"Baseline census (q<=13, n<=20): {res_baseline['total_branches']} branches "
          f"in {res_baseline['runtime_sec']}s")
    assert res_baseline["total_branches"] == 20724
    assert res_baseline["all_satisfy_wp2_odd"]
    assert res_baseline["all_satisfy_wp2_even"]
    assert res_baseline["all_satisfy_sr_bound"]

    # 2. Larger parameter range via closed-form formula (q<=23, n<=60)
    t1 = time.time()
    large_summary = []
    for q in [3, 5, 7, 11, 13, 17, 19, 23]:
        for n in [30, 40, 50, 60]:
            if math.gcd(n, q) != 1:
                continue
            B, s, num_sr = exact_branch_count_formula(q, n)
            if B > 0:
                gf = generating_function_table(q, n)
                large_summary.append({
                    "q": q, "n": n, "s": s, "num_sr": num_sr,
                    "B_str": str(B), "max_deg_f": max(gf["deg_f_distribution"].keys()),
                })
    t_large = round(time.time() - t1, 4)
    print(f"Large DP enumeration (q<=23, n in {{30,40,50,60}}): {len(large_summary)} usable cases in {t_large}s")

    # 3. Generating function for flagship (3, 13)
    gf_3_13 = generating_function_table(3, 13)
    print(f"GF (q=3, n=13): {gf_3_13}")

    out = {
        "baseline_verification": res_baseline,
        "large_range_dp": large_summary,
        "gf_3_13": gf_3_13,
        "large_range_runtime_sec": t_large,
    }
    with open("research/data/wp2_wp3_results.json", "w") as fp:
        json.dump(out, fp, indent=2)
    print("Saved research/data/wp2_wp3_results.json")


if __name__ == "__main__":
    main()
