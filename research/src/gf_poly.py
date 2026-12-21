"""
gf_poly.py -- Exact finite-field and polynomial arithmetic over F_p (p prime).

Representations:
  - Field elements: ints in [0, p-1].
  - Polynomials: lists [a0, a1, ..., ad] of ints in [0, p-1] (low degree first),
    with no trailing zeros; the zero polynomial is [].
"""

from __future__ import annotations
import math
import random
from typing import Dict, List, Tuple


def is_prime(n: int) -> bool:
    if n < 2:
        return False
    if n in (2, 3):
        return True
    if n % 2 == 0 or n % 3 == 0:
        return False
    i = 5
    while i * i <= n:
        if n % i == 0 or n % (i + 2) == 0:
            return False
        i += 6
    return True


def prime_factors(n: int) -> Dict[int, int]:
    """Prime factorization of positive integer n."""
    factors: Dict[int, int] = {}
    d = 2
    while d * d <= n:
        while n % d == 0:
            factors[d] = factors.get(d, 0) + 1
            n //= d
        d += 1 if d == 2 else 2
    if n > 1:
        factors[n] = factors.get(n, 0) + 1
    return factors


def divisors(n: int) -> List[int]:
    """Sorted positive divisors of n."""
    pf = prime_factors(n)
    divs = [1]
    for p, e in pf.items():
        new_divs = []
        pe = 1
        for _ in range(e + 1):
            for d in divs:
                new_divs.append(d * pe)
            pe *= p
        divs = new_divs
    return sorted(divs)


def mobius(n: int) -> int:
    if n == 1:
        return 1
    pf = prime_factors(n)
    for e in pf.values():
        if e > 1:
            return 0
    return -1 if len(pf) % 2 == 1 else 1


def euler_phi(n: int) -> int:
    result = n
    for p in prime_factors(n):
        result = result // p * (p - 1)
    return result


def poly_trim(a: List[int], p: int) -> List[int]:
    res = [c % p for c in a]
    while res and res[-1] == 0:
        res.pop()
    return res


def poly_deg(a: List[int]) -> int:
    return len(a) - 1


def poly_is_zero(a: List[int]) -> bool:
    return len(a) == 0


def poly_one() -> List[int]:
    return [1]


def poly_x() -> List[int]:
    return [0, 1]


def poly_add(a: List[int], b: List[int], p: int) -> List[int]:
    n = max(len(a), len(b))
    res = [0] * n
    for i in range(n):
        ai = a[i] if i < len(a) else 0
        bi = b[i] if i < len(b) else 0
        res[i] = (ai + bi) % p
    return poly_trim(res, p)


def poly_sub(a: List[int], b: List[int], p: int) -> List[int]:
    n = max(len(a), len(b))
    res = [0] * n
    for i in range(n):
        ai = a[i] if i < len(a) else 0
        bi = b[i] if i < len(b) else 0
        res[i] = (ai - bi) % p
    return poly_trim(res, p)


def poly_mul(a: List[int], b: List[int], p: int) -> List[int]:
    if not a or not b:
        return []
    res = [0] * (len(a) + len(b) - 1)
    for i, ai in enumerate(a):
        if ai == 0:
            continue
        for j, bj in enumerate(b):
            res[i + j] = (res[i + j] + ai * bj) % p
    return poly_trim(res, p)


def poly_scalar_mul(a: List[int], c: int, p: int) -> List[int]:
    c %= p
    if c == 0 or not a:
        return []
    return [(ai * c) % p for ai in a]


def poly_monic(a: List[int], p: int) -> List[int]:
    a = poly_trim(a, p)
    if not a:
        return []
    inv = pow(a[-1], p - 2, p)
    return [(c * inv) % p for c in a]


def poly_divmod(a: List[int], b: List[int], p: int) -> Tuple[List[int], List[int]]:
    a = poly_trim(a, p)
    b = poly_trim(b, p)
    if not b:
        raise ZeroDivisionError("polynomial division by zero")
    db = len(b) - 1
    inv_lead = pow(b[-1], p - 2, p)
    rem = list(a)
    if len(rem) - 1 < db:
        return [], rem
    q = [0] * (len(rem) - db)
    while rem and len(rem) - 1 >= db:
        shift = len(rem) - 1 - db
        coef = (rem[-1] * inv_lead) % p
        q[shift] = coef
        for i in range(db + 1):
            rem[shift + i] = (rem[shift + i] - coef * b[i]) % p
        while rem and rem[-1] == 0:
            rem.pop()
    return poly_trim(q, p), poly_trim(rem, p)


def poly_mod(a: List[int], b: List[int], p: int) -> List[int]:
    return poly_divmod(a, b, p)[1]


def poly_gcd(a: List[int], b: List[int], p: int) -> List[int]:
    a = poly_trim(a, p)
    b = poly_trim(b, p)
    while b:
        a, b = b, poly_mod(a, b, p)
    return poly_monic(a, p)


def poly_powmod(base: List[int], exp: int, mod: List[int], p: int) -> List[int]:
    res = [1]
    b = poly_mod(base, mod, p)
    e = exp
    while e > 0:
        if e & 1:
            res = poly_mod(poly_mul(res, b, p), mod, p)
        b = poly_mod(poly_mul(b, b, p), mod, p)
        e >>= 1
    return res


def poly_reciprocal(a: List[int], p: int) -> List[int]:
    """Monic reciprocal of polynomial a (assuming a(0) != 0)."""
    a = poly_trim(a, p)
    if not a:
        return []
    return poly_monic(list(reversed(a)), p)


def is_self_reciprocal(a: List[int], p: int) -> bool:
    am = poly_monic(a, p)
    return am == poly_reciprocal(am, p)


def poly_derivative(a: List[int], p: int) -> List[int]:
    if len(a) <= 1:
        return []
    return poly_trim([(i * a[i]) % p for i in range(1, len(a))], p)


def distinct_degree_factor(f: List[int], p: int) -> List[Tuple[List[int], int]]:
    """Distinct-degree factorization of a squarefree monic polynomial f over F_p."""
    f = poly_monic(f, p)
    h = [0, 1]  # x
    d = 1
    out: List[Tuple[List[int], int]] = []
    while poly_deg(f) >= 2 * d:
        h = poly_powmod(h, p, f, p)
        g = poly_gcd(poly_sub(h, [0, 1], p), f, p)
        if poly_deg(g) > 0:
            out.append((g, d))
            f, _ = poly_divmod(f, g, p)
            h = poly_mod(h, f, p)
        d += 1
    if poly_deg(f) > 0:
        out.append((poly_monic(f, p), poly_deg(f)))
    return out


def equal_degree_factor(f: List[int], d: int, p: int, rng: random.Random) -> List[List[int]]:
    """Cantor-Zassenhaus equal-degree factorization for odd prime p."""
    f = poly_monic(f, p)
    if poly_deg(f) == d:
        return [f]
    if poly_deg(f) == 0:
        return []
    exp = (pow(p, d) - 1) // 2
    while True:
        # random monic or nonzero polynomial of degree < deg(f)
        a = [rng.randrange(p) for _ in range(poly_deg(f))]
        a = poly_trim(a, p)
        if poly_deg(a) <= 0:
            continue
        g = poly_gcd(a, f, p)
        if 0 < poly_deg(g) < poly_deg(f):
            q, _ = poly_divmod(f, g, p)
            return equal_degree_factor(g, d, p, rng) + equal_degree_factor(q, d, p, rng)
        b = poly_sub(poly_powmod(a, exp, f, p), [1], p)
        g = poly_gcd(b, f, p)
        if 0 < poly_deg(g) < poly_deg(f):
            q, _ = poly_divmod(f, g, p)
            return equal_degree_factor(g, d, p, rng) + equal_degree_factor(q, d, p, rng)


def factor_xn_minus_1(n: int, p: int) -> List[List[int]]:
    """Return sorted list of monic irreducible factors of x^n - 1 over F_p (gcd(n,p)=1)."""
    if math.gcd(n, p) != 1:
        raise ValueError(f"gcd({n}, {p}) != 1")
    f = [(-1) % p] + [0] * (n - 1) + [1]
    rng = random.Random(123456789)
    factors: List[List[int]] = []
    for gd, d in distinct_degree_factor(f, p):
        factors.extend(equal_degree_factor(gd, d, p, rng))
    factors.sort(key=lambda poly: (poly_deg(poly), poly))
    return factors


def split_reciprocal_pairs(factors: List[List[int]], p: int) -> Tuple[List[List[int]], List[Tuple[List[int], List[int]]]]:
    """
    Partition monic irreducible factors of x^n - 1 into:
      - self_recip: list of self-reciprocal irreducible factors
      - pairs: list of unordered pairs (f, f*) of distinct non-self-reciprocal factors
    """
    used = set()
    self_recip: List[List[int]] = []
    pairs: List[Tuple[List[int], List[int]]] = []
    idx_map = {tuple(f): i for i, f in enumerate(factors)}
    for i, f in enumerate(factors):
        if i in used:
            continue
        fr = poly_reciprocal(f, p)
        j = idx_map[tuple(fr)]
        if i == j:
            self_recip.append(f)
            used.add(i)
        else:
            pairs.append((f, fr))
            used.add(i)
            used.add(j)
    return self_recip, pairs


def poly_order_x(f: List[int], p: int, bound_n: int | None = None) -> int:
    """Multiplicative order of x modulo f in F_p[x]/(f). Assumes f(0) != 0 and f | x^bound_n - 1."""
    f = poly_monic(f, p)
    if poly_deg(f) <= 0:
        return 1
    if bound_n is not None:
        order = bound_n
        for pr in prime_factors(order):
            while order % pr == 0 and poly_powmod([0, 1], order // pr, f, p) == [1]:
                order //= pr
        return order
    # Fallback: direct multiplication (only for small orders)
    cur = poly_mod([0, 1], f, p)
    k = 1
    while cur != [1]:
        cur = poly_mod(poly_mul(cur, [0, 1], p), f, p)
        k += 1
        if k > p ** poly_deg(f):
            raise RuntimeError("order search exceeded field size")
    return k


def cyclotomic_cosets(n: int, q: int) -> List[Tuple[int, ...]]:
    """Return q-cyclotomic cosets modulo n."""
    seen = set()
    cosets = []
    for a in range(n):
        if a in seen:
            continue
        c = []
        x = a
        while x not in seen:
            seen.add(x)
            c.append(x)
            x = (x * q) % n
        cosets.append(tuple(sorted(c)))
    return cosets


def neg_one_in_subgroup(q: int, n: int) -> bool:
    """Return True iff -1 in <q> <= (Z/nZ)*."""
    if n <= 2:
        return True
    cur = 1
    for _ in range(n):
        if cur == n - 1:
            return True
        cur = (cur * q) % n
        if cur == 1:
            return False
    return False


def poly_to_str(a: List[int]) -> str:
    if not a:
        return "0"
    terms = []
    for i, c in enumerate(a):
        if c == 0:
            continue
        if i == 0:
            terms.append(f"{c}")
        elif i == 1:
            terms.append("x" if c == 1 else f"{c}x")
        else:
            terms.append(f"x^{i}" if c == 1 else f"{c}x^{i}")
    return " + ".join(terms) if terms else "0"
