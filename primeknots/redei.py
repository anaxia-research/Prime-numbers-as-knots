"""Triples of primes as three-component links: the Redei symbol and Borromean primes.

Let p1, p2, p3 be distinct primes, all = 1 (mod 4), pairwise "unlinked": (pi/pj) = 1.
Redei (1939) constructed a dihedral extension of degree 8,

    K = Q(sqrt(p1), sqrt(p2), sqrt(theta)),   theta = x + y sqrt(p1),

where (x, y, z) is an integer solution of x^2 - p1 y^2 - p2 z^2 = 0 with gcd(x, y, z) = 1,
y even and x - y = 1 (mod 4).  K/Q is Galois with group D4 and is ramified only at p1 and p2.
The Redei symbol is

    [p1, p2, p3] = +1  if p3 splits completely in K,   -1 otherwise.

Morishita interpreted it as the mod-2 Milnor triple linking number:
[p1, p2, p3] = (-1)^mu2(123).  A Borromean triple of primes is a pairwise unlinked triple
with [p1, p2, p3] = -1; the standard example is (13, 61, 937) (D. Vogel).  The symbol is
symmetric in its three arguments (Redei reciprocity; see P. Stevenhagen, arXiv:1806.06250).

Computation used here.  Since (p1/p3) = (p2/p3) = 1, p3 splits completely in Q(sqrt p1, sqrt p2),
so the Frobenius of p3 in K lies in the centre of D4, and it is trivial exactly when theta is a
square modulo a prime of Q(sqrt p1) above p3.  If s^2 = p1 (mod p3) and p3 does not divide z,
this is the Legendre symbol ((x + y s) / p3); the other root -s gives the same value because
(x + y s)(x - y s) = p2 z^2 is a square modulo p3 times (p2/p3) = 1.
"""
from __future__ import annotations

from functools import lru_cache
from itertools import combinations, product
from math import gcd, isqrt
from typing import Dict, Iterator, List, Optional, Tuple

from .arithmetic import is_prime, legendre, primes_1_mod_4, sqrt_mod


def _q(v, p1, p2):
    x, y, z = v
    return x * x - p1 * y * y - p2 * z * z


def _b(u, v, p1, p2):
    return u[0] * v[0] - p1 * u[1] * v[1] - p2 * u[2] * v[2]


def _primitive(v):
    g = gcd(gcd(abs(v[0]), abs(v[1])), abs(v[2]))
    return tuple(c // g for c in v) if g else v


def _first_solution(p1: int, p2: int) -> Tuple[int, int, int]:
    """A primitive solution of x^2 = p1 y^2 + p2 z^2 with y, z != 0.

    By Holzer's theorem a nontrivial solution exists with |y| <= sqrt(p2) and |z| <= sqrt(p1)
    whenever the conic has a rational point; the box search is exhaustive in that box.
    """
    for z in range(1, isqrt(p1) + 2):
        for y in range(1, isqrt(p2) + 2):
            n = p1 * y * y + p2 * z * z
            x = isqrt(n)
            if x * x == n:
                return _primitive((x, y, z))
    # fall back to a larger search (never needed when the hypotheses hold)
    for z in range(1, 50 * (isqrt(p1) + 2)):
        for y in range(1, 50 * (isqrt(p2) + 2)):
            n = p1 * y * y + p2 * z * z
            x = isqrt(n)
            if x * x == n:
                return _primitive((x, y, z))
    raise ValueError(f"no solution of x^2 = {p1} y^2 + {p2} z^2 found")


def conic_solutions(p1: int, p2: int, limit: int = 200) -> Iterator[Tuple[int, int, int]]:
    """Primitive solutions of x^2 - p1 y^2 - p2 z^2 = 0 with y even and x - y = 1 (mod 4).

    Starts from one rational point P and runs through the points of the conic cut out by the
    lines through P in the directions w in a box: R = Q(w) P - 2 B(P, w) w.
    """
    P = _first_solution(p1, p2)
    seen = set()
    candidates = [P]
    rng = range(-3, 4)
    for w in product(rng, rng, rng):
        if w == (0, 0, 0):
            continue
        qw = _q(w, p1, p2)
        if qw == 0:
            continue
        bpw = _b(P, w, p1, p2)
        R = tuple(qw * P[i] - 2 * bpw * w[i] for i in range(3))
        if R != (0, 0, 0):
            candidates.append(_primitive(R))
    count = 0
    for x, y, z in candidates:
        if y % 2:
            continue
        if y == 0 or z == 0:
            continue
        # x odd since y even, z odd (gcd 1); fix the sign of x so that x - y = 1 (mod 4)
        if (x - y) % 4 != 1:
            x = -x
        key = (x, y, z)
        if key in seen:
            continue
        seen.add(key)
        assert _q((x, y, z), p1, p2) == 0
        yield (x, y, z)
        count += 1
        if count >= limit:
            return


def redei_conditions(p1: int, p2: int, p3: int) -> None:
    ps = (p1, p2, p3)
    for p in ps:
        if not is_prime(p) or p % 4 != 1:
            raise ValueError(f"{p} must be a prime = 1 (mod 4)")
    if len(set(ps)) != 3:
        raise ValueError("the primes must be distinct")
    for a, b in ((p1, p2), (p1, p3), (p2, p3)):
        if legendre(a, b) != 1:
            raise ValueError(f"({a}/{b}) = -1: the primes are not pairwise unlinked")


@lru_cache(maxsize=4096)
def _cached_solutions(p1: int, p2: int) -> Tuple[Tuple[int, int, int], ...]:
    return tuple(conic_solutions(p1, p2, limit=40))


def redei_symbol(p1: int, p2: int, p3: int, solution: Optional[Tuple[int, int, int]] = None) -> int:
    """The Redei symbol [p1, p2, p3] in {+1, -1}."""
    redei_conditions(p1, p2, p3)
    sols = [solution] if solution is not None else _cached_solutions(p1, p2)
    for x, y, z in sols:
        if z % p3 == 0:
            continue
        s = sqrt_mod(p1, p3)
        value = legendre((x + y * s) % p3, p3)
        if value == 0:  # cannot happen when p3 does not divide z
            continue
        return value
    raise ValueError("no usable solution of the Redei conic was found")


def redei_quartic(p1: int, p2: int) -> Tuple[Tuple[int, int, int], List[int]]:
    """The solution (x, y, z) and the coefficients of t^4 - 2x t^2 + p2 z^2,
    the minimal polynomial of sqrt(theta); its splitting field is Redei's D4 field K."""
    x, y, z = next(conic_solutions(p1, p2))
    return (x, y, z), [1, 0, -2 * x, 0, p2 * z * z]


def milnor_mod2(p1: int, p2: int, p3: int) -> Dict[str, int]:
    """Mod-2 Milnor invariants of the 'link' {p1, p2, p3}: the pairwise linking numbers and,
    when these vanish, the triple invariant mu2(123) with (-1)^mu2(123) = [p1, p2, p3]."""
    from .linking import lk2

    out = {"mu(12)": lk2(p1, p2), "mu(13)": lk2(p1, p3), "mu(23)": lk2(p2, p3)}
    if out["mu(12)"] == out["mu(13)"] == out["mu(23)"] == 0 and all(p % 4 == 1 for p in (p1, p2, p3)):
        out["mu(123)"] = 0 if redei_symbol(p1, p2, p3) == 1 else 1
    return out


def is_borromean(p1: int, p2: int, p3: int) -> bool:
    try:
        return redei_symbol(p1, p2, p3) == -1
    except ValueError:
        return False


def borromean_triples(limit: int) -> Iterator[Tuple[int, int, int]]:
    """All Borromean triples p1 < p2 < p3 <= limit, in lexicographic order."""
    ps = primes_1_mod_4(limit)
    residue = {}
    for a, b in combinations(ps, 2):
        residue[(a, b)] = legendre(a, b) == 1
    for p1, p2, p3 in combinations(ps, 3):
        if residue[(p1, p2)] and residue[(p1, p3)] and residue[(p2, p3)]:
            if redei_symbol(p1, p2, p3) == -1:
                yield (p1, p2, p3)


def admissible_partners(p1: int, p2: int, X: int) -> Dict[str, int]:
    """For a pairwise unlinked pair (p1, p2), count the primes p3 <= X (p3 = 1 mod 4, unlinked
    with both) by their Redei symbol.  Chebotarev's theorem in K predicts equal densities;
    GRH for the Artin L-functions of K bounds the discrepancy by O(sqrt(X) log X)."""
    plus = minus = 0
    for p3 in primes_1_mod_4(X):
        if p3 in (p1, p2):
            continue
        if legendre(p1, p3) == 1 and legendre(p2, p3) == 1:
            if redei_symbol(p1, p2, p3) == 1:
                plus += 1
            else:
                minus += 1
    return {"plus": plus, "minus": minus, "discrepancy": plus - minus}
