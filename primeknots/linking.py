"""Primes as knots, pairs of primes as two-component links: mod-2 linking numbers.

In arithmetic topology (Mazur, Morishita) Spec Z plays the role of the 3-sphere and a prime p
plays the role of a knot.  For distinct odd primes p, q the mod-2 linking number is read off
from a Legendre symbol:

    (-1)^lk2(p, q) = (p* / q),        p* = (-1)^((p-1)/2) p,

so lk2(p, q) = 1 ("linked") exactly when p* is not a square modulo q.  By quadratic
reciprocity (p*/q) = (q/p), and for p, q = 1 (mod 4) the definition is symmetric,
lk2(p, q) = lk2(q, p): quadratic reciprocity is the symmetry of the linking number.  When
p = q = 3 (mod 4) the two values differ, which is why the dictionary is usually restricted
to primes p = 1 (mod 4).
"""
from __future__ import annotations

from typing import Dict, List, Sequence, Tuple

import numpy as np

from .arithmetic import is_prime, legendre, p_star, primes_up_to


def _check_odd_primes(*ps: int) -> None:
    for p in ps:
        if p == 2 or not is_prime(p):
            raise ValueError(f"{p} is not an odd prime")
    if len(set(ps)) != len(ps):
        raise ValueError("the primes must be distinct")


def lk2(p: int, q: int) -> int:
    """Mod-2 linking number of the 'knots' p and q: 0 or 1."""
    _check_odd_primes(p, q)
    return 0 if legendre(p_star(p), q) == 1 else 1


def linked(p: int, q: int) -> bool:
    return lk2(p, q) == 1


def reciprocity_defect(p: int, q: int) -> int:
    """lk2(p,q) - lk2(q,p) mod 2.  It is 1 exactly when p = q = 3 (mod 4)."""
    return (lk2(p, q) + lk2(q, p)) % 2


def linking_matrix(primes: Sequence[int]) -> np.ndarray:
    """Matrix L[i, j] = lk2(p_i, p_j) (zero diagonal)."""
    _check_odd_primes(*primes)
    n = len(primes)
    L = np.zeros((n, n), dtype=int)
    for i in range(n):
        for j in range(n):
            if i != j:
                L[i, j] = lk2(primes[i], primes[j])
    return L


def is_pairwise_unlinked(primes: Sequence[int]) -> bool:
    L = linking_matrix(primes)
    return not L.any()


def linking_statistics(p: int, X: int) -> Dict[str, float]:
    """How the knot p links with the primes q <= X (q odd, q != p).

    Returns the number of linked and unlinked partners and the signed sum
    S_p(X) = sum_{q <= X} (-1)^lk2(p,q), which is the prime sum of the quadratic character
    (p*/.).  By Dirichlet/Chebotarev S_p(X) = o(pi(X)); the generalized Riemann hypothesis
    for L(s, (p*/.)) gives |S_p(X)| = O(sqrt(X) log(pX)).
    """
    linked_count = unlinked_count = 0
    for q in primes_up_to(X):
        if q in (2, p):
            continue
        if lk2(p, q):
            linked_count += 1
        else:
            unlinked_count += 1
    total = linked_count + unlinked_count
    return {
        "p": p,
        "X": X,
        "linked": linked_count,
        "unlinked": unlinked_count,
        "fraction_linked": linked_count / total if total else float("nan"),
        "S": unlinked_count - linked_count,
        "S_over_sqrtX": (unlinked_count - linked_count) / X ** 0.5,
    }


def linked_pairs(primes: Sequence[int]) -> List[Tuple[int, int]]:
    """All unordered pairs {p, q} from the list that are linked (p < q in list order)."""
    out = []
    for i, p in enumerate(primes):
        for q in primes[i + 1 :]:
            if lk2(p, q):
                out.append((p, q))
    return out
