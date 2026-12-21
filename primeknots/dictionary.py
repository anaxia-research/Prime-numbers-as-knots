"""The knots-and-primes dictionary of arithmetic topology (Mazur, Kapranov, Reznikov, Morishita).

Each row pairs a notion of 3-dimensional topology with its arithmetic counterpart, and says where
this package computes it.  The dictionary is an analogy: it organizes theorems on both sides that
have the same shape, but nobody has shown that primes literally are knots.
"""
from __future__ import annotations

from typing import List, Tuple

DICTIONARY: List[Tuple[str, str, str]] = [
    ("closed oriented 3-manifold M", "Spec O_k, the ring of integers of a number field k", ""),
    ("3-sphere S^3", "Spec Z (with the infinite prime it behaves like a compact 3-manifold)", ""),
    ("knot  S^1 -> M", "prime  Spec F_p -> Spec Z", "primes as polygons: geometry.prime_link"),
    ("link  K_1 u ... u K_r", "finite set of primes {p_1, ..., p_r}", "geometry.prime_link"),
    ("linking number lk(K, L)", "Legendre symbol (p*/q)  (mod-2 linking number)", "linking.lk2"),
    ("symmetry lk(K, L) = lk(L, K)", "quadratic reciprocity (for p, q = 1 mod 4)", "linking.reciprocity_defect"),
    ("Gauss linking integral (1833)", "Gauss's 'golden theorem' (1796), the same symmetry", "gauss.gauss_integral"),
    ("Milnor triple linking number mu(123)", "Redei triple symbol [p1, p2, p3]", "redei.redei_symbol"),
    ("Borromean rings", "Borromean primes, e.g. (13, 61, 937)", "redei.borromean_triples"),
    ("tubular neighbourhood of a knot", "p-adic integers Z_p", ""),
    ("boundary torus of the neighbourhood", "Spec Q_p", ""),
    ("knot group pi_1(S^3 - K)", "Galois group of the maximal extension of Q unramified outside p (and infinity)", ""),
    ("meridian", "monodromy (tame inertia generator)", ""),
    ("longitude", "Frobenius element", ""),
    ("first homology H_1(M)", "ideal class group", ""),
    ("infinite cyclic cover", "cyclotomic Z_p-extension", ""),
    ("Alexander polynomial", "Iwasawa polynomial", ""),
    ("covering branched along a link", "extension of number fields ramified at a set of primes", "redei: Redei's D4 field"),
]


def as_markdown() -> str:
    lines = ["| Topology | Arithmetic | In this package |", "|---|---|---|"]
    for top, ari, code in DICTIONARY:
        lines.append(f"| {top} | {ari} | {('`' + code + '`') if code else ''} |")
    return "\n".join(lines)


def show() -> None:
    w = max(len(r[0]) for r in DICTIONARY)
    for top, ari, _ in DICTIONARY:
        print(f"{top:<{w}}  <->  {ari}")
