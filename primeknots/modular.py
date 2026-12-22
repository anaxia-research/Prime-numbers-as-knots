"""The trefoil as the modular knot: Dedekind sums, the Rademacher function, and Ghys's
linking numbers of the modular flow.

The complement of the trefoil in the three-sphere is SL(2, R)/SL(2, Z), the space of
unimodular lattices in the plane (the cusp y^2 = x^3 is the level set of the discriminant
of the lattice, and the trefoil is its link).  Periodic orbits of the modular (geodesic)
flow are the conjugacy classes of hyperbolic matrices A in SL(2, Z), and Ghys proved that
the linking number of the orbit k_A with the trefoil is the Rademacher function R(A),
the same integer that governs the transformation law of log eta under A.  So the trefoil,
the Dedekind eta function, and therefore t = (eta(2 tau)/eta(tau))^24, are tied by one
integer-valued function on SL(2, Z).

    >>> from primeknots.modular import rademacher, trefoil_linking, word_count
    >>> A = ((2, 3), (3, 5))           # = R L R L ... a positive word with #R = #L
    >>> rademacher(A), trefoil_linking(A), word_count(A)
    (3, 0, 0)
"""
from __future__ import annotations

from fractions import Fraction
from typing import Tuple

Mat = Tuple[Tuple[int, int], Tuple[int, int]]


def sawtooth(x: Fraction) -> Fraction:
    """((x)) = x - floor(x) - 1/2, and 0 at integers."""
    if x.denominator == 1:
        return Fraction(0)
    return x - (x.numerator // x.denominator) - Fraction(1, 2)


def dedekind_sum(d: int, c: int) -> Fraction:
    """s(d, c) = sum_{k=1}^{c-1} ((k/c)) ((kd/c)), c > 0."""
    c = abs(c)
    return sum((sawtooth(Fraction(k, c)) * sawtooth(Fraction(k * d, c)) for k in range(1, c)), Fraction(0))


def rademacher(A: Mat) -> int:
    """Rademacher's function R(A) = (a + d)/c - 12 sign(c) s(d, c) for c != 0, and b/d for c = 0.

    R is an integer, a class function on SL(2, Z), and the unique quasi-morphism with
    R(T) = 1 for T = ((1, 1), (0, 1)) correcting the Dedekind-sum cocycle of log eta."""
    (a, b), (c, d) = A
    assert a * d - b * c == 1, "A must have determinant 1"
    if c == 0:
        return b // d if d > 0 else -b // (-d)
    val = Fraction(a + d, c) - 12 * (1 if c > 0 else -1) * dedekind_sum(d, c)
    assert val.denominator == 1
    return int(val)


def mul(A: Mat, B: Mat) -> Mat:
    return ((A[0][0] * B[0][0] + A[0][1] * B[1][0], A[0][0] * B[0][1] + A[0][1] * B[1][1]),
            (A[1][0] * B[0][0] + A[1][1] * B[1][0], A[1][0] * B[0][1] + A[1][1] * B[1][1]))


L: Mat = ((1, 0), (1, 1))
Rm: Mat = ((1, 1), (0, 1))


def from_word(word: str) -> Mat:
    """The matrix of a word in L = ((1,0),(1,1)) and R = ((1,1),(0,1))."""
    A: Mat = ((1, 0), (0, 1))
    for ch in word:
        A = mul(A, L if ch == "L" else Rm)
    return A


def word_count(A: Mat) -> int:
    """#R - #L in the cyclic L/R word of a hyperbolic matrix with positive entries.

    For A conjugate to a positive word in L and R, Ghys's theorem reads
    lk(k_A, trefoil) = R(A) = #R - #L (with the sign convention of ``rademacher``)."""
    (a, b), (c, d) = A
    assert min(a, b, c, d) >= 0 and a + d > 2, "need a hyperbolic matrix with nonnegative entries"
    # peel off generators from the right: A = A' L  iff  second column minus first is nonnegative, etc.
    n = 0
    M = A
    steps = 0
    while M != ((1, 0), (0, 1)):
        (a, b), (c, d) = M
        if b >= a and d >= c:
            M = ((a, b - a), (c, d - c)); n += 1       # removed an R on the right
        elif a >= b and c >= d:
            M = ((a - b, b), (c - d, d)); n -= 1       # removed an L on the right
        else:
            raise ValueError("not a positive word")
        steps += 1
        if steps > 10_000:
            raise ValueError("word too long")
    return n


def trefoil_linking(A: Mat) -> int:
    """Linking number of the periodic orbit of the modular flow of A with the trefoil (Ghys 2007):
    the homogenised Rademacher function Phi(A) - 3 sign(c), a class function on SL(2, Z) that
    equals #R - #L on the cyclic word of A."""
    (a, b), (c, d) = A
    assert a + d > 2 or a + d < -2, "the orbit is periodic only for hyperbolic A"
    if c == 0:
        return rademacher(A)
    return rademacher(A) - 3 * (1 if c > 0 else -1)


def eta_phase(A: Mat) -> Fraction:
    """The integer Phi(A) in log eta(A tau) = log eta(tau) + (1/2) log(-i (c tau + d)) + i pi Phi(A)/12."""
    return Fraction(rademacher(A))
