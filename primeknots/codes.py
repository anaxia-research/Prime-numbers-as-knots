"""Binary linear codes, doubly-even codes, and the adinkra graphs they cut out.

A binary linear code of length n is a subspace of F_2^n.  Codewords are stored
as Python integers, bit i being coordinate i.  A code is *doubly even* when
every weight is divisible by four, and *self-dual* when it equals its dual.

Doran, Faux, Gates, Hübsch, Iga, Landweber and Miller proved that the
connected adinkra chromotopologies of N-extended supersymmetry in one
dimension are exactly the quotients of the N-cube by doubly-even codes of
length N (Adv. Theor. Math. Phys. 15 (2011) 1909-1970).  ``adinkra`` builds
that quotient.

Three codes are supplied explicitly:

* ``d4``   = {0000, 1111}, length 4, the code of the N = 4 adinkra;
* ``e8``   = the extended Hamming code [8, 4, 4], which generates the E8 lattice;
* ``golay`` = the binary Golay code [24, 12, 8], 4096 codewords, which
  generates the Leech lattice (see ``leech.py``).

    >>> from primeknots.codes import golay
    >>> G = golay()
    >>> G.weight_enumerator()
    {0: 1, 8: 759, 12: 2576, 16: 759, 24: 1}
    >>> G.is_doubly_even(), G.is_self_dual()
    (True, True)
"""
from __future__ import annotations

from collections import Counter
from itertools import combinations
from typing import Dict, Iterable, List, Tuple


def popcount(x: int) -> int:
    return bin(x).count("1")


def _reduce_basis(rows: Iterable[int]) -> List[int]:
    """Row-reduce integers over F_2; returns an echelon basis (highest bit pivots)."""
    basis: List[int] = []
    for r in rows:
        for b in basis:
            r = min(r, r ^ b)
        if r:
            basis.append(r)
            basis.sort(reverse=True)
    return basis


class BinaryCode:
    """A binary linear code given by generator rows (integers, bit i = coordinate i)."""

    def __init__(self, length: int, generators: Iterable[int]):
        self.n = int(length)
        gens = [int(g) & ((1 << self.n) - 1) for g in generators]
        self.basis = _reduce_basis(gens)
        self.k = len(self.basis)

    # --- the words ---------------------------------------------------------
    def codewords(self) -> List[int]:
        words = [0]
        for b in self.basis:
            words += [w ^ b for w in words]
        return words

    def __contains__(self, word: int) -> bool:
        w = int(word)
        for b in self.basis:
            w = min(w, w ^ b)
        return w == 0

    def __len__(self) -> int:
        return 1 << self.k

    def reduce(self, word: int) -> int:
        """Canonical representative of the coset word + C (the minimum under the echelon basis)."""
        w = int(word)
        for b in self.basis:
            w = min(w, w ^ b)
        return w

    # --- invariants --------------------------------------------------------
    def weight_enumerator(self) -> Dict[int, int]:
        return dict(sorted(Counter(popcount(w) for w in self.codewords()).items()))

    def min_distance(self) -> int:
        return min(popcount(w) for w in self.codewords() if w)

    def is_even(self) -> bool:
        return all(popcount(w) % 2 == 0 for w in self.codewords())

    def is_doubly_even(self) -> bool:
        return all(popcount(w) % 4 == 0 for w in self.codewords())

    def dual(self) -> "BinaryCode":
        """All words orthogonal to the code (brute force over the dual dimension; fine for n <= 24)."""
        # Solve for the null space of the generator matrix over F_2.
        n, rows = self.n, self.basis
        # Gaussian elimination to reduced echelon form with pivot columns recorded.
        pivots: List[int] = []
        red: List[int] = []
        for r in rows:
            for p, q in zip(pivots, red):
                if (r >> p) & 1:
                    r ^= q
            if r:
                p = r.bit_length() - 1
                # eliminate this pivot from earlier rows
                red = [q ^ r if (q >> p) & 1 else q for q in red]
                pivots.append(p)
                red.append(r)
        free = [c for c in range(n) if c not in pivots]
        gens = []
        for f in free:
            v = 1 << f
            for p, q in zip(pivots, red):
                if (q >> f) & 1:
                    v |= 1 << p
            gens.append(v)
        return BinaryCode(n, gens)

    def is_self_dual(self) -> bool:
        if 2 * self.k != self.n:
            return False
        words = self.codewords()
        return all(popcount(a & b) % 2 == 0 for a in self.basis for b in self.basis) and len(words) == 1 << self.k

    def generator_matrix(self) -> List[List[int]]:
        """Rows as 0/1 lists, coordinate 0 first."""
        return [[(b >> i) & 1 for i in range(self.n)] for b in self.basis]

    def __repr__(self) -> str:
        return f"BinaryCode(n={self.n}, k={self.k}, d={self.min_distance() if self.k else 0})"


# --- the three codes ---------------------------------------------------------

def d4() -> BinaryCode:
    """The code {0000, 1111}: N = 4 supersymmetry, the smallest doubly-even code."""
    return BinaryCode(4, [0b1111])


def e8() -> BinaryCode:
    """The extended Hamming code [8, 4, 4] = Reed-Muller RM(1, 3); doubly even, self-dual, E8."""
    return BinaryCode(8, [0b11111111, 0b11110000, 0b11001100, 0b10101010])


def golay() -> BinaryCode:
    """The binary Golay code [24, 12, 8], as the extended quadratic-residue code of length 23.

    Over F_2 the polynomial x^23 - 1 factors as (x - 1) g(x) g*(x) with
    g(x) = x^11 + x^10 + x^6 + x^5 + x^4 + x^2 + 1.  The cyclic code generated by g
    has length 23, dimension 12 and minimum distance 7; adding a parity bit gives
    the Golay code.  The weight enumerator 1 + 759 y^8 + 2576 y^12 + 759 y^16 + y^24
    is checked by the tests.
    """
    g = (1 << 11) | (1 << 10) | (1 << 6) | (1 << 5) | (1 << 4) | (1 << 2) | 1
    rows = []
    for i in range(12):
        w = g << i                     # x^i g(x), degree <= 22, fits in 23 bits
        if popcount(w) % 2:
            w |= 1 << 23               # parity bit in coordinate 23
        rows.append(w)
    return BinaryCode(24, rows)


def octads(code: BinaryCode | None = None) -> List[int]:
    """The 759 weight-8 words of the Golay code (a Steiner system S(5, 8, 24))."""
    code = code or golay()
    return [w for w in code.codewords() if popcount(w) == 8]


# --- adinkras -------------------------------------------------------------

class Adinkra:
    """The chromotopology of the N-cube quotient by a doubly-even code.

    vertices: canonical coset representatives (integers in F_2^N);
    edges: (u, v, colour) with v = reduce(u ^ (1 << colour));
    bosons / fermions: the cosets of even / odd weight (well defined since the code is even).
    """

    def __init__(self, code: BinaryCode):
        if not code.is_doubly_even():
            raise ValueError("an adinkra needs a doubly-even code")
        self.code = code
        self.N = code.n
        seen = {}
        for v in range(1 << self.N):
            r = code.reduce(v)
            seen.setdefault(r, None)
        self.vertices = sorted(seen)
        self.edges: List[Tuple[int, int, int]] = []
        for u in self.vertices:
            for colour in range(self.N):
                v = code.reduce(u ^ (1 << colour))
                if u < v:
                    self.edges.append((u, v, colour))
        self.bosons = [v for v in self.vertices if popcount(v) % 2 == 0]
        self.fermions = [v for v in self.vertices if popcount(v) % 2 == 1]

    def degree_ok(self) -> bool:
        """Every vertex meets each colour exactly once, and the N neighbours are distinct."""
        for u in self.vertices:
            nb = [self.code.reduce(u ^ (1 << c)) for c in range(self.N)]
            if len(set(nb)) != self.N or u in nb:
                return False
        return True

    def __repr__(self) -> str:
        return (f"Adinkra(N={self.N}, code k={self.code.k}, vertices={len(self.vertices)}, "
                f"bosons={len(self.bosons)}, fermions={len(self.fermions)}, edges={len(self.edges)})")


def all_doubly_even_codes_of_length(n: int, k: int) -> int:
    """Count the doubly-even codes of length n and dimension k by brute force (small n only)."""
    if n > 8:
        raise ValueError("brute force is meant for n <= 8")
    words = [w for w in range(1, 1 << n) if popcount(w) % 4 == 0]
    found = set()
    for gens in combinations(words, k):
        c = BinaryCode(n, gens)
        if c.k == k and c.is_doubly_even():
            found.add(frozenset(c.codewords()))
    return len(found)
