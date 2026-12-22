"""The Leech lattice from the Golay code, its 196560 minimal vectors, and the moonshine count.

Conway's description: scale the Leech lattice by sqrt(8).  A vector x in Z^24 then
lies in it exactly when

* all coordinates have the same parity m;
* the set of coordinates with x_i = m + 2 (mod 4) is a Golay codeword;
* the coordinate sum is 4m (mod 8).

Its norm is (sum x_i^2)/8.  The 196560 vectors of norm 4 come in three shapes,
(+-2^8, 0^16) on octads with an even number of minus signs (759 * 2^7 = 97152),
(-+3, +-1^23) with signs on a codeword (24 * 4096 = 98304), and (+-4, +-4, 0^22)
(4 * 276 = 1104).  The theta series is E_4^3 - 720 Delta, and dividing it by Delta
gives J + 24 = q^{-1} + 24 + 196884 q + ..., where 196884 = 196560 + 324 = 196883 + 1
is the first black hole level of Witten's k = 1 extremal theory.

    >>> from primeknots.leech import minimal_vectors, in_leech
    >>> V = minimal_vectors()
    >>> len(V), all(in_leech(v) for v in V[:1000])
    (196560, True)
"""
from __future__ import annotations

from itertools import combinations
from typing import List, Tuple

from .codes import BinaryCode, golay, octads, popcount

Vec = Tuple[int, ...]


def in_leech(x: Vec, code: BinaryCode | None = None) -> bool:
    """Membership test for the sqrt(8)-scaled Leech lattice (Conway's conditions)."""
    code = code or _GOLAY
    m = x[0] & 1
    if any((xi & 1) != m for xi in x):
        return False
    pattern = 0
    for i, xi in enumerate(x):
        if (xi - m) % 4 == 2:
            pattern |= 1 << i
    if pattern not in code:
        return False
    return sum(x) % 8 == (4 * m) % 8


def norm8(x: Vec) -> int:
    """Eight times the norm, i.e. the ordinary squared length in the scaled coordinates."""
    return sum(xi * xi for xi in x)


def minimal_vectors(code: BinaryCode | None = None) -> List[Vec]:
    """All 196560 vectors of norm 4 (scaled squared length 32), from the three shapes."""
    code = code or _GOLAY
    words = code.codewords()
    out: List[Vec] = []
    # shape (+-2^8, 0^16): octad, even number of minus signs
    for o in octads(code):
        pos = [i for i in range(24) if (o >> i) & 1]
        for signs in range(1 << 8):
            if popcount(signs) % 2:
                continue
            x = [0] * 24
            for j, i in enumerate(pos):
                x[i] = -2 if (signs >> j) & 1 else 2
            out.append(tuple(x))
    # shape (-+3, +-1^23): signs from a codeword c, coordinate i carries -3 * (1 - 2 c_i)
    for c in words:
        base = [1 - 2 * ((c >> i) & 1) for i in range(24)]
        for i in range(24):
            x = base[:]
            x[i] = -3 * base[i]
            out.append(tuple(x))
    # shape (+-4, +-4, 0^22)
    for i, j in combinations(range(24), 2):
        for si in (4, -4):
            for sj in (4, -4):
                x = [0] * 24
                x[i], x[j] = si, sj
                out.append(tuple(x))
    return out


def verify_minimal_vectors(code: BinaryCode | None = None) -> dict:
    """Count the vectors, check distinctness, membership and norm."""
    code = code or _GOLAY
    V = minimal_vectors(code)
    S = set(V)
    return {
        "count": len(V),
        "distinct": len(S),
        "all_in_lattice": all(in_leech(v, code) for v in V),
        "all_norm_4": all(norm8(v) == 32 for v in V),
    }


# --- modular forms ---------------------------------------------------------------

def sigma_table(k: int, N: int) -> List[int]:
    s = [0] * (N + 1)
    for d in range(1, N + 1):
        dk = d ** k
        for m in range(d, N + 1, d):
            s[m] += dk
    return s


def _mul(a: List[int], b: List[int], N: int) -> List[int]:
    c = [0] * (N + 1)
    for i, ai in enumerate(a[: N + 1]):
        if ai:
            for j, bj in enumerate(b[: N + 1 - i]):
                c[i + j] += ai * bj
    return c


def eisenstein_E4(N: int) -> List[int]:
    s3 = sigma_table(3, N)
    return [1] + [240 * s3[n] for n in range(1, N + 1)]


def delta_series(N: int) -> List[int]:
    """Delta = q prod (1 - q^n)^24, coefficients up to q^N."""
    p = [1] + [0] * N
    for n in range(1, N + 1):
        # multiply by (1 - q^n)^24 via 24 single multiplications (N small here)
        for _ in range(24):
            for m in range(N, n - 1, -1):
                p[m] -= p[m - n]
    return [0] + p[:N]


def leech_theta(N: int) -> List[int]:
    """Theta series of the Leech lattice, E_4^3 - 720 Delta, up to q^N."""
    E4 = eisenstein_E4(N)
    E43 = _mul(_mul(E4, E4, N), E4, N)
    D = delta_series(N)
    return [E43[n] - 720 * D[n] for n in range(N + 1)]


def moonshine_count(N: int = 4) -> dict:
    """The chain 196560 -> 196884 -> 196883: Theta_Leech / Delta = J + 24."""
    th = leech_theta(N + 1)
    D = delta_series(N + 1)
    # divide: th = D * Q, with D = q + ..., so Q = q^{-1} (th / (D/q))
    Dq = D[1:]  # D/q = 1 - 24 q + ...
    Q = [0] * (N + 1)
    rem = th[:]
    for n in range(N + 1):
        Q[n] = rem[n]
        for j in range(n, N + 1):
            rem[j] -= Q[n] * Dq[j - n]
    # Q[n] is the coefficient of q^{n-1}
    return {
        "theta_q2": th[2], "theta_q3": th[3],
        "J_plus_24_coefficients": {n - 1: Q[n] for n in range(N + 1)},
        "196884 = 196560 + 324": th[2] + 24 * 25 // 2 + 24 == Q[2],
        "196883 + 1": Q[2] - 1,
    }


_GOLAY = golay()
