"""Exact Ramond counts of Witten's extremal N = 1 theories and their 2-adic laws.

t = (eta(2 tau)/eta(tau))^24 = q prod (1 + q^n)^24 = sum c(n) q^n is the Ramond
trace of 24 free fermions without the zero-mode factor.  The Ramond partition
function of the extremal theory of central charge 12k is

    H_k = beta_k + sum_{r=1}^k E_{k,r} (4096 t)^r = sum h_n(k) q^n,

with E_{k,r} integers, E_{k,k} = 1, E_{k,1} = 1, 48, 900, 10495, ..., and beta_k
Witten's index.  Everything here is exact integer arithmetic.

Theorem C:  c(2^a m) = 2^{3a} omega_a c(m)  (mod 2^{3a+8}), omega_a odd, m odd.
Theorem D:  h_n(k) = 2^{12+3a} omega_a E_{k,1} c(m)  (mod 2^{3a+20}).
Theorem E:  v_2(h_n(k)) >= min(v_2(h_n(1)), 3a + 24 + 4 min(a, 1)).
Theorem F:  the comparison v_2(h_n(k)) >= v_2(h_n(1)) fails at n = 2 * 73727 * 1163263
            (see hecke.py, which reaches that level modulo 2^64).

    >>> from primeknots.ramond import t_coefficients, v2
    >>> c = t_coefficients(16)
    >>> c[1:9]
    [1, 24, 300, 2624, 18126, 105504, 538296, 2471424]
    >>> [v2(c[n]) for n in range(1, 17)]
    [0, 3, 2, 6, 1, 5, 3, 9, 0, 4, 2, 8, 1, 6, 3, 12]
"""
from __future__ import annotations

from typing import Dict, List, Tuple


def v2(x: int) -> int:
    """2-adic valuation; v2(0) is reported as a large number (10**9)."""
    x = int(x)
    if x == 0:
        return 10 ** 9
    return (x & -x).bit_length() - 1


# --- exact series -------------------------------------------------------------

def _kmul(a: List[int], b: List[int], N: int) -> List[int]:
    """Exact product of integer series truncated at q^N, by Kronecker substitution."""
    a = a[: N + 1]
    b = b[: N + 1]
    bound = sum(abs(x) for x in a) * sum(abs(y) for y in b) + 1
    bits = bound.bit_length() + 1
    half = 1 << (bits - 1)
    mod = 1 << bits

    def pack(s):
        out = 0
        for i in reversed(range(len(s))):
            out = (out << bits) + s[i]
        return out

    def unpack(P, n):
        res = []
        mask = mod - 1
        for _ in range(n + 1):
            d = P & mask
            P >>= bits
            if d >= half:
                d -= mod
                P += 1
            res.append(d)
        return res

    A = pack(a)
    B = pack(b)
    return unpack(A * B, N)


def jacobi_cube(N: int) -> List[int]:
    """prod (1 - q^n)^3 = sum_{s>=0} (-1)^s (2s+1) q^{s(s+1)/2}, up to q^N."""
    s = [0] * (N + 1)
    k = 0
    while k * (k + 1) // 2 <= N:
        s[k * (k + 1) // 2] = (-1) ** k * (2 * k + 1)
        k += 1
    return s


def eta24_over_q(N: int) -> List[int]:
    """prod (1 - q^n)^24 up to q^N."""
    p3 = jacobi_cube(N)
    p6 = _kmul(p3, p3, N)
    p12 = _kmul(p6, p6, N)
    return _kmul(p12, p12, N)


def series_inverse(a: List[int], N: int) -> List[int]:
    """Inverse of a series with a[0] = 1, by Newton iteration."""
    assert a[0] == 1
    inv = [1]
    m = 1
    while m <= N:
        m2 = min(2 * m, N + 1)
        e = _kmul(a[:m2], inv + [0] * (m2 - len(inv)), m2 - 1)
        e = [-x for x in e]
        e[0] += 2
        inv = _kmul(inv + [0] * (m2 - len(inv)), e, m2 - 1)
        m = m2
    return inv[: N + 1]


def t_coefficients(N: int) -> List[int]:
    """c(0), ..., c(N) with t = q prod (1 + q^n)^24 = q P(q^2)/P(q), P = prod (1 - q^n)^24."""
    P = eta24_over_q(N)
    Pq2 = [0] * (N + 1)
    for n in range(0, N + 1, 2):
        Pq2[n] = P[n // 2]
    A = _kmul(Pq2, series_inverse(P, N), N)
    return [0] + A[:N]


def t_powers(N: int, R: int) -> List[List[int]]:
    """[t^1, ..., t^R] as coefficient lists up to q^N."""
    t = t_coefficients(N)
    out = [t]
    for _ in range(2, R + 1):
        out.append(_kmul(out[-1], t, N))
    return out


# --- Witten's Ramond functions -----------------------------------------------------

def faber_data(K: int) -> Tuple[Dict[int, int], Dict[int, List[int]]]:
    """beta_k and E_{k,r} (r = 1..k) for k <= K, from the Faber polynomials of
    g = x^{-1} prod (1 + x^{2n-1})^24 - 24 and the descendant series D(x)."""
    L = K + 4

    def pmul(a, b, n):
        c = [0] * n
        for i, ai in enumerate(a):
            if ai:
                for j, bj in enumerate(b[: n - i]):
                    c[i + j] += ai * bj
        return c

    prod = [1] + [0] * (L - 1)
    for n in range(1, L):
        e = 2 * n - 1
        if e >= L:
            break
        f = [0] * L
        f[0] = 1
        f[e] = 1
        for _ in range(24):
            prod = pmul(prod, f, L)
    g_coef = prod[:]          # index i <-> x^{i-1}
    g_coef[1] -= 24

    def lmul(A, B):
        (oa, a), (ob, b) = A, B
        c = [0] * L
        for i, ai in enumerate(a):
            if ai:
                for j, bj in enumerate(b):
                    if i + j < L:
                        c[i + j] += ai * bj
        return (oa + ob, c)

    G = (-1, g_coef[:L])
    powers = [(0, [1] + [0] * (L - 1))]
    for _ in range(1, K + 1):
        powers.append(lmul(powers[-1], G))
    Faber, Fser = [], []
    for m in range(0, K + 1):
        poly = [0] * (m + 1)
        poly[m] = 1
        off, ser = powers[m]
        ser = ser[:]
        for j in range(m - 1, -1, -1):
            idx = -j - off
            coef = ser[idx]
            if coef:
                fo, fs = Fser[j]
                shift = fo - off
                for i, v in enumerate(fs):
                    if i + shift < len(ser):
                        ser[i + shift] -= coef * v
                for i, v in enumerate(Faber[j]):
                    poly[i] -= coef * v
        Faber.append(poly)
        Fser.append((off, ser))
    # D(x) = (1 - x) prod (1 + x^{2n-1}) / (1 - x^{2n})
    D = [1] + [0] * (L - 1)
    for n in range(1, L):
        e = 2 * n - 1
        if e < L:
            f = [0] * L
            f[0] = 1
            f[e] = 1
            D = pmul(D, f, L)
        e2 = 2 * n
        if e2 < L:
            f = [0] * L
            for j in range(0, L, e2):
                f[j] = 1
            D = pmul(D, f, L)
    D = pmul(D, [1, -1] + [0] * (L - 2), L)

    def compose(poly, k):
        res = [0]
        for c in reversed(poly):
            new = [0] * (len(res) + 1)
            for i, v in enumerate(res):
                new[i] += -24 * v
                new[i + 1] += -v
            new[0] += c
            res = new
        return [(-1) ** k * v for v in res]

    beta, E = {}, {}
    for kk in range(1, K + 1):
        fk = [0] * (kk + 1)
        for m in range(kk + 1):
            for i, v in enumerate(Faber[m]):
                fk[i] += D[kk - m] * v
        H = compose(fk, kk)
        beta[kk] = H[0]
        E[kk] = H[1:kk + 1]
        assert all(v == 0 for v in H[kk + 1:])
    return beta, E


def ramond_coefficients(K: int, N: int) -> Dict[int, List[int]]:
    """h_n(k) for 1 <= k <= K and 0 <= n <= N, exactly."""
    beta, E = faber_data(K)
    tp = t_powers(N, K)
    out = {}
    for k in range(1, K + 1):
        h = [0] * (N + 1)
        h[0] = beta[k]
        for r in range(1, k + 1):
            f = 4096 ** r * E[k][r - 1]
            for n in range(1, N + 1):
                h[n] += f * tp[r - 1][n]
        out[k] = h
    return out


def odd_part(n: int) -> Tuple[int, int]:
    a = v2(n)
    return a, n >> a


def check_theorem_C(c: List[int]) -> bool:
    """c(2^a m) = 2^{3a} omega_a c(m) mod 2^{3a+8} for every odd m, with omega_a odd fixed by m = 1."""
    N = len(c) - 1
    a = 1
    while (1 << a) <= N:
        mod = 1 << (3 * a + 8)
        if c[1 << a] % (1 << (3 * a)):
            return False
        omega = (c[1 << a] >> (3 * a)) % 256
        if omega % 2 == 0:
            return False
        for m in range(1, N // (1 << a) + 1, 2):
            if (c[m << a] - (omega << (3 * a)) * c[m]) % mod:
                return False
        a += 1
    return True


def check_theorem_E(h: Dict[int, List[int]], c: List[int]) -> Tuple[bool, List[int]]:
    """v_2(h_n(k)) >= min(v_2(h_n(1)), 3a + 24 + 4 min(a,1)); also returns n where the
    plain comparison v_2(h_n(k)) >= v_2(h_n(1)) fails (none below 2^20)."""
    ok = True
    fails = []
    N = len(c) - 1
    for n in range(1, N + 1):
        a = v2(n)
        v1 = v2(h[1][n])
        for k in h:
            vk = v2(h[k][n])
            if vk < min(v1, 3 * a + 24 + 4 * min(a, 1)):
                ok = False
            if vk < v1 and n not in fails:
                fails.append(n)
    return ok, fails
