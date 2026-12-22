"""Two-adic Hecke propagation of the coefficients of t^r, and the witness of Theorem F.

The coefficients c_r(n) of t^r (r <= 8) are tabulated modulo 2^64 for n < 2^L by
truncated power-series arithmetic.  For an odd prime p with 8p < 2^L, the 8 x 8 block
of the matrix of p T_p in the basis t^i is read off the table by triangular
elimination, and the recursion

    c_r(p m) = (1/p) sum_i C^{(p)}_{r,i} c_i(m)        (p not dividing m)

propagates the eight residues c_i(m) mod 2^{8(9-i)} to p m without loss of
precision, because p T_p preserves Z_2[u] with u = 2^8 t (Lemma 9.5 of the paper).
The same holds for the doubling step c_r(2m) = sum_i a_{r,i} c_i(m), with
a_{r,i} = 2^{8i-4r-1} tau_{r,i} from the level-two modular equation.

    python -m primeknots witness --L 21     # reproduces Theorem F (about 3 minutes with gmpy2)

Theorem F:  m_1 = 73727 * 1163263;  v_2 c(m_1) = 32, v_2 c(2 m_1) = 44, v_2 c(4 m_1) = 42,
            so at N_1 = 2 m_1 one has v_2 h(2) = 55 < 56 = v_2 h(1).
"""
from __future__ import annotations

import time
from typing import Dict, List, Tuple

import numpy as np

from .ramond import faber_data, t_coefficients, v2

MOD = 1 << 64
R = 8

try:  # gmpy2 makes the 2^21 table take minutes instead of an hour
    import gmpy2  # type: ignore
except Exception:  # pragma: no cover
    gmpy2 = None


# --- series modulo 2^64 by Kronecker substitution ------------------------------------

def _to_int(a: np.ndarray) -> int:
    n = len(a)
    buf = np.zeros((n, 3), dtype=np.uint64)
    buf[:, 0] = a
    b = buf.tobytes()
    return gmpy2.mpz(int.from_bytes(b, "little")) if gmpy2 else int.from_bytes(b, "little")


def _from_int(P, n: int) -> np.ndarray:
    if gmpy2:
        P = gmpy2.t_mod_2exp(P, 192 * n)
    else:
        P &= (1 << (192 * n)) - 1
    b = int(P).to_bytes(24 * n, "little")
    return np.frombuffer(b, dtype=np.uint64).reshape(n, 3)[:, 0].copy()


def mul_mod64(a: np.ndarray, b: np.ndarray, n: int | None = None) -> np.ndarray:
    """Product of two uint64 series modulo 2^64, truncated to n terms."""
    if n is None:
        n = max(len(a), len(b))
    return _from_int(_to_int(a[:n]) * _to_int(b[:n]), n)


def build_table(L: int, R_: int = R, verbose: bool = False) -> np.ndarray:
    """c_r(n) mod 2^64 for 1 <= r <= R_ and 0 <= n < 2^L, as a (R_, 2^L) uint64 array."""
    N = 1 << L
    t0 = time.time()
    P3 = np.zeros(N, dtype=np.uint64)
    k = 0
    while k * (k + 1) // 2 < N:
        P3[k * (k + 1) // 2] = np.uint64(((-1) ** k * (2 * k + 1)) % MOD)
        k += 1
    P6 = mul_mod64(P3, P3)
    P12 = mul_mod64(P6, P6)
    P24 = mul_mod64(P12, P12)
    inv = np.zeros(1, dtype=np.uint64)
    inv[0] = 1
    m = 1
    while m < N:
        m2 = min(2 * m, N)
        e = mul_mod64(P24[:m2], np.concatenate([inv, np.zeros(m2 - m, dtype=np.uint64)]), m2)
        e = np.uint64(0) - e
        e[0] = np.uint64((int(e[0]) + 2) % MOD)
        inv = mul_mod64(np.concatenate([inv, np.zeros(m2 - m, dtype=np.uint64)]), e, m2)
        m = m2
    P24sq = np.zeros(N, dtype=np.uint64)
    P24sq[0::2] = P24[: (N + 1) // 2]
    A = mul_mod64(P24sq, inv)
    t = np.zeros(N, dtype=np.uint64)
    t[1:] = A[:-1]
    rows = [t]
    for _ in range(2, R_ + 1):
        rows.append(mul_mod64(rows[-1], t))
    if verbose:
        print(f"table 2^{L}, r <= {R_}: {time.time() - t0:.1f} s")
    return np.array(rows)


def check_table_against_exact(table: np.ndarray, N: int = 2000) -> bool:
    c = t_coefficients(N)
    return all(int(table[0][n]) == c[n] % MOD for n in range(N + 1))


# --- the operators ---------------------------------------------------------------

def _t_power_expansions(R_: int = R) -> List[List[int]]:
    """Exact q-expansions of t^i up to q^R_ (small), used for the triangular solve."""
    c = t_coefficients(R_)
    tp = [[1] + [0] * R_]
    for _ in range(1, R_ + 1):
        prev = tp[-1]
        new = [0] * (R_ + 1)
        for i, x in enumerate(prev):
            if x:
                for j in range(R_ + 1 - i):
                    new[i + j] += x * c[j]
        tp.append(new)
    return tp


_TP = None


def hecke_block(p: int, table: np.ndarray) -> Dict[int, Dict[int, int]]:
    """C^{(p)}_{r,i} mod 2^64 for r, i <= 8, from p c_r(p j), j <= 8 (needs 8p < len(table[0]))."""
    global _TP
    if _TP is None:
        _TP = _t_power_expansions()
    N = table.shape[1]
    if 8 * p >= N:
        raise ValueError("table too short for this prime")
    C: Dict[int, Dict[int, int]] = {}
    for r in range(1, R + 1):
        ser = [0] * (R + 1)
        for j in range(1, R + 1):
            s = p * int(table[r - 1][p * j])
            if j % p == 0:
                s += int(table[r - 1][j // p])
            ser[j] = s % MOD
        rem = ser[:]
        row = {}
        for i in range(1, R + 1):
            coef = rem[i] % MOD
            row[i] = coef
            if coef:
                for j in range(i, R + 1):
                    rem[j] = (rem[j] - coef * _TP[i][j]) % MOD
        C[r] = row
    return C


def apply_hecke(C: Dict[int, Dict[int, int]], p: int, cv: Dict[int, int]) -> Dict[int, int]:
    """c_r(p m) mod 2^{8(9-r)} from c_i(m) mod 2^{8(9-i)}."""
    pinv = pow(p, -1, MOD)
    return {r: (sum(C[r][i] * cv[i] for i in range(1, R + 1)) * pinv) % MOD for r in range(1, R + 1)}


def _power_sums(R_: int = R) -> List[List[int]]:
    """T_r(u) = Z_0^r + Z_1^r for Z^2 - (3u + u^2) Z - u, as coefficient lists."""
    def padd(x, y):
        n = max(len(x), len(y))
        return [(x[i] if i < len(x) else 0) + (y[i] if i < len(y) else 0) for i in range(n)]

    def pm(x, y):
        z = [0] * (len(x) + len(y) - 1)
        for i, s in enumerate(x):
            for j, t in enumerate(y):
                z[i + j] += s * t
        return z

    T = [[2], [0, 3, 1]]
    for _ in range(2, R_ + 1):
        T.append(padd(pm([0, 3, 1], T[-1]), pm([0, 1], T[-2])))
    return T


def u2_matrix(R_: int = R) -> Dict[Tuple[int, int], int]:
    """a_{r,i} = 2^{8i-4r-1} tau_{r,i}, the matrix of U_2 on t^r (exact integers)."""
    T = _power_sums(R_)
    a = {}
    for r in range(1, R_ + 1):
        for i in range(1, len(T[r])):
            num = T[r][i] << (8 * i)
            den = 1 << (4 * r + 1)
            assert num % den == 0
            a[(r, i)] = num // den
    return a


_A = None


def apply_u2(cv: Dict[int, int]) -> Dict[int, int]:
    """c_r(2 m) mod 2^{8(9-r)} from c_i(m) mod 2^{8(9-i)}."""
    global _A
    if _A is None:
        _A = u2_matrix()
    return {r: sum(_A[(r, i)] * cv[i] for i in range(1, R + 1) if (r, i) in _A) % MOD for r in range(1, R + 1)}


def vector(table: np.ndarray, m: int) -> Dict[int, int]:
    return {i: int(table[i - 1][m]) for i in range(1, R + 1)}


def agrees(cv: Dict[int, int], table: np.ndarray, n: int) -> bool:
    return all((cv[r] - int(table[r - 1][n])) % (1 << (8 * (R + 1 - r))) == 0 for r in range(1, R + 1))


def integrality_slack(C: Dict[int, Dict[int, int]]) -> int:
    """min over nonzero entries of v_2(C_{r,i}) - 8(i - r); Lemma 9.5 says it is >= 0."""
    return min(v2(C[r][i]) - 8 * (i - r) for r in C for i in C[r] if C[r][i] % MOD)


# --- Theorem F -------------------------------------------------------------------

def ramond_valuations(cv: Dict[int, int], K: int = 12) -> Dict[int, int]:
    """v_2(h_n(k)) for k <= K from the vector of c_r(n) (terms r >= 6 vanish mod 2^64)."""
    _, E = faber_data(K)
    out = {}
    for k in range(1, K + 1):
        h = sum(pow(4096, r, MOD) * E[k][r - 1] * cv[r] for r in range(1, min(k, 5) + 1)) % MOD
        out[k] = v2(h) if h else 64
    return out


def witness(table: np.ndarray) -> dict:
    """Reproduce Theorem F and Remark 9.7 from a table with L >= 21."""
    N = table.shape[1]
    if N < (1 << 21):
        raise ValueError("Theorem F needs the table up to 2^21")
    out = {}
    # consistency checks inside the table
    C7 = hecke_block(73727, table)
    checks = []
    for q in (3, 5, 7, 11, 13):
        cv = apply_hecke(C7, 73727, vector(table, q))
        for a in range(3):
            n = (1 << a) * q * 73727
            if n < N:
                checks.append(agrees(cv, table, n))
            cv = apply_u2(cv)
    out["in-range checks"] = all(checks), len(checks)
    out["integrality slack of C^(73727)"] = integrality_slack(C7)
    # the level m_1
    cv = apply_hecke(C7, 73727, vector(table, 1163263))
    val = [[v2(cv[r]) for r in range(1, R + 1)]]
    cv1 = apply_u2(cv)
    val.append([v2(cv1[r]) for r in range(1, R + 1)])
    cv2 = apply_u2(cv1)
    val.append([v2(cv2[r]) for r in range(1, R + 1)])
    out["v2 c_i at m1, 2m1, 4m1"] = val
    out["v2 h_{2 m1}(k), k=1..12"] = ramond_valuations(cv1)
    # odd witness
    cvN = apply_hecke(hecke_block(21503, table), 21503,
                      apply_hecke(hecke_block(253951, table), 253951, vector(table, 671743)))
    cvN2 = apply_hecke(hecke_block(253951, table), 253951,
                       apply_hecke(hecke_block(21503, table), 21503, vector(table, 671743)))
    out["N0 order independence"] = all((cvN[r] - cvN2[r]) % (1 << (8 * (R + 1 - r))) == 0 for r in range(1, R + 1))
    out["v2 c(N0), c(2 N0)"] = (v2(cvN[1]), v2(apply_u2(cvN)[1]))
    out["v2 h_{N0}(k), k=1..12"] = ramond_valuations(cvN)
    return out
