"""Elementary arithmetic used throughout: primality, residue symbols, square roots mod p.

Everything here is exact integer arithmetic; no floating point is used.
"""
from __future__ import annotations

from math import isqrt
from typing import Iterator, List

_MR_BASES = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)


def is_prime(n: int) -> bool:
    """Deterministic Miller-Rabin test, exact for every n < 3.3 * 10**24."""
    if n < 2:
        return False
    for p in _MR_BASES:
        if n % p == 0:
            return n == p
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in _MR_BASES:
        x = pow(a, d, n)
        if x in (1, n - 1):
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def primes_up_to(n: int) -> List[int]:
    """All primes p <= n (sieve of Eratosthenes)."""
    if n < 2:
        return []
    sieve = bytearray([1]) * (n + 1)
    sieve[0:2] = b"\x00\x00"
    for i in range(2, isqrt(n) + 1):
        if sieve[i]:
            sieve[i * i :: i] = bytearray(len(range(i * i, n + 1, i)))
    return [i for i in range(n + 1) if sieve[i]]


def primes_1_mod_4(n: int) -> List[int]:
    """Primes p <= n with p = 1 (mod 4): the primes whose mod-2 linking numbers are symmetric."""
    return [p for p in primes_up_to(n) if p % 4 == 1]


def iter_primes(start: int = 2) -> Iterator[int]:
    """Endless iterator over the primes >= start."""
    n = max(2, start)
    while True:
        if is_prime(n):
            yield n
        n += 1


def jacobi(a: int, n: int) -> int:
    """Jacobi symbol (a/n) for odd n > 0."""
    if n <= 0 or n % 2 == 0:
        raise ValueError("n must be a positive odd integer")
    a %= n
    result = 1
    while a:
        while a % 2 == 0:
            a //= 2
            if n % 8 in (3, 5):
                result = -result
        a, n = n, a
        if a % 4 == 3 and n % 4 == 3:
            result = -result
        a %= n
    return result if n == 1 else 0


def legendre(a: int, p: int) -> int:
    """Legendre symbol (a/p) for an odd prime p: 1, -1, or 0 if p divides a."""
    if p == 2 or not is_prime(p):
        raise ValueError("p must be an odd prime")
    return jacobi(a, p)


def kronecker(a: int, n: int) -> int:
    """Kronecker symbol (a/n) for n > 0 (extends the Jacobi symbol to even n)."""
    if n <= 0:
        raise ValueError("n must be positive")
    result = 1
    while n % 2 == 0:
        n //= 2
        if a % 2 == 0:
            return 0
        if a % 8 in (3, 5):
            result = -result
    return result * (jacobi(a, n) if n > 1 else 1)


def p_star(p: int) -> int:
    """p* = (-1)^((p-1)/2) p, the discriminant of the quadratic subfield of Q(zeta_p)."""
    if p == 2 or not is_prime(p):
        raise ValueError("p must be an odd prime")
    return p if p % 4 == 1 else -p


def sqrt_mod(a: int, p: int) -> int:
    """A square root of a modulo an odd prime p (Tonelli-Shanks). Raises if none exists."""
    a %= p
    if a == 0:
        return 0
    if legendre(a, p) != 1:
        raise ValueError(f"{a} is not a square modulo {p}")
    if p % 4 == 3:
        return pow(a, (p + 1) // 4, p)
    q, s = p - 1, 0
    while q % 2 == 0:
        q //= 2
        s += 1
    z = 2
    while legendre(z, p) != -1:
        z += 1
    m, c, t, r = s, pow(z, q, p), pow(a, q, p), pow(a, (q + 1) // 2, p)
    while t != 1:
        i, t2 = 0, t
        while t2 != 1:
            t2 = t2 * t2 % p
            i += 1
        b = pow(c, 1 << (m - i - 1), p)
        m, c, t, r = i, b * b % p, t * b * b % p, r * b % p
    return r


def is_square(n: int) -> bool:
    return n >= 0 and isqrt(n) ** 2 == n
