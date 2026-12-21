import pytest

from primeknots.arithmetic import is_prime, jacobi, kronecker, legendre, primes_up_to, sqrt_mod


def test_is_prime_matches_sieve():
    ps = set(primes_up_to(5000))
    assert all(is_prime(n) == (n in ps) for n in range(5001))
    assert is_prime(2**61 - 1) and not is_prime(2**61 + 1)


@pytest.mark.parametrize("p", [3, 5, 7, 13, 61, 937, 1009])
def test_legendre_is_euler_criterion(p):
    for a in range(p):
        e = pow(a, (p - 1) // 2, p)
        assert legendre(a, p) == (0 if a == 0 else (1 if e == 1 else -1))


@pytest.mark.parametrize("p", [5, 13, 17, 97, 937, 7919])
def test_sqrt_mod(p):
    for a in range(1, min(p, 400)):
        if legendre(a, p) == 1:
            r = sqrt_mod(a, p)
            assert r * r % p == a


def test_kronecker_at_two():
    assert [kronecker(d, 2) for d in (1, 5, 13, 17, 29)] == [1, -1, -1, 1, -1]
    assert jacobi(2, 15) == 1
