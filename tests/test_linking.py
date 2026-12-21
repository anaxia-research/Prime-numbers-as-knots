from itertools import combinations

from primeknots.arithmetic import legendre, primes_1_mod_4, primes_up_to
from primeknots.linking import linking_matrix, lk2, reciprocity_defect


def test_examples_from_the_video():
    # 5 is not a square on a 13-hour clock, 13 = 3 is not a square on a 5-hour clock: linked
    assert lk2(5, 13) == lk2(13, 5) == 1
    # 5 = 11^2 mod 29 and 29 = 4 = 2^2 mod 5: not linked
    assert lk2(5, 29) == lk2(29, 5) == 0
    assert 11 * 11 % 29 == 5


def test_reciprocity_is_symmetry_of_linking():
    for p, q in combinations(primes_1_mod_4(400), 2):
        assert lk2(p, q) == lk2(q, p)
        assert (legendre(p, q) == 1) == (legendre(q, p) == 1)


def test_reciprocity_defect_exactly_for_3_mod_4():
    odd = [p for p in primes_up_to(300) if p > 2]
    for p, q in combinations(odd, 2):
        assert reciprocity_defect(p, q) == (1 if p % 4 == 3 and q % 4 == 3 else 0)


def test_matrix_symmetric():
    L = linking_matrix(primes_1_mod_4(200))
    assert (L == L.T).all() and not L.diagonal().any()
