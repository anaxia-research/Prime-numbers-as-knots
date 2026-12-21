import numpy as np

from primeknots.arithmetic import primes_1_mod_4
from primeknots.gauss import crossing_linking_number, gauss_integral, linking_matrix_of_curves
from primeknots.geometry import borromean_rings, hopf_link, max_radius, prime_link
from primeknots.linking import linking_matrix


def test_hopf_link_both_methods():
    A, B = hopf_link(100)
    assert abs(abs(gauss_integral(A, B)) - 1) < 1e-9
    assert abs(crossing_linking_number(A, B)) == 1


def test_borromean_rings_pairwise_unlinked():
    R = borromean_rings(120)
    for i in range(3):
        for j in range(i + 1, 3):
            assert abs(gauss_integral(R[i], R[j])) < 1e-9
            assert crossing_linking_number(R[i], R[j]) == 0


def test_prime_link_realizes_the_legendre_linking_matrix():
    ps = primes_1_mod_4(41)  # 5, 13, 17, 29, 37, 41
    curves = prime_link(ps)
    assert (np.abs(linking_matrix_of_curves(curves)) == linking_matrix(ps)).all()


def test_prime_link_is_confined_and_prefix_stable():
    ps = primes_1_mod_4(61)
    curves = prime_link(ps)
    assert max_radius(curves) < 0.8
    assert all(np.array_equal(a, b) for a, b in zip(prime_link(ps[:-1]), curves))
