import math

import pytest

from primeknots.lfunctions import (euler_product_partial, have_pari, strip_area_monte_carlo,
                                   strip_area_on_sphere, strip_to_sphere)


def test_euler_product_converges_at_s_2():
    import mpmath
    from primeknots.arithmetic import kronecker

    exact = complex(mpmath.dirichlet(2, [kronecker(13, n) if n else 0 for n in range(13)]))
    assert abs(euler_product_partial(13, 2, 20000) - exact) < 1e-5


def test_critical_line_goes_to_equator():
    for t in (0.0, 1.0, 14.13, 100.0, -50.0):
        assert abs(strip_to_sphere(complex(0.5, t))[2]) < 1e-12


@pytest.mark.parametrize("c", [0.1, 1.0])
def test_exact_strip_area(c):
    assert abs(strip_area_on_sphere(c) - 4 * math.pi * c / math.sqrt(4 + c * c)) < 1e-12
    assert abs(strip_area_monte_carlo(c, n=200000) - strip_area_on_sphere(c)) < 0.05


@pytest.mark.skipif(not have_pari(), reason="needs cypari2")
def test_zero_verification_small_heights():
    from primeknots.lfunctions import linking_L, redei_L, verify_rh

    assert verify_rh(linking_L(13), 20)["verified"]
    assert verify_rh(redei_L(13, 61), 10)["verified"]
