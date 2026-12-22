from primeknots.simulation import bits_per_hubble_volume, dispersion_defect, lattice_spacing_bound


def test_gzk_bound():
    b = lattice_spacing_bound(5e19)
    assert 1.2e-11 < b < 1.3e-11            # fm, i.e. about 10^-26 m


def test_dispersion_defect_is_small_below_the_edge():
    b = lattice_spacing_bound(5e19)
    assert abs(dispersion_defect(1e18, 0.0, b)) < 1e-3
    assert dispersion_defect(1e18, 0.0, b) < 0


def test_information_is_finite():
    assert 350 < bits_per_hubble_volume(1.616e-20) < 650
