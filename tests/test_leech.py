from primeknots.leech import in_leech, leech_theta, minimal_vectors, moonshine_count, verify_minimal_vectors


def test_196560_minimal_vectors():
    r = verify_minimal_vectors()
    assert r == {"count": 196560, "distinct": 196560, "all_in_lattice": True, "all_norm_4": True}


def test_shapes():
    V = minimal_vectors()
    shapes = {}
    for v in V:
        key = tuple(sorted(abs(x) for x in v if x))
        shapes[key] = shapes.get(key, 0) + 1
    assert shapes[(2,) * 8] == 759 * 128
    assert shapes[(1,) * 23 + (3,)] == 24 * 4096
    assert shapes[(4, 4)] == 1104


def test_not_in_lattice():
    assert not in_leech((1,) * 24)                 # sum 24 = 0 mod 8 but needs 4 mod 8
    assert not in_leech((2,) * 8 + (0,) * 16)      # the first eight coordinates are not an octad


def test_theta_and_moonshine():
    assert leech_theta(3) == [1, 0, 196560, 16773120]
    m = moonshine_count()
    assert m["J_plus_24_coefficients"] == {-1: 1, 0: 24, 1: 196884, 2: 21493760, 3: 864299970}
    assert m["196883 + 1"] == 196883
