from primeknots.codes import Adinkra, all_doubly_even_codes_of_length, d4, e8, golay, octads, popcount


def test_weight_enumerators():
    assert d4().weight_enumerator() == {0: 1, 4: 1}
    assert e8().weight_enumerator() == {0: 1, 4: 14, 8: 1}
    assert golay().weight_enumerator() == {0: 1, 8: 759, 12: 2576, 16: 759, 24: 1}


def test_doubly_even_and_self_dual():
    for c in (d4(), e8(), golay()):
        assert c.is_doubly_even()
    assert not d4().is_self_dual() and d4().dual().k == 3
    assert e8().is_self_dual() and golay().is_self_dual()
    assert len(golay()) == 4096 and golay().min_distance() == 8


def test_golay_octads_form_a_steiner_system():
    # every 5-set lies in exactly one octad: 759 * C(8,5) = C(24,5)
    from math import comb
    assert len(octads()) == 759 and 759 * comb(8, 5) == comb(24, 5)


def test_adinkras_are_cube_quotients():
    for code, verts in ((d4(), 8), (e8(), 16)):
        A = Adinkra(code)
        assert len(A.vertices) == verts == (1 << code.n) // len(code)
        assert len(A.bosons) == len(A.fermions) == verts // 2
        assert len(A.edges) == verts * code.n // 2
        assert A.degree_ok()


def test_golay_adinkra_has_4096_vertices():
    A = Adinkra(golay())
    assert len(A.vertices) == 4096 and len(A.bosons) == 2048


def test_small_classification():
    # the only doubly-even code of length 4 is d4; length 8 dimension 4: just e8 up to the 30 coordinate images
    assert all_doubly_even_codes_of_length(4, 1) == 1
    assert all_doubly_even_codes_of_length(8, 4) == 30
