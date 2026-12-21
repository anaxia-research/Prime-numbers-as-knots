from itertools import permutations

import pytest

from primeknots.arithmetic import legendre, primes_1_mod_4
from primeknots.redei import _first_solution, borromean_triples, conic_solutions, milnor_mod2, redei_symbol


def test_known_borromean_triples():
    # D. Vogel's example, and the example of arXiv:2301.11643
    assert redei_symbol(13, 61, 937) == -1
    assert redei_symbol(5, 41, 61) == -1
    assert milnor_mod2(13, 61, 937) == {"mu(12)": 0, "mu(13)": 0, "mu(23)": 0, "mu(123)": 1}


def test_conic_solutions_satisfy_the_normalization():
    for p1, p2 in [(13, 61), (5, 29), (5, 41), (29, 109)]:
        for x, y, z in conic_solutions(p1, p2, limit=20):
            assert x * x - p1 * y * y - p2 * z * z == 0
            assert y % 2 == 0 and (x - y) % 4 == 1


def _admissible(limit):
    ps = primes_1_mod_4(limit)
    out = []
    for i, a in enumerate(ps):
        for j in range(i + 1, len(ps)):
            for k in range(j + 1, len(ps)):
                b, c = ps[j], ps[k]
                if legendre(a, b) == legendre(a, c) == legendre(b, c) == 1:
                    out.append((a, b, c))
    return out


def test_symbol_does_not_depend_on_the_solution():
    for p1, p2, p3 in _admissible(300)[:60]:
        vals = {redei_symbol(p1, p2, p3, s) for s in conic_solutions(p1, p2, limit=15) if s[2] % p3}
        assert len(vals) == 1


def test_redei_reciprocity_symmetry():
    # the Redei symbol is symmetric in its three arguments (Redei; Stevenhagen, arXiv:1806.06250)
    for t in _admissible(400)[:120]:
        assert len({redei_symbol(*q) for q in permutations(t)}) == 1


def test_borromean_list_contains_vogel_example():
    assert (13, 61, 937) in set(borromean_triples(1000))


def test_against_pari_splitting():
    cypari2 = pytest.importorskip("cypari2")
    pari = cypari2.Pari()
    from primeknots.redei import redei_quartic

    for p1, p2, p3 in _admissible(300)[:40]:
        _, coeffs = redei_quartic(p1, p2)
        nf = pari.nfinit(pari(f"t^4 + ({coeffs[2]})*t^2 + ({coeffs[4]})"))
        degrees = [int(P[3]) for P in pari.idealprimedec(nf, p3)]
        splits = degrees == [1, 1, 1, 1]
        assert redei_symbol(p1, p2, p3) == (1 if splits else -1)
