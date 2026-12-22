import pytest

from primeknots.hecke import (agrees, apply_hecke, apply_u2, build_table, check_table_against_exact,
                              hecke_block, integrality_slack, u2_matrix, vector)
from primeknots.ramond import v2


@pytest.fixture(scope="module")
def table():
    return build_table(14)


def test_table_matches_exact(table):
    assert check_table_against_exact(table, 1500)


def test_u2_matrix_is_integral():
    a = u2_matrix()
    assert a[(1, 1)] == 24 and a[(1, 2)] == 2048          # c(2m) = 24 c(m) + 2^11 c_2(m) ... mod 2^56
    assert all(isinstance(v, int) for v in a.values())


def test_doubling_propagates(table):
    for m in (3, 5, 7, 9, 15, 21, 45, 63):
        cv = vector(table, m)
        for a in range(1, 6):
            cv = apply_u2(cv)
            assert agrees(cv, table, m << a)


def test_hecke_blocks_propagate(table):
    for p in (3, 5, 7, 11, 13):
        C = hecke_block(p, table)
        assert integrality_slack(C) >= 0
        for m in (1, 2, 4, 5, 8, 17, 31):
            if m % p:
                assert agrees(apply_hecke(C, p, vector(table, m)), table, p * m)


def test_valuation_doubling_law(table):
    c = table[0]
    for n in range(1, 2000):
        assert v2(int(c[2 * n])) == v2(int(c[n])) + 3
