from primeknots.ramond import (check_theorem_C, check_theorem_E, faber_data, ramond_coefficients,
                               t_coefficients, v2)


def test_t_coefficients():
    c = t_coefficients(12)
    assert c[:9] == [0, 1, 24, 300, 2624, 18126, 105504, 538296, 2471424]
    assert [v2(c[n]) for n in range(1, 13)] == [0, 3, 2, 6, 1, 5, 3, 9, 0, 4, 2, 8]


def test_faber_data():
    beta, E = faber_data(5)
    assert [E[k][0] for k in range(1, 6)] == [1, 48, 900, 10495, 90583]
    assert all(E[k][-1] == 1 for k in E)
    assert beta[1] == 24 and beta[2] == 24


def test_theorem_C_and_E_to_2000():
    c = t_coefficients(2000)
    h = ramond_coefficients(6, 2000)
    assert check_theorem_C(c)
    ok, fails = check_theorem_E(h, c)
    assert ok and fails == []


def test_h2_is_2_13_times_c_2n():
    c = t_coefficients(400)
    h = ramond_coefficients(2, 200)
    assert all(h[2][n] == 8192 * c[2 * n] for n in range(1, 201))
