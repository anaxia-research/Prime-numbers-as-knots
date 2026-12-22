import random

from primeknots.modular import L, Rm, dedekind_sum, from_word, mul, rademacher, trefoil_linking, word_count
from fractions import Fraction

S, Sinv, T, Tinv = ((0, -1), (1, 0)), ((0, 1), (-1, 0)), ((1, 1), (0, 1)), ((1, -1), (0, 1))


def test_dedekind_sums():
    assert dedekind_sum(1, 3) == Fraction(1, 18) and dedekind_sum(2, 3) == Fraction(-1, 18)
    assert dedekind_sum(1, 5) == Fraction(1, 5)
    # reciprocity: s(h,k) + s(k,h) = -1/4 + (h/k + k/h + 1/(hk))/12
    for h, k in ((3, 7), (5, 11), (7, 10)):
        assert dedekind_sum(h, k) + dedekind_sum(k, h) == Fraction(-1, 4) + (Fraction(h, k) + Fraction(k, h) + Fraction(1, h * k)) / 12


def test_rademacher_generators():
    assert rademacher(T) == 1 and rademacher(S) == 0


def test_linking_is_a_class_function_equal_to_word_count():
    random.seed(0)
    for _ in range(200):
        word = "".join(random.choice("LR") for _ in range(random.randint(2, 9)))
        A = from_word(word)
        if A[0][0] + A[1][1] <= 2:
            continue
        lk = trefoil_linking(A)
        assert lk == word_count(A) == word.count("R") - word.count("L")
        B = A
        for g, gi in random.choices([(S, Sinv), (T, Tinv), (Sinv, S), (Tinv, T)], k=5):
            B = mul(mul(g, B), gi)
        assert trefoil_linking(B) == lk


def test_example():
    assert trefoil_linking(from_word("RRL")) == 1 and trefoil_linking(from_word("RLL")) == -1
