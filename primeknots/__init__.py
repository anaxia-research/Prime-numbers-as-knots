"""primeknots: primes as knots, after Mazur's analogy (arithmetic topology).

    >>> from primeknots import lk2, redei_symbol
    >>> lk2(5, 13), lk2(5, 29)          # 5 is not a square mod 13, but is one mod 29
    (1, 0)
    >>> redei_symbol(13, 61, 937)       # the Borromean primes
    -1
"""
from .arithmetic import is_prime, jacobi, kronecker, legendre, p_star, primes_1_mod_4, primes_up_to, sqrt_mod
from .linking import linked, linking_matrix, linking_statistics, lk2, reciprocity_defect
from .redei import borromean_triples, conic_solutions, is_borromean, milnor_mod2, redei_symbol

__version__ = "0.1.0"

__all__ = [
    "is_prime", "jacobi", "kronecker", "legendre", "p_star", "primes_1_mod_4", "primes_up_to", "sqrt_mod",
    "linked", "linking_matrix", "linking_statistics", "lk2", "reciprocity_defect",
    "borromean_triples", "conic_solutions", "is_borromean", "milnor_mod2", "redei_symbol",
]
