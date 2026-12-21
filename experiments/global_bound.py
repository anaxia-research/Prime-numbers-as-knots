"""A global, uniform check over many knots at once.

For every odd prime p <= P and every prime x in [10^3, X], compute
    R_p(x) = |S_p(x)| / (sqrt(x) log(p x)),   S_p(x) = sum_{q <= x} (-1)^lk2(p, q),
and report sup_{p, x} R_p(x).  GRH for all the L(s, chi_p) implies R_p(x) <= C for an absolute C.
This is a finite measurement of C, not a proof of a bound.

    python experiments/global_bound.py [P] [X]
"""
import math
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from primeknots.arithmetic import primes_up_to  # noqa: E402

P = int(sys.argv[1]) if len(sys.argv) > 1 else 2000
X = int(sys.argv[2]) if len(sys.argv) > 2 else 10**7
t0 = time.time()
qs = np.array(primes_up_to(X), dtype=np.int64)
logq, sq = np.log(qs.astype(float)), np.sqrt(qs.astype(float))
mask = qs >= 1000
best = (0.0, None, None)
worst_by_p = []
for p in primes_up_to(P)[1:]:
    # (p*/q) = (q/p) for odd q != p (quadratic reciprocity); q = 2 by the Kronecker symbol
    table = np.full(p, -1, dtype=np.int8)
    table[(np.arange(1, p) ** 2) % p] = 1
    table[0] = 0
    chi = table[qs % p].astype(np.int64)
    pstar = p if p % 4 == 1 else -p
    chi[0] = 1 if pstar % 8 in (1, 7) else -1   # q = 2
    S = np.cumsum(chi)
    R = np.abs(S) / (sq * (logq + math.log(p)))
    i = int(np.argmax(np.where(mask, R, 0)))
    worst_by_p.append((float(R[i]), p, int(qs[i])))
    if R[i] > best[0]:
        best = (float(R[i]), p, int(qs[i]))
worst_by_p.sort(reverse=True)
print(f"knots p: all {len(worst_by_p)} odd primes <= {P}; heights x: primes in [10^3, {X}]")
print(f"sup R_p(x) = {best[0]:.4f}, attained at p = {best[1]}, x = {best[2]}")
print("largest five:", [(round(r, 4), p, x) for r, p, x in worst_by_p[:5]])
print("median over p of sup_x R_p(x):", round(float(np.median([r for r, _, _ in worst_by_p])), 4))
print(f"({time.time() - t0:.1f} s)")
