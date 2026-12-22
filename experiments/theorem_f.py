"""Reproduce Theorem F (the 2-adic comparison fails at n = 2 * 73727 * 1163263).

    python experiments/theorem_f.py            # L = 21, a few minutes with gmpy2 installed
    python experiments/theorem_f.py --L 14     # quick self-check of the table only

Writes output/theorem_f.txt.
"""
import argparse
import os
import sys
import time

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
from primeknots.hecke import build_table, check_table_against_exact, witness  # noqa: E402

ap = argparse.ArgumentParser()
ap.add_argument("--L", type=int, default=21)
args = ap.parse_args()
t0 = time.time()
table = build_table(args.L, verbose=True)
lines = [f"table of c_r(n) mod 2^64, r <= 8, n < 2^{args.L}: built in {time.time() - t0:.0f} s",
         f"agrees with exact coefficients for n <= 2000: {check_table_against_exact(table)}"]
if args.L >= 21:
    for k, v in witness(table).items():
        lines.append(f"{k}: {v}")
else:
    lines.append("Theorem F needs --L 21; only the table check was run.")
os.makedirs(os.path.join(os.path.dirname(__file__), "..", "output"), exist_ok=True)
out = os.path.join(os.path.dirname(__file__), "..", "output", "theorem_f.txt")
open(out, "w").write("\n".join(lines) + "\n")
print("\n".join(lines))
