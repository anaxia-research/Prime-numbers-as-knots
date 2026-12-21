"""Command line:  python -m primeknots <command> ...

  link 5 13 29 37          mod-2 linking matrix of the primes
  redei 13 61 937          Redei symbol and mod-2 Milnor invariants of a triple
  borromean 1000           Borromean triples with all primes <= 1000
  draw 5 13 17 29 -o f.png the primes as a link in a ball (PNG)
  rh 13 --T 30             verify the Riemann hypothesis for L(s, chi_13) up to height T (needs cypari2)
  dictionary               the knots-and-primes dictionary
"""
from __future__ import annotations

import argparse

from . import dictionary
from .linking import linking_matrix
from .redei import borromean_triples, milnor_mod2, redei_symbol


def main(argv=None) -> None:
    ap = argparse.ArgumentParser(prog="primeknots", description="Primes as knots (arithmetic topology).")
    sub = ap.add_subparsers(dest="cmd", required=True)
    a = sub.add_parser("link"); a.add_argument("primes", type=int, nargs="+")
    a = sub.add_parser("redei"); a.add_argument("primes", type=int, nargs=3)
    a = sub.add_parser("borromean"); a.add_argument("limit", type=int)
    a = sub.add_parser("draw"); a.add_argument("primes", type=int, nargs="+"); a.add_argument("-o", default="prime_link.png")
    a = sub.add_parser("rh"); a.add_argument("p", type=int); a.add_argument("--T", type=float, default=30.0)
    sub.add_parser("dictionary")
    args = ap.parse_args(argv)

    if args.cmd == "link":
        L = linking_matrix(args.primes)
        w = max(len(str(p)) for p in args.primes) + 1
        print(" " * w + "".join(f"{p:>{w}}" for p in args.primes))
        for p, row in zip(args.primes, L):
            print(f"{p:>{w}}" + "".join(f"{v:>{w}}" for v in row))
    elif args.cmd == "redei":
        p1, p2, p3 = args.primes
        print(f"[{p1}, {p2}, {p3}] = {redei_symbol(p1, p2, p3)}")
        print(milnor_mod2(p1, p2, p3))
    elif args.cmd == "borromean":
        n = 0
        for t in borromean_triples(args.limit):
            print(*t)
            n += 1
        print(f"# {n} Borromean triples with all primes <= {args.limit}")
    elif args.cmd == "draw":
        from .draw import prime_link_figure
        prime_link_figure(args.primes, args.o)
        print("wrote", args.o)
    elif args.cmd == "rh":
        from .lfunctions import linking_L, verify_rh
        print(verify_rh(linking_L(args.p), args.T))
    elif args.cmd == "dictionary":
        dictionary.show()


if __name__ == "__main__":
    main()
