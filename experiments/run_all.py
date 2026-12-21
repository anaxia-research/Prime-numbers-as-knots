"""Reproduce every figure and table of the README.

    python experiments/run_all.py            # about two minutes on a laptop; PARI parts need cypari2

Outputs go to figures/ and experiments/output/.
"""
from __future__ import annotations

import math
import os
import sys
import time
from itertools import combinations

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, ROOT)

from primeknots import draw  # noqa: E402
from primeknots.arithmetic import jacobi, kronecker, legendre, primes_1_mod_4, primes_up_to  # noqa: E402
from primeknots.gauss import linking_matrix_of_curves  # noqa: E402
from primeknots.geometry import max_radius, prime_link  # noqa: E402
from primeknots.lfunctions import (have_pari, strip_area_monte_carlo, strip_area_on_sphere,  # noqa: E402
                                   zeros_on_line)
from primeknots.linking import linking_matrix  # noqa: E402
from primeknots.redei import admissible_partners, borromean_triples  # noqa: E402

FIG = os.path.join(ROOT, "figures")
OUT = os.path.join(HERE, "output")
os.makedirs(FIG, exist_ok=True)
os.makedirs(OUT, exist_ok=True)


def log(fh, *a):
    line = " ".join(str(x) for x in a)
    print(line)
    fh.write(line + "\n")


def knots_and_links(fh):
    log(fh, "== 1. Primes as a link in a ball ==")
    ps = primes_1_mod_4(61)
    curves = prime_link(ps)
    L, C = linking_matrix(ps), np.abs(linking_matrix_of_curves(curves))
    log(fh, "primes:", ps)
    log(fh, "max distance from the centre:", round(max_radius(curves), 4))
    log(fh, "linking numbers of the curves equal the Legendre-symbol prediction:", bool((L == C).all()))
    log(fh, "prefix stable (first n-1 curves unchanged):",
        all(np.array_equal(a, b) for a, b in zip(prime_link(ps[:-1]), curves)))
    draw.prime_link_figure(ps, os.path.join(FIG, "prime_link.png"))
    draw.borromean_figure(os.path.join(FIG, "borromean_primes.png"))
    draw.residue_clocks_figure(os.path.join(FIG, "residue_clocks.png"))
    draw.linking_matrix_figure(primes_1_mod_4(200), os.path.join(FIG, "linking_matrix.png"))


def borromean(fh):
    log(fh, "\n== 2. Borromean primes ==")
    t = time.time()
    bt = list(borromean_triples(1000))
    ps = primes_1_mod_4(1000)
    unlinked = sum(1 for a, b, c in combinations(ps, 3)
                   if legendre(a, b) == 1 and legendre(a, c) == 1 and legendre(b, c) == 1)
    log(fh, f"primes = 1 mod 4 up to 1000: {len(ps)}; triples: {math.comb(len(ps), 3)}")
    log(fh, f"pairwise unlinked triples: {unlinked}; Borromean triples: {len(bt)} "
            f"(fraction {len(bt) / unlinked:.4f} of the pairwise unlinked ones; Chebotarev predicts 1/2)")
    log(fh, "first ten:", bt[:10], f"({time.time() - t:.1f} s)")
    log(fh, "(13, 61, 937) is Borromean:", (13, 61, 937) in bt)
    for X in (10**4, 10**5):
        r = admissible_partners(13, 61, X)
        n = r["plus"] + r["minus"]
        log(fh, f"partners p3 <= {X} of (13, 61): [13,61,p3]=+1: {r['plus']}, -1: {r['minus']}, "
                f"discrepancy {r['discrepancy']} = {r['discrepancy'] / math.sqrt(X):+.3f} sqrt(X), "
                f"fraction -1: {r['minus'] / n:.4f}")


def chi_values(d, qs):
    return np.array([jacobi(d, int(q)) if q % 2 else (0 if d % 2 == 0 else (1 if d % 8 in (1, 7) else -1))
                     for q in qs], dtype=float)


def linking_bias(fh):
    log(fh, "\n== 3. How each knot links with all primes: S_p(X) = sum_{q<=X} (-1)^lk2(p,q) ==")
    qs = np.array([q for q in primes_up_to(2 * 10**6) if q > 2])
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(9, 5))
    for k, p in enumerate((5, 13, 29, 61)):
        chi = chi_values(p, qs)
        chi[qs == p] = 0
        S = np.cumsum(chi)
        ax.plot(qs, S / np.sqrt(qs), lw=0.8, color=draw.PALETTE[k], label=f"p = {p}")
        i = len(qs) - 1
        frac = (chi[: i + 1] == -1).sum() / (chi[: i + 1] != 0).sum()
        log(fh, f"p = {p}: X = {qs[i]}, linked fraction {frac:.5f}, S_p(X)/sqrt(X) = {S[i] / math.sqrt(qs[i]):+.3f}, "
                f"max |S_p(x)|/(sqrt(x) log x) over 10^4 <= x <= X: {np.max((np.abs(S) / (np.sqrt(qs) * np.log(qs)))[qs >= 10**4]):.3f}")
    ax.set_xscale("log"); ax.axhline(0, color="k", lw=0.5)
    ax.set_xlabel("X"); ax.set_ylabel("S_p(X) / sqrt(X)")
    ax.set_title("Linked minus unlinked partners of the knot p, scaled by sqrt(X)\n"
                 "GRH for L(s, chi_p) gives |S_p(X)| = O(sqrt(X) log X)")
    ax.legend()
    fig.savefig(os.path.join(FIG, "linking_bias.png"), dpi=150, bbox_inches="tight")
    plt.close(fig)


def euler_products(fh):
    log(fh, "\n== 4. Partial Euler products inside the critical strip ==")
    import matplotlib.pyplot as plt
    import mpmath
    qs = np.array(primes_up_to(10**6), dtype=float)
    p = 13
    chi = chi_values(p, qs.astype(int))
    fig, axs = plt.subplots(1, 2, figsize=(13, 5))
    for k, sigma in enumerate((0.55, 0.75, 1.0)):
        s = complex(sigma, 10.0)
        logs = -np.log(1 - chi * qs ** (-s))
        P = np.exp(np.cumsum(logs))
        Ls = complex(mpmath.dirichlet(s, [kronecker(13, n) if n else 0 for n in range(13)]))
        err = np.abs(P - Ls) / abs(Ls)
        axs[0].plot(qs, err, lw=0.7, color=draw.PALETTE[k], label=f"sigma = {sigma}")
        log(fh, f"L(s, chi_13), s = {sigma}+10i: relative error of the product over primes <= 10^4, 10^5, 10^6: "
                + ", ".join(f"{err[np.searchsorted(qs, X) - 1]:.2e}" for X in (10**4, 10**5, 10**6)))
    axs[0].set_xscale("log"); axs[0].set_yscale("log"); axs[0].legend()
    axs[0].set_title("|prod_{q<=X} (1 - chi_13(q) q^-s)^-1 - L(s, chi_13)| / |L(s, chi_13)|, t = 10")
    for k, sigma in enumerate((0.75, 1.5)):
        s = complex(sigma, 10.0)
        P = np.exp(np.cumsum(-np.log(1 - qs ** (-s))))
        z = complex(mpmath.zeta(s))
        axs[1].plot(qs, np.abs(P) / abs(z), lw=0.7, color=draw.PALETTE[k + 3], label=f"zeta, sigma = {sigma}")
        log(fh, f"zeta(s), s = {sigma}+10i: |partial product| / |zeta(s)| at X = 10^6: {abs(P[-1]) / abs(z):.4f}")
    axs[1].set_xscale("log"); axs[1].axhline(1, color="k", lw=0.5); axs[1].legend()
    axs[1].set_title("zeta: the Euler product does not converge inside the strip")
    fig.savefig(os.path.join(FIG, "euler_products.png"), dpi=150, bbox_inches="tight")
    plt.close(fig)


def rh_tests(fh):
    log(fh, "\n== 5. Zeros on the critical line, checked against the argument principle ==")
    if not have_pari():
        log(fh, "cypari2 is not installed: skipped")
        return {}
    from primeknots.lfunctions import _pari, linking_L, redei_L, verify_rh

    rows = []
    for p in (5, 13, 17, 29, 37, 41, 53, 61, 937):
        rows.append((f"linking L-function of the knot {p} (degree 1, conductor {p})", linking_L(p), 50))
    for p1, p2 in ((13, 61), (5, 29), (5, 41)):
        rows.append((f"Redei Artin L-function of ({p1}, {p2}) (degree 2, conductor {p1 * p2})", redei_L(p1, p2), 30))
    E = _pari("ellinit([0,-1,1,-10,-20])")
    rows.append(("L(s, 11a1) (degree 2, conductor 11)", _pari.lfuncreate(E), 50))
    rows.append(("L(s, Sym^2 11a1) (degree 3, conductor 121)", _pari.lfunsympow(E, 2), 30))
    rows.append(("Jacobian of y^2 + (x^3+1) y = x^2 + x (abelian surface, degree 4, conductor 249)",
                 _pari("lfungenus2([x^2+x, x^3+1])"), 20))
    zero_sets = {}
    for name, L, T in rows:
        t = time.time()
        r = verify_rh(L, T)
        log(fh, f"{name}: T = {T}, zeros on the line = {r['zeros_on_line']}, N(T) = {r['N(T)']:.6f}, "
                f"all zeros with 0 < Im s < T on the line and simple: {r['verified']} ({time.time() - t:.1f} s)")
        for key, label in (("knot 13 ", "L(s, chi_13): knot 13"), ("knot 61 ", "L(s, chi_61): knot 61"),
                           ("knot 937 ", "L(s, chi_937): knot 937"), ("(13, 61)", "Redei L(s, rho) of (13, 61)")):
            if key in name:
                zero_sets[label] = zeros_on_line(L, 40)
    draw.zeros_on_sphere_figure(zero_sets, os.path.join(FIG, "zeros_on_sphere.png"))
    return zero_sets


def strip_area(fh):
    log(fh, "\n== 6. The critical strip inside the sphere: exact area ==")
    for c in (0.05, 0.1, 0.5, 1.0):
        log(fh, f"scale c = {c}: exact area 4 pi c / sqrt(4 + c^2) = {strip_area_on_sphere(c):.6f}, "
                f"Monte Carlo {strip_area_monte_carlo(c, n=400000):.6f}  (sphere area 4 pi = {4 * math.pi:.6f})")


if __name__ == "__main__":
    with open(os.path.join(OUT, "results.txt"), "w") as fh:
        knots_and_links(fh)
        borromean(fh)
        linking_bias(fh)
        euler_products(fh)
        rh_tests(fh)
        strip_area(fh)
