"""L-functions of prime knots and links, and numerical tests of the Riemann hypothesis for them.

The linking L-function of a knot.  For an odd prime p, the signs (-1)^lk2(p, q) over all primes q
are the values of the quadratic character chi_p = (p*/.) of conductor p.  So the generating
Euler product of the linking numbers of the knot p,

    L_p(s) = prod_q (1 - (-1)^lk2(p,q) q^-s)^-1        (q = 2 via the Kronecker symbol),

is the Dirichlet L-function L(s, chi_p): the knot p "knows" an L-function, and the generalized
Riemann hypothesis for it is a statement about how the knot p links with all the others.

The Redei L-function of a pair.  For a pairwise unlinked pair (p1, p2), Redei's D4 field K has a
two-dimensional irreducible Artin representation rho, and L(s, rho) = zeta_F(s) / zeta_k1(s),
where F = Q(sqrt theta) is the quartic subfield and k1 = Q(sqrt p1).  Its conductor is p1 p2.
The Redei symbols [p1, p2, p3] for varying p3 are governed by Chebotarev's theorem in K, whose
error term is controlled by the zeros of L(s, rho) and of the quadratic L-functions.

Tests provided (numerical, finite: they verify, they do not prove):
  * zeros_on_line    - zeros of the Hardy function on the critical line up to height T (PARI);
  * zero_count       - the number N(T) of zeros with 0 < Im s < T in the critical strip, by the
                       argument principle (Backlund's method);
  * verify_rh        - all zeros with 0 < Im s < T lie on the line and are simple iff the two agree;
  * partial Euler products in the critical strip (the "treat a divergent Euler product as if it
    converged" experiment) compared with the analytically continued value.
PARI/GP is used through cypari2 when it is installed; mpmath is used otherwise for values.
"""
from __future__ import annotations

import cmath
import math
from typing import Dict, List, Optional

import mpmath

from .arithmetic import kronecker, p_star, primes_up_to
from .redei import redei_quartic

try:  # optional dependency
    import cypari2

    _pari = cypari2.Pari()
    try:
        _pari.allocatemem(512 * 10**6, silent=True)
    except TypeError:  # older cypari2
        _pari.allocatemem(512 * 10**6)
except Exception:  # pragma: no cover
    _pari = None


def have_pari() -> bool:
    return _pari is not None


# --------------------------------------------------------------------------- characters

def linking_character(p: int):
    """q -> (p*/q), the Kronecker character of conductor p; (-1)^lk2(p, q) for odd primes q != p."""
    d = p_star(p)
    return lambda n: kronecker(d, n)


def euler_product_partial(p: int, s: complex, X: int) -> complex:
    """prod_{q <= X} (1 - chi_p(q) q^-s)^-1 in mpmath precision."""
    chi = linking_character(p)
    s = mpmath.mpc(s)
    prod = mpmath.mpc(1)
    for q in primes_up_to(X):
        c = chi(q)
        if c:
            prod /= 1 - c * mpmath.power(q, -s)
    return complex(prod)


def L_value(p: int, s: complex) -> complex:
    """L(s, chi_p), analytically continued."""
    if _pari is not None:
        return complex(_pari.lfun(_pari.lfuncreate(p_star(p)), s))
    chi = linking_character(p)
    return complex(mpmath.dirichlet(s, [chi(n) for n in range(p)]))


# --------------------------------------------------------------------------- PARI L-data

def linking_L(p: int):
    """PARI L-function data of L(s, chi_p)."""
    _need_pari()
    return _pari.lfuncreate(p_star(p))


def redei_L(p1: int, p2: int):
    """PARI L-function data of the 2-dimensional Artin L-function of Redei's D4 field."""
    _need_pari()
    (_x, _y, _z), coeffs = redei_quartic(p1, p2)
    t = _pari("'t")
    F = sum(c * t ** (4 - i) for i, c in enumerate(coeffs))
    zF = _pari.lfuncreate(F)
    zk = _pari.lfuncreate(_pari("x^2") - p1)
    return _pari.lfundiv(zF, zk)


def _need_pari():
    if _pari is None:
        raise RuntimeError("this function needs PARI/GP through the cypari2 package")


def L_params(L) -> Dict[str, object]:
    N, k, vga = _pari.lfunparams(L)
    return {"conductor": int(N), "k": int(k), "gamma_shifts": [float(v) for v in vga]}


def zeros_on_line(L, T: float) -> List[float]:
    """Ordinates 0 < gamma <= T of the zeros of L on the critical line (sign changes of the
    Hardy function, refined by PARI)."""
    _need_pari()
    return [float(z) for z in _pari.lfunzeros(L, T)]


def zero_count(L, T: float, step: float = 0.02) -> float:
    """N(T), the number of zeros with 0 < Im s < T in the critical strip, by the argument principle.

    PARI normalizes L with weight k, so the functional equation relates s and k - s and the critical
    line is Re s = c = k/2 (c = 1/2 for Dirichlet and Artin L-functions, c = 1 for elliptic curves).
    For a self-dual L with Lambda(s) = N^(s/2) prod_j Gamma_R(s + mu_j) L(s), the zeros in the box
    0 < Im s < T are counted by the change of arg Lambda along the path
    c + 3/2 -> c + 3/2 + iT -> c + iT, divided by pi (the other half of the box contributes the same
    by the functional equation).  The gamma part is explicit; the change of arg L is followed
    numerically with steps of length `step`.  The result should be within numerical error of an
    integer when no zero has ordinate T.
    """
    _need_pari()
    prm = L_params(L)
    N, mus, k = prm["conductor"], prm["gamma_shifts"], prm["k"]
    c = k / 2
    s0 = c + 1.5
    sdom = _pari(f"[{c + 0.75}, 0.8, {T + 1}]")
    Li = _pari.lfuninit(L, sdom)
    theta = 0.5 * T * math.log(N)
    for mu in mus:
        theta += float(mpmath.im(mpmath.loggamma((c + mu + 1j * T) / 2))) - 0.5 * T * math.log(math.pi)
    path = []
    n1 = max(2, int(T / step))
    path += [complex(s0, T * j / n1) for j in range(n1 + 1)]
    n2 = max(2, int(1.5 / step))
    path += [complex(s0 - 1.5 * j / n2, T) for j in range(1, n2 + 1)]
    arg_total, prev = 0.0, None
    for s in path:
        v = complex(_pari.lfun(Li, s))
        a = cmath.phase(v)
        if prev is not None:
            d = a - prev
            d = (d + math.pi) % (2 * math.pi) - math.pi
            arg_total += d
        prev = a
    return (theta + arg_total) / math.pi


def verify_rh(L, T: float, step: float = 0.02) -> Dict[str, object]:
    """Zeros on the line versus N(T).  Equality means: every zero with 0 < Im s < T is on the
    critical line and is simple (a numerical verification, not a proof)."""
    zs = zeros_on_line(L, T)
    N = zero_count(L, T, step)
    return {
        "T": T,
        "zeros_on_line": len(zs),
        "N(T)": N,
        "N(T) rounded": round(N),
        "verified": abs(N - round(N)) < 0.1 and round(N) == len(zs),
        "first_zeros": zs[:5],
    }


# --------------------------------------------------------------------------- strip -> sphere

def strip_to_disc(s: complex, scale: float = 0.1) -> complex:
    """Cayley map of the s-plane: u = scale (s - 1/2), w = (u - 1)/(u + 1).

    It sends the critical line Re s = 1/2 onto the unit circle (s = 1/2 to w = -1 and the point at
    infinity to w = 1), the half plane Re s > 1/2 into the unit disc, and the critical strip onto
    the crescent between the images of Re s = 0 and Re s = 1, two circles tangent at w = 1.
    """
    u = scale * (s - 0.5)
    return (u - 1) / (u + 1)


def disc_to_sphere(w: complex):
    """Inverse stereographic projection to the unit sphere; the unit circle goes to the equator."""
    d = abs(w) ** 2 + 1
    return (2 * w.real / d, 2 * w.imag / d, (abs(w) ** 2 - 1) / d)


def strip_to_sphere(s: complex, scale: float = 0.1):
    """The critical strip placed in the 2-sphere: the critical line becomes the equator, Re s > 1/2
    the southern cap, and every ordinate, however large, a point of the closed sphere (the point at
    infinity is the point (1, 0, 0) of the equator).  The Riemann hypothesis for an L-function says
    exactly that its nontrivial zeros are mapped to the equator."""
    return disc_to_sphere(strip_to_disc(s, scale))


def strip_area_on_sphere(scale: float = 0.1, a: float = 0.5) -> float:
    """Exact area, on the unit sphere, of the image of the band |Re s - 1/2| < a under strip_to_sphere.

    With b = scale * a, the line Re s = 1/2 + a goes to the circle |w - b/(1+b)| = 1/(1+b), whose
    image on the sphere bounds a cap of angular radius pi/2 - arctan(b), hence of area
    2 pi (1 - b / sqrt(1 + b^2)); the line Re s = 1/2 - a gives the reflected cap.  The band is the
    rest of the sphere:

        area = 4 pi - 2 * 2 pi (1 - b / sqrt(1 + b^2)) = 4 pi b / sqrt(1 + b^2).

    For the critical strip (a = 1/2) this is 4 pi c / sqrt(4 + c^2) with c = scale.  The critical
    line itself (a -> 0) has area 0: it is the equator.
    """
    b = scale * a
    return 4 * math.pi * b / math.sqrt(1 + b * b)


def strip_area_monte_carlo(scale: float = 0.1, a: float = 0.5, n: int = 200000, seed: int = 0) -> float:
    """Monte Carlo check of strip_area_on_sphere: sample the sphere uniformly, pull back to s."""
    import numpy as np

    rng = np.random.default_rng(seed)
    v = rng.normal(size=(n, 3))
    v /= np.linalg.norm(v, axis=1, keepdims=True)
    x, y, z = v.T
    w = (x + 1j * y) / (1 - z)          # stereographic projection from the north pole
    u = (1 + w) / (1 - w)               # inverse Cayley map
    s_re = 0.5 + u.real / scale
    inside = np.abs(s_re - 0.5) < a
    return 4 * math.pi * inside.mean()
