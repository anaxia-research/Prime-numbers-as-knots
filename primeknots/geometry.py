"""Explicit curves: Hopf link, Borromean rings, and the primes as a link confined in a ball.

The main construction, ``prime_link``, places one unknotted polygon for each prime inside the
unit ball so that two polygons are linked (linking number 1) exactly when the primes are linked
in the sense of ``linking.lk2``.  It is *prefix stable*: the polygon of the k-th prime depends
only on the first k primes, so the curves for the first n primes never change when more primes
are added.  The union over all primes is therefore one well-defined configuration, confined in
the ball of radius 0.8, in which every finite set of primes is a genuine link with the
prescribed mod-2 linking numbers.

Layout (all lengths in units of the ball radius):
  * prime number k (k = 0, 1, 2, ...) is a circle of radius R = 0.5 in the horizontal plane
    z_k = -0.45 + 0.9 (1 - 2^-k); the levels increase to 0.45 and never collide;
  * an unordered pair {i, j}, i < j, owns the angular sector number n = j(j-1)/2 + i, an interval
    of length w_n = 2.5/(n+1)^2 followed by a gap w_n/2; the sectors are packed from angle 0
    and their total length is below 2 pi (sum of 3.75/(n+1)^2 = 3.75 pi^2/6 < 2 pi);
  * if p_i and p_j are linked, the circle of p_j gets a "finger" inside sector n: it leaves its
    circle, descends outside radius R to just above level z_i, passes over the wire of p_i,
    goes down inside radius R through the flat disc bounded by p_i, returns under the wire,
    and climbs back outside radius R.  The finger meets the disc of p_i once and no other disc,
    so lk(p_i, p_j) = 1, and every other linking number is unchanged.
The heights of the finger are z_i +- b_i with b_i = 0.9 * 2^-(i+3), smaller than half the gaps
between levels, and its radial excursions are R +- a with a = 0.06.  Every point lies within
distance 0.8 of the origin.
"""
from __future__ import annotations

from typing import List, Sequence

import numpy as np

from .linking import lk2

R_CIRCLE = 0.5
A_FINGER = 0.06


def circle(center=(0, 0, 0), radius=1.0, normal=(0, 0, 1), n=200) -> np.ndarray:
    normal = np.asarray(normal, float)
    normal /= np.linalg.norm(normal)
    a = np.array([1.0, 0, 0]) if abs(normal[0]) < 0.9 else np.array([0, 1.0, 0])
    u = np.cross(normal, a)
    u /= np.linalg.norm(u)
    v = np.cross(normal, u)
    t = np.linspace(0, 2 * np.pi, n, endpoint=False)
    return np.asarray(center) + radius * (np.outer(np.cos(t), u) + np.outer(np.sin(t), v))


def hopf_link(n=200) -> List[np.ndarray]:
    return [circle((0, 0, 0), 1.0, (0, 0, 1), n), circle((1, 0, 0), 1.0, (0, 1, 0), n)]


def borromean_rings(n=300, scale=0.3) -> List[np.ndarray]:
    """Three ellipses in orthogonal planes; pairwise unlinked, together not unlinked."""
    t = np.linspace(0, 2 * np.pi, n, endpoint=False)
    c, s = np.cos(t), np.sin(t)
    z = np.zeros_like(t)
    return [scale * np.stack([2 * c, s, z], 1),
            scale * np.stack([z, 2 * c, s], 1),
            scale * np.stack([s, z, 2 * c], 1)]


def level(k: int) -> float:
    return -0.45 + 0.9 * (1 - 2.0 ** (-k))


def finger_depth(k: int) -> float:
    return 0.9 * 2.0 ** (-(k + 3))


def sector(i: int, j: int):
    """Angular sector (start, width) owned by the pair i < j; depends on (i, j) only."""
    n = j * (j - 1) // 2 + i
    start = sum(1.5 * 2.5 / (m + 1) ** 2 for m in range(n))
    return start, 2.5 / (n + 1) ** 2


def _cyl(r, th, z):
    return np.array([r * np.cos(th), r * np.sin(th), z])


def _arc(r, th0, th1, z, pts_per_rad=60):
    m = max(2, int(abs(th1 - th0) * pts_per_rad))
    return [_cyl(r, t, z) for t in np.linspace(th0, th1, m, endpoint=False)]


def _finger(i: int, j: int, ta: float, tb: float) -> List[np.ndarray]:
    R, a = R_CIRCLE, A_FINGER
    zj, zi, b = level(j), level(i), finger_depth(i)
    return [
        _cyl(R, ta, zj),
        _cyl(R + a, ta, zj),
        _cyl(R + a, ta, zi + b),      # down outside the discs
        _cyl(R - a, ta, zi + b),      # in, over the wire of p_i
        _cyl(R - a, ta, zi - b),      # down through the disc of p_i
        _cyl(R + a, ta, zi - b),      # out, under the wire of p_i
        _cyl(R + a, tb, zi - b),      # sideways inside the sector
        _cyl(R + a, tb, zj),          # up outside the discs
        _cyl(R, tb, zj),
    ]


def component(k: int, primes: Sequence[int]) -> np.ndarray:
    """The polygon of the k-th prime; it depends only on primes[0..k]."""
    zk = level(k)
    events = []  # (start angle, end angle, finger points)
    for i in range(k):
        if lk2(primes[i], primes[k]):
            start, width = sector(i, k)
            ta, tb = start + 0.25 * width, start + 0.75 * width
            events.append((ta, tb, _finger(i, k, ta, tb)))
    events.sort(key=lambda e: e[0])
    pts: List[np.ndarray] = []
    th = 0.0
    for ta, tb, finger in events:
        pts += _arc(R_CIRCLE, th, ta, zk)
        pts += finger
        th = tb
    pts += _arc(R_CIRCLE, th, 2 * np.pi, zk)
    return np.array(pts)


def prime_link(primes: Sequence[int]) -> List[np.ndarray]:
    """One closed polygon per prime, confined in the ball of radius 0.8."""
    return [component(k, primes) for k in range(len(primes))]


def max_radius(curves) -> float:
    return float(max(np.linalg.norm(c, axis=1).max() for c in curves))
