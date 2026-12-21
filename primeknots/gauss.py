"""Linking numbers of closed polygonal curves in R^3.

Two independent methods:

* gauss_integral:  Gauss's double integral (1833),
      lk(A, B) = (1/4 pi) oint oint (a - b) . (da x db) / |a - b|^3,
  evaluated exactly segment by segment with the solid-angle formula for two straight segments.
* crossing_linking_number:  half the signed count of crossings between A and B in a generic
  plane projection (an integer, computed exactly up to floating point orientation tests).
"""
from __future__ import annotations

import numpy as np


def _closed(c: np.ndarray) -> np.ndarray:
    c = np.asarray(c, dtype=float)
    if np.allclose(c[0], c[-1]):
        c = c[:-1]
    return c


def _segment_pair_solid_angle(p1, p2, q1, q2) -> float:
    """Signed solid-angle contribution of segments [p1,p2] and [q1,q2] to 4*pi*lk.

    Uses the formula of Klenin and Langowski (2000) for the Gauss integral over two segments.
    """
    r13, r14, r23, r24 = q1 - p1, q2 - p1, q1 - p2, q2 - p2
    n = [np.cross(r13, r14), np.cross(r14, r24), np.cross(r24, r23), np.cross(r23, r13)]
    norms = [np.linalg.norm(v) for v in n]
    if min(norms) < 1e-15:
        return 0.0
    n = [v / s for v, s in zip(n, norms)]
    omega = 0.0
    for i in range(4):
        d = np.clip(np.dot(n[i], n[(i + 1) % 4]), -1.0, 1.0)
        omega += np.arcsin(d)
    sign = np.sign(np.dot(np.cross(q2 - q1, p2 - p1), r13))
    return omega * sign


def gauss_integral(A, B) -> float:
    """Gauss linking integral of the closed polygons A and B (n x 3 arrays)."""
    A, B = _closed(A), _closed(B)
    total = 0.0
    for i in range(len(A)):
        p1, p2 = A[i], A[(i + 1) % len(A)]
        for j in range(len(B)):
            q1, q2 = B[j], B[(j + 1) % len(B)]
            total += _segment_pair_solid_angle(p1, p2, q1, q2)
    return total / (4 * np.pi)


def _random_rotation(seed: int) -> np.ndarray:
    rng = np.random.default_rng(seed)
    q, r = np.linalg.qr(rng.normal(size=(3, 3)))
    q = q @ np.diag(np.sign(np.diag(r)))
    if np.linalg.det(q) < 0:
        q[:, 0] = -q[:, 0]
    return q


def crossing_linking_number(A, B, seed: int = 1) -> int:
    """Linking number from the signed crossings of A over B in a random projection.

    In a generic projection the linking number equals the signed number of crossings at which
    A passes over B (and also the number at which B passes over A); half the total signed count
    of A-B crossings is returned, rounded to the nearest integer.
    """
    R = _random_rotation(seed)
    A = _closed(A) @ R.T
    B = _closed(B) @ R.T
    total = 0
    nA, nB = len(A), len(B)
    for i in range(nA):
        a1, a2 = A[i], A[(i + 1) % nA]
        da = a2 - a1
        for j in range(nB):
            b1, b2 = B[j], B[(j + 1) % nB]
            db = b2 - b1
            den = da[0] * db[1] - da[1] * db[0]
            if abs(den) < 1e-14:
                continue
            w = b1 - a1
            u = (w[0] * db[1] - w[1] * db[0]) / den
            v = (w[0] * da[1] - w[1] * da[0]) / den
            if 0 <= u < 1 and 0 <= v < 1:
                za = a1[2] + u * da[2]
                zb = b1[2] + v * db[2]
                # over strand first: sign of (d_over x d_under)_z, with the standard orientation
                if za > zb:
                    s = np.sign(da[0] * db[1] - da[1] * db[0])
                else:
                    s = np.sign(db[0] * da[1] - db[1] * da[0])
                total += int(s)
    return int(round(total / 2))


def linking_matrix_of_curves(curves, method: str = "crossings") -> np.ndarray:
    n = len(curves)
    L = np.zeros((n, n), dtype=int)
    for i in range(n):
        for j in range(i + 1, n):
            if method == "crossings":
                v = crossing_linking_number(curves[i], curves[j])
            else:
                v = int(round(gauss_integral(curves[i], curves[j])))
            L[i, j] = L[j, i] = v
    return L


def min_distance(A, B) -> float:
    """Smallest distance between the vertices-sampled polygons (a cheap disjointness check)."""
    A, B = _closed(A), _closed(B)
    d = np.sqrt(((A[:, None, :] - B[None, :, :]) ** 2).sum(-1))
    return float(d.min())
