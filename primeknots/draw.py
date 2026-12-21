"""Figures: the primes as a link in a ball, Borromean primes, residue clocks, linking matrices,
and zeros of prime-knot L-functions placed on the sphere."""
from __future__ import annotations

from typing import Dict, Sequence

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

from .geometry import borromean_rings, prime_link  # noqa: E402
from .linking import linking_matrix  # noqa: E402
from .lfunctions import strip_to_sphere  # noqa: E402

PALETTE = ["#4C9BE8", "#F2A541", "#E8577E", "#5CC8A1", "#A77BE8", "#E86F4C",
           "#3FB8C9", "#C9B83F", "#8FA0B5", "#D46BC1", "#6FD46B", "#F28C8C"]


def _sphere(ax, r=1.0, color="#9aa7b8", alpha=0.18):
    u, v = np.mgrid[0:2 * np.pi:40j, 0:np.pi:20j]
    ax.plot_wireframe(r * np.cos(u) * np.sin(v), r * np.sin(u) * np.sin(v), r * np.cos(v),
                      color=color, alpha=alpha, linewidth=0.5)


def _closed(c):
    return np.vstack([c, c[:1]])


def prime_link_figure(primes: Sequence[int], path: str, title: str = None) -> None:
    curves = prime_link(primes)
    fig = plt.figure(figsize=(8, 8))
    ax = fig.add_subplot(111, projection="3d")
    _sphere(ax)
    for k, (p, c) in enumerate(zip(primes, curves)):
        cc = _closed(c)
        col = PALETTE[k % len(PALETTE)]
        ax.plot(cc[:, 0], cc[:, 1], cc[:, 2], color=col, linewidth=1.8)
        ang = np.pi + 0.35 * (k % 3 - 1)
        ax.text(0.68 * np.cos(ang), 0.68 * np.sin(ang), c[0, 2], str(p), color=col, fontsize=10, fontweight="bold")
    ax.set_box_aspect((1, 1, 1))
    ax.set_xlim(-1, 1); ax.set_ylim(-1, 1); ax.set_zlim(-1, 1)
    ax.view_init(elev=18, azim=35)
    ax.set_axis_off()
    ax.set_title(title or f"The primes {', '.join(map(str, primes))} as a link in a ball\n"
                 "two loops are linked exactly when the Legendre symbol is -1", fontsize=11)
    fig.savefig(path, dpi=150, bbox_inches="tight")
    plt.close(fig)


def borromean_figure(path: str, labels=(13, 61, 937)) -> None:
    rings = borromean_rings(400, scale=0.35)
    fig = plt.figure(figsize=(7, 7))
    ax = fig.add_subplot(111, projection="3d")
    _sphere(ax)
    for k, (c, p) in enumerate(zip(rings, labels)):
        cc = _closed(c)
        ax.plot(cc[:, 0], cc[:, 1], cc[:, 2], color=PALETTE[k], linewidth=2.5)
        i = np.argmax(np.linalg.norm(c, axis=1))
        ax.text(*(1.15 * c[i]), str(p), color=PALETTE[k], fontsize=12, fontweight="bold")
    ax.set_box_aspect((1, 1, 1)); ax.set_axis_off()
    ax.set_xlim(-1, 1); ax.set_ylim(-1, 1); ax.set_zlim(-1, 1)
    ax.view_init(elev=25, azim=40)
    ax.set_title("Borromean primes: no two of 13, 61, 937 are linked,\n"
                 "but the Redei symbol [13, 61, 937] = -1 links all three", fontsize=11)
    fig.savefig(path, dpi=150, bbox_inches="tight")
    plt.close(fig)


def residue_clock(ax, p: int, a: int) -> None:
    squares = {(x * x) % p for x in range(1, p)}
    th = np.pi / 2 - 2 * np.pi * np.arange(p) / p
    ax.add_patch(plt.Circle((0, 0), 1, fill=False, color="#8fa0b5"))
    for h in range(p):
        x, y = np.cos(th[h]), np.sin(th[h])
        is_sq = h in squares
        ax.plot(x, y, "o", ms=9, color="#5CC8A1" if is_sq else "#d0d6de", zorder=3)
        ax.text(1.18 * x, 1.18 * y, str(h), ha="center", va="center", fontsize=8)
    x, y = np.cos(th[a % p]), np.sin(th[a % p])
    ax.plot([0, 0.85 * x], [0, 0.85 * y], color="#E8577E", lw=2.5)
    verdict = "YES: unlinked" if (a % p) in squares else "NO: linked"
    ax.set_title(f"is {a} a square on a {p}-hour clock?\n{verdict}", fontsize=10)
    ax.set_aspect("equal"); ax.set_xlim(-1.4, 1.4); ax.set_ylim(-1.4, 1.4); ax.axis("off")


def residue_clocks_figure(path: str, pairs=((13, 5), (5, 13), (29, 5), (5, 29))) -> None:
    fig, axs = plt.subplots(1, len(pairs), figsize=(4 * len(pairs), 4.4))
    for ax, (p, a) in zip(axs, pairs):
        residue_clock(ax, p, a)
    fig.suptitle("Quadratic reciprocity as the symmetry of a linking number (green = squares)", fontsize=12)
    fig.savefig(path, dpi=150, bbox_inches="tight")
    plt.close(fig)


def linking_matrix_figure(primes: Sequence[int], path: str) -> None:
    L = linking_matrix(primes)
    fig, ax = plt.subplots(figsize=(8, 7))
    ax.imshow(L, cmap="Blues", vmin=0, vmax=1.4)
    ax.set_xticks(range(len(primes))); ax.set_xticklabels(primes, rotation=90, fontsize=7)
    ax.set_yticks(range(len(primes))); ax.set_yticklabels(primes, fontsize=7)
    ax.set_title("Mod-2 linking numbers lk2(p, q) of the primes p, q = 1 (mod 4) (blue = linked)")
    fig.savefig(path, dpi=150, bbox_inches="tight")
    plt.close(fig)


def zeros_on_sphere_figure(zero_sets: Dict[str, Sequence[float]], path: str, scale: float = 0.05) -> None:
    fig = plt.figure(figsize=(8, 8))
    ax = fig.add_subplot(111, projection="3d")
    _sphere(ax, alpha=0.12)
    t = 30 * np.tan(np.linspace(-np.pi / 2 + 1e-4, np.pi / 2 - 1e-4, 6000))
    eq = np.array([strip_to_sphere(complex(0.5, x), scale) for x in t])
    ax.plot(*eq.T, color="#333333", lw=1, label="critical line = equator")
    for edge in (0.0, 1.0):
        e = np.array([strip_to_sphere(complex(edge, x), scale) for x in t])
        ax.plot(*e.T, color="#8fa0b5", lw=0.8, ls="--")
    for k, (name, zs) in enumerate(zero_sets.items()):
        pts = np.array([strip_to_sphere(complex(0.5, g), scale) for g in zs]
                       + [strip_to_sphere(complex(0.5, -g), scale) for g in zs])
        ax.scatter(*pts.T, s=12, color=PALETTE[k % len(PALETTE)], label=name, depthshade=False)
    ax.set_box_aspect((1, 1, 1)); ax.set_axis_off()
    ax.view_init(elev=20, azim=-60)
    ax.legend(loc="lower left", fontsize=8)
    ax.set_title("Zeros of prime-knot L-functions on the Riemann sphere\n"
                 "the strip 0 < Re s < 1 is the band between the dashed circles", fontsize=11)
    fig.savefig(path, dpi=150, bbox_inches="tight")
    plt.close(fig)
