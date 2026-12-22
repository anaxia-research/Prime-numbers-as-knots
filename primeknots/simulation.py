"""What a discrete spacetime would have to look like, and the one quantitative bound there is.

Beane, Davoudi and Savage (Eur. Phys. J. A 50 (2014) 148) asked how a hypercubic lattice of
spacing b would show up.  Lorentz symmetry is broken to the cubic group, so the dispersion
relation of a free particle picks up a term of order (b E)^2, and the spectrum of the highest
energy cosmic rays, cut off at the Greisen-Zatsepin-Kuzmin energy, bounds b from above.
This module turns an energy cutoff into the lattice spacing it allows, and records the
code-theoretic content of the paper: a lattice of spacing b in d dimensions carries at most
one "bit of position" per cell, so the number of cells in a Hubble volume is finite.

    >>> from primeknots.simulation import lattice_spacing_bound
    >>> round(lattice_spacing_bound(5e19) * 1e12, 1)     # fm, GZK cutoff 5 x 10^19 eV
    12.4

Nothing here decides whether the world is a simulation.  The functions compute what a
lattice of a given spacing would do to the spectrum, and nothing else.
"""
from __future__ import annotations

import math

HBAR_C_EV_FM = 197.3269804e6        # eV fm  (hbar c = 197.327 MeV fm)
HUBBLE_RADIUS_FM = 1.37e41          # about 4.4 Gpc = 1.37 x 10^26 m
PLANCK_LENGTH_FM = 1.616255e-20


def lattice_spacing_bound(E_cutoff_eV: float) -> float:
    """Largest lattice spacing (fm) compatible with free propagation up to energy E:
    the Brillouin-zone edge pi/b must exceed E/(hbar c)."""
    return math.pi * HBAR_C_EV_FM / E_cutoff_eV


def cubic_dispersion(p_eV: float, m_eV: float, b_fm: float) -> float:
    """Lattice dispersion E(p) = sqrt(m^2 + (2 hbar c / b)^2 sin^2(p b / (2 hbar c))) for one axis."""
    k = p_eV * b_fm / (2 * HBAR_C_EV_FM)
    return math.sqrt(m_eV ** 2 + (2 * HBAR_C_EV_FM / b_fm) ** 2 * math.sin(k) ** 2)


def dispersion_defect(p_eV: float, m_eV: float, b_fm: float) -> float:
    """Relative deviation of the lattice energy from the continuum one at momentum p."""
    cont = math.sqrt(m_eV ** 2 + p_eV ** 2)
    return (cubic_dispersion(p_eV, m_eV, b_fm) - cont) / cont


def cells_in_hubble_volume(b_fm: float, dimension: int = 3) -> float:
    """Number of lattice cells in a ball of the Hubble radius: finite information content."""
    vol = (math.pi ** (dimension / 2) / math.gamma(dimension / 2 + 1)) * HUBBLE_RADIUS_FM ** dimension
    return vol / b_fm ** dimension


def bits_per_hubble_volume(b_fm: float, dimension: int = 3) -> float:
    return math.log2(cells_in_hubble_volume(b_fm, dimension))
