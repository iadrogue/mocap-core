"""Body segment parameters: mass fractions and the frustum-of-a-cone model.

Mass fractions after Dempster (1955), as tabulated by Winter, *Biomechanics and Motor Control of Human
Movement*. Shape after Hanavan (1964): a limb segment is a frustum of a right circular cone with uniform
density, its two radii taken from the segment ends.
"""
from __future__ import annotations

import numpy as np

DEMPSTER_MASS_FRACTION = {"foot": 0.0145, "shank": 0.0465, "thigh": 0.100, "pelvis": 0.142}


def frustum_cg_fraction(r_proximal, r_distal):
    """Distance of the centre of mass from the proximal end, as a fraction of the segment length.

    With x = r_distal / r_proximal:  (1 + 2x + 3x^2) / (4 (1 + x + x^2)); one half for a cylinder."""
    x = float(r_distal) / float(r_proximal)
    return (1.0 + 2.0 * x + 3.0 * x * x) / (4.0 * (1.0 + x + x * x))


def frustum_inertia(mass, r_proximal, r_distal, length):
    """Principal moments of inertia (Ixx, Iyy, Izz) about the centre of mass, z along the segment, kg m^2.

    Axial:       Izz = 3 m / 10 * (R^5 - r^5) / (R^3 - r^3)
    Transverse:  Ixx = Iyy = Izz / 2 + m L^2 * 3 (1 + 4x + 10x^2 + 4x^3 + x^4) / (80 (1 + x + x^2)^2)
    with R, r the radii and x their ratio (Hanavan 1964)."""
    m, rp, rd, L = (float(v) for v in (mass, r_proximal, r_distal, length))
    x = rd / rp
    s = 1.0 + x + x * x
    axial = 0.3 * m * rp * rp * (1.0 + x + x ** 2 + x ** 3 + x ** 4) / s
    transverse = axial / 2.0 + m * L * L * 3.0 * (1.0 + 4.0 * x + 10.0 * x ** 2 + 4.0 * x ** 3 + x ** 4) / (80.0 * s * s)
    return np.array([transverse, transverse, axial])


def centre_of_mass(masses, positions):
    """Mass-weighted mean of segment centres of mass: masses (segments,), positions (segments, frames, 3)."""
    m = np.asarray(masses, float)
    return np.einsum("s,sfi->fi", m, np.asarray(positions, float)) / m.sum()
