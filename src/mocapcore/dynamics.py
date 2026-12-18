"""Inverse dynamics: Newton-Euler equations for a chain of rigid segments, from the ground up.

Conventions. Forces and moments are in the lab frame. ``proximal_force`` and ``proximal_moment`` are
the force and moment that the next segment up exerts on this segment at its proximal end; the segment
below then receives their opposites, applied at the same point. Gravity acts along -z of the lab.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np

GRAVITY = np.array([0.0, 0.0, -9.81])


@dataclass
class BodySegment:
    mass: float
    inertia: np.ndarray          # (3,) principal moments about the centre of mass, in the segment axes
    cg_local: np.ndarray         # (3,) centre of mass in the segment frame


def newton_euler(seg: BodySegment, R, cg, cg_acc, omega, alpha, proximal_point,
                 distal_force=None, distal_moment=None, distal_point=None, gravity=GRAVITY):
    """Force and moment at the proximal end of one segment.

    R (frames, 3, 3) segment orientation; cg, cg_acc (frames, 3) centre of mass and its acceleration;
    omega, alpha (frames, 3) angular velocity and acceleration in the lab frame; proximal_point (frames, 3).
    distal_force, distal_moment, distal_point: what acts at the other end, for instance the ground reaction
    at the centre of pressure with the free moment, or the opposite of the proximal force and moment of
    the segment below at that segment's proximal end. Leave them out for a segment with nothing below.

        F_prox = m (a - g) - F_dist
        M_prox = dH/dt - M_dist - (p_dist - cg) x F_dist - (p_prox - cg) x F_prox
        dH/dt  = R (I alpha' + omega' x I omega'),  with ' meaning in segment axes
    """
    n = len(cg)
    Fd = np.zeros((n, 3)) if distal_force is None else np.asarray(distal_force, float)
    Md = np.zeros((n, 3)) if distal_moment is None else np.asarray(distal_moment, float)
    Pd = cg if distal_point is None else np.asarray(distal_point, float)
    I = np.asarray(seg.inertia, float)
    F = seg.mass * (np.asarray(cg_acc, float) - gravity) - Fd
    w = np.einsum("fji,fj->fi", R, omega)
    a = np.einsum("fji,fj->fi", R, alpha)
    dH = np.einsum("fij,fj->fi", R, I * a + np.cross(w, I * w))
    M = dH - Md - np.cross(Pd - cg, Fd) - np.cross(np.asarray(proximal_point, float) - cg, F)
    return F, M


def ground_wrench(force, cop, free_moment):
    """Force, application point and moment of a ground reaction, with unloaded samples (missing centre of
    pressure) turned into a zero force applied anywhere."""
    force, cop, free_moment = (np.asarray(v, float) for v in (force, cop, free_moment))
    loaded = np.isfinite(cop).all(axis=1) & np.isfinite(force).all(axis=1)
    F = np.where(loaded[:, None], force, 0.0)
    P = np.where(loaded[:, None], cop, 0.0)
    T = np.where(loaded[:, None], np.nan_to_num(free_moment), 0.0)
    return F, P, T


def at_frames(analog_signal, ratio):
    """Analog samples at the marker frames: the first analog sample of each frame."""
    return np.asarray(analog_signal)[::int(ratio)]


def resolve(vectors, R):
    """Lab vectors (frames, 3) expressed in the axes of R (frames, 3, 3)."""
    return np.einsum("fji,fj->fi", R, vectors)


def joint_power(moment_local, omega_distal, omega_proximal, R_proximal):
    """Component-by-component power: each moment component times the same component of the relative
    angular velocity, both in the proximal segment axes. Their sum is the total joint power."""
    return np.asarray(moment_local, float) * resolve(np.asarray(omega_distal) - np.asarray(omega_proximal), R_proximal)


def joint_angular_velocity(omega_proximal, omega_distal, R_distal):
    """Angular velocity of the distal segment relative to the proximal one, in the distal segment axes
    (rad/s): the convention of the reference dataset's joint velocities, which it reports in deg/s."""
    return resolve(np.asarray(omega_distal, float) - np.asarray(omega_proximal, float), R_distal)
