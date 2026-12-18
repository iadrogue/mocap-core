"""Finite-difference derivatives of trajectories and of segment orientations.

All derivatives are central (three-point); the first and last sample, and samples next to a gap, are
missing.
"""
from __future__ import annotations

import numpy as np


def first_derivative(x, fs):
    """(x[i+1] - x[i-1]) / (2 h), h = 1 / fs."""
    x = np.asarray(x, float)
    y = np.full_like(x, np.nan)
    y[1:-1] = (x[2:] - x[:-2]) * (fs / 2.0)
    return y


def second_derivative(x, fs):
    """(x[i+1] - 2 x[i] + x[i-1]) / h^2."""
    x = np.asarray(x, float)
    y = np.full_like(x, np.nan)
    y[1:-1] = (x[2:] - 2.0 * x[1:-1] + x[:-2]) * (fs * fs)
    return y


def _rotation_vector(M):
    """Axis times angle of rotation matrices (..., 3, 3)."""
    c = np.clip((np.trace(M, axis1=-2, axis2=-1) - 1.0) / 2.0, -1.0, 1.0)
    angle = np.arccos(c)
    v = np.stack([M[..., 2, 1] - M[..., 1, 2], M[..., 0, 2] - M[..., 2, 0], M[..., 1, 0] - M[..., 0, 1]], axis=-1)
    s = np.sin(angle)
    small = s < 1e-8
    scale = np.where(small, 0.5, angle / (2.0 * np.where(small, 1.0, s)))
    return v * scale[..., None]


def angular_velocity(R, fs):
    """Angular velocity in the lab frame, rad/s, from segment orientations R (frames, 3, 3).

    The rotation from sample i-1 to sample i+1, R[i+1] R[i-1]^T, expressed as axis times angle and
    divided by 2 h. Unlike differentiating the matrix entries, this stays exact for a constant rotation rate."""
    R = np.asarray(R, float)
    w = np.full((len(R), 3), np.nan)
    w[1:-1] = _rotation_vector(np.einsum("fij,fkj->fik", R[2:], R[:-2])) * (fs / 2.0)
    return w


def angular_acceleration(omega, fs):
    """Central difference of the angular velocity, rad/s^2."""
    return first_derivative(omega, fs)
