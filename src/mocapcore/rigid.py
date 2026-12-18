"""Rigid-body pose from markers: the least-squares rotation and translation that take a segment's
marker template (marker positions in the segment frame) onto the measured markers.

Method: the closed-form solution by singular value decomposition of the cross-covariance matrix
(Kabsch 1976; Arun, Huang and Blostein 1987; Soderkvist and Wedin 1993), with the determinant correction
that excludes reflections. Frames in which fewer than three template markers are visible get NaN.
"""
from __future__ import annotations

import numpy as np


def fit_pose(template, markers):
    """template: (k, 3) marker positions in the segment frame.
    markers: (frames, k, 3) measured positions, NaN where a marker is missing.

    Returns R (frames, 3, 3), origin (frames, 3) and residual (frames,) such that
    markers[f, j] ~ R[f] @ template[j] + origin[f]; residual is the mean distance between the measured
    and the fitted marker positions over the visible markers."""
    template = np.asarray(template, float)
    markers = np.asarray(markers, float)
    if markers.ndim == 2:
        markers = markers[None]
    n, k, _ = markers.shape
    R = np.full((n, 3, 3), np.nan)
    origin = np.full((n, 3), np.nan)
    residual = np.full(n, np.nan)
    visible = np.isfinite(markers).all(axis=2)
    for mask in np.unique(visible, axis=0):
        if mask.sum() < 3:
            continue
        frames = np.flatnonzero((visible == mask).all(axis=1))
        a = template[mask]                                   # (m, 3)
        b = markers[frames][:, mask, :]                      # (f, m, 3)
        ac = a.mean(axis=0)
        bc = b.mean(axis=1)
        H = np.einsum("fmi,mj->fij", b - bc[:, None, :], a - ac)      # sum of (b - bc)(a - ac)^T
        U, _, Vt = np.linalg.svd(H)
        d = np.sign(np.linalg.det(U @ Vt))
        D = np.zeros((len(frames), 3, 3)); D[:, 0, 0] = 1.0; D[:, 1, 1] = 1.0; D[:, 2, 2] = d
        Rf = U @ D @ Vt
        of = bc - np.einsum("fij,j->fi", Rf, ac)
        err = b - (np.einsum("fij,mj->fmi", Rf, a) + of[:, None, :])
        R[frames] = Rf
        origin[frames] = of
        residual[frames] = np.sqrt((err ** 2).sum(axis=2)).mean(axis=1)
    return R, origin, residual


def to_segment_frame(R, origin, points):
    """Lab points (frames, 3) expressed in the segment frame."""
    return np.einsum("fji,fj->fi", R, np.asarray(points, float) - origin)


def to_lab(R, origin, local):
    """A point fixed in the segment frame (3,) as a lab trajectory (frames, 3)."""
    return np.einsum("fij,j->fi", R, np.asarray(local, float)) + origin
