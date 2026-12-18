"""Joint angles as Cardan angles of the distal segment relative to the proximal one."""
from __future__ import annotations

import numpy as np


def cardan_xyz(R_proximal, R_distal, R_proximal_standing=None, R_distal_standing=None):
    """Angles in degrees about x, then y, then z (moving axes) of the rotation that takes the proximal
    frame to the distal frame: R_proximal^T R_distal = Rx(a) Ry(b) Rz(c).

    With frames whose x axis points to the right, y forward and z up, a is flexion-extension, b
    abduction-adduction and c axial rotation. If the standing frames are given, the distal frame is first
    re-aligned so that the angles are zero in the standing pose."""
    rel = np.einsum("...ji,...jk->...ik", R_proximal, R_distal)
    if R_proximal_standing is not None:
        rel0 = np.asarray(R_proximal_standing).T @ np.asarray(R_distal_standing)
        rel = rel @ rel0.T
    b = np.arcsin(np.clip(rel[..., 0, 2], -1.0, 1.0))
    a = np.arctan2(-rel[..., 1, 2], rel[..., 2, 2])
    c = np.arctan2(-rel[..., 0, 1], rel[..., 0, 0])
    return np.degrees(np.stack([a, b, c], axis=-1))
