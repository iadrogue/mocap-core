"""Automatic assignment of force platforms to segments.

A *force structure* is a maximal run of consecutive frames in which a platform's vertical force is
positive. Each structure is given, as a whole, to the one segment whose centre of mass is nearest the
centre of pressure, the distance being averaged over every frame of the structure (3-D, in metres). If even
that nearest segment is further away on average than ``max_distance``, the structure is left unassigned.

This is the nearest-centre-of-mass rule that is commonly described for gait software; the averaging over
the structure and the run definition were established against the public walking dataset (see
docs/VALIDATION.md). Noise frames at the very start and end of a contact, where the force is close to zero
and the centre of pressure is meaningless, stay in the average: they are what makes some clean contacts
come out unassigned, in the reference software as well.
"""
from __future__ import annotations

import warnings

import numpy as np


def force_structures(vertical_force):
    """[(start, stop)] frame ranges (stop exclusive) in which the vertical force is positive."""
    on = np.asarray(vertical_force, float) > 0
    edges = np.flatnonzero(np.diff(np.r_[0, on.astype(int), 0]))
    return [(int(a), int(b)) for a, b in zip(edges[::2], edges[1::2])]


def assign_structures(vertical_force, cop, centres_of_mass, max_distance=0.5):
    """Give each force structure of one platform to a segment.

    vertical_force (frames,) and cop (frames, 3) at the marker frames; centres_of_mass maps segment names to
    (frames, 3) positions. Frames whose distance is undefined (missing centre of pressure or segment) are
    left out of the average. Returns [(start, stop, name or None)].
    """
    cop = np.asarray(cop, float)
    names = list(centres_of_mass)
    cg = np.stack([np.asarray(centres_of_mass[n], float) for n in names], axis=1)       # frames, segments, 3
    out = []
    for a, b in force_structures(vertical_force):
        d = np.linalg.norm(cop[a:b, None, :] - cg[a:b], axis=2)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)          # all-missing columns give NaN
            mean = np.nanmean(d, axis=0)
        if not np.isfinite(mean).any():
            out.append((a, b, None))
            continue
        j = int(np.nanargmin(mean))
        out.append((a, b, names[j] if mean[j] < max_distance else None))
    return out


def assignment_masks(platforms, centres_of_mass, max_distance=0.5):
    """Per segment, a (frames, platforms) boolean mask of the platforms assigned to it.

    platforms: [(vertical_force, cop)] at the marker frames, one entry per platform."""
    n = len(next(iter(centres_of_mass.values())))
    masks = {name: np.zeros((n, len(platforms)), bool) for name in centres_of_mass}
    for i, (fz, cop) in enumerate(platforms):
        for a, b, name in assign_structures(fz, cop, centres_of_mass, max_distance):
            if name is not None:
                masks[name][a:b, i] = True
    return masks

