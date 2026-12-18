"""Segment coordinate systems from anatomical markers, and their tracking through a movement.

A segment is calibrated once, on a standing recording: its frame is built from anatomical points (joint
centres, medial and lateral markers), and the positions of its tracking markers are stored in that frame.
In a movement the frame is then recovered from the tracking markers alone, by a rigid-body fit.

Axes of a limb segment: z along the segment from the distal to the proximal end, x in the frontal plane
from the medial to the lateral side, y = z cross x. Pass ``mirror=True`` for a segment of the left side to
turn x and y round, so that x points to the subject's right and y forward on both sides.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from .rigid import fit_pose


def _unit(v):
    return v / np.linalg.norm(v)


@dataclass
class End:
    """How one end of a segment is defined. Give a joint centre, or a lateral and a medial marker (the end
    is midway between them), or a lateral marker and a radius. A joint centre may be combined with markers,
    which then only help to orient the frontal plane."""
    joint: np.ndarray | None = None
    lateral: np.ndarray | None = None
    medial: np.ndarray | None = None
    radius: float | None = None

    def centre(self):
        if self.joint is not None:
            return np.asarray(self.joint, float)
        if self.lateral is not None and self.medial is not None:
            return (np.asarray(self.lateral, float) + np.asarray(self.medial, float)) / 2
        return None


@dataclass
class Frame:
    R: np.ndarray            # (3, 3), columns are the segment axes in the lab
    origin: np.ndarray       # (3,), the proximal end
    length: float            # the distal end is at (0, 0, -length)


def _tangent_centre(centre, lateral, radius, ml):
    """End defined by a lateral marker and a radius: the point from which the marker lies `radius` to the
    side, at right angles to the segment axis, in the plane of the axis and the medial-lateral direction."""
    v = lateral - centre
    d = np.linalg.norm(v)
    length = np.sqrt(d * d - radius * radius)
    e1 = v / d
    e2 = np.cross(_unit(np.cross(v, ml)), e1)
    if e2 @ ml < 0:
        e2 = -e2
    a = np.arcsin(radius / d)
    return centre + length * (np.cos(a) * e1 - np.sin(a) * e2)


def segment_frame(proximal: End, distal: End, mirror: bool = False) -> Frame:
    """Frame of a limb segment from its two ends.

    The defining points are first described in a preliminary frame (z through the two end centres, x from
    the medial to the lateral marker of a pair): each marker by its distance from the axis and its
    position along it. That description, laid flat in the frontal plane (y = 0), is a rigid template; the
    frame is the least-squares fit of the template to the points. For points that already lie in one
    plane this changes nothing; otherwise it spreads the disagreement over all of them."""
    pair = distal if distal.medial is not None else proximal
    if pair.medial is None or pair.lateral is None:
        raise ValueError("one end needs both a medial and a lateral marker")
    ml = np.asarray(pair.lateral, float) - np.asarray(pair.medial, float)
    pc, dc = proximal.centre(), distal.centre()
    if dc is None:
        dc = _tangent_centre(pc, np.asarray(distal.lateral, float), distal.radius, ml)
    if pc is None:
        pc = _tangent_centre(dc, np.asarray(proximal.lateral, float), proximal.radius, ml)
    z = _unit(pc - dc)
    y = _unit(np.cross(z, ml))
    x = np.cross(y, z)
    length = float(np.linalg.norm(pc - dc))

    points, template = [], []
    for end, other, centre, z0 in ((proximal, distal, pc, 0.0), (distal, proximal, dc, -length)):
        if end.joint is not None:
            points.append(np.asarray(end.joint, float)); template.append((0.0, 0.0, z0))
        is_pair = end.lateral is not None and end.medial is not None
        # Empirical: when the other end is a joint centre with a single lateral marker, the axial offsets
        # of this pair enter with the opposite sign (see docs/VALIDATION.md, "Thigh").
        swap = is_pair and other.joint is not None and other.lateral is not None and other.medial is None
        for marker, side in ((end.lateral, 1.0), (end.medial, -1.0)):
            if marker is None:
                continue
            d = np.asarray(marker, float) - centre
            axial = d @ z
            points.append(np.asarray(marker, float))
            template.append((side * np.hypot(d @ x, d @ y), 0.0, (-axial if swap else axial) + z0))
    R, origin, _ = fit_pose(np.array(template), np.array(points)[None])
    R, origin = R[0], origin[0]
    if mirror:
        R = R * np.array([-1.0, -1.0, 1.0])
    return Frame(R, origin, length)


def pelvis_frame(right_asis, left_asis, sacrum) -> Frame:
    """Pelvis frame from the two anterior superior iliac spines and the sacrum.

    Template: the spines at (+h, 0, 0) and (-h, 0, 0), the sacrum at (0, -d, 0), with h half the distance
    between the spines and d the distance from their midpoint to the sacrum; the frame is the least-squares
    fit of this symmetric template to the three markers. x points to the right, y forward, z up; the origin
    is close to the midpoint of the spines. The length is h."""
    ra, la, sa = (np.asarray(v, float) for v in (right_asis, left_asis, sacrum))
    h = np.linalg.norm(ra - la) / 2
    d = np.linalg.norm((ra + la) / 2 - sa)
    R, origin, _ = fit_pose(np.array([[h, 0, 0], [-h, 0, 0], [0, -d, 0]]), np.array([ra, la, sa])[None])
    return Frame(R[0], origin[0], float(h))


def davis_hip_centre(leg_length, asis_distance, marker_radius=0.0125, side="right"):
    """Hip joint centre in the pelvis frame of `pelvis_frame` (x right, y forward, z up), metres.

    Regression of Davis, Ounpuu, Tyburski and Gage (1991), Human Movement Science 10, 575-587:
    C = 0.115 leg - 0.0153, x_dis = 0.1288 leg - 0.04856, theta = 28.4 deg, beta = 18 deg."""
    c = 0.115 * leg_length - 0.0153
    xd = 0.1288 * leg_length - 0.04856
    th, be = np.radians(28.4), np.radians(18.0)
    ml = asis_distance / 2 - c * np.sin(th)
    ap = (-xd - marker_radius) * np.cos(be) + c * np.cos(th) * np.sin(be)
    ax = (-xd - marker_radius) * np.sin(be) - c * np.cos(th) * np.cos(be)
    return np.array([ml if side == "right" else -ml, ap, ax])


class Segment:
    """A calibrated segment: a frame in the standing pose and tracking markers fixed in it."""

    def __init__(self, frame: Frame, tracking: dict):
        """tracking: marker name -> standing position (3,) in the lab."""
        self.frame = frame
        self.length = frame.length
        self.names = list(tracking)
        self.template = np.array([(np.asarray(tracking[k], float) - frame.origin) @ frame.R for k in self.names])

    def local(self, point):
        """A standing lab position expressed in the segment frame (for landmarks such as joint centres)."""
        return (np.asarray(point, float) - self.frame.origin) @ self.frame.R

    def track(self, markers: dict):
        """markers: name -> (frames, 3). Returns R (frames, 3, 3), origin (frames, 3), residual (frames,)."""
        return fit_pose(self.template, np.stack([np.asarray(markers[k], float) for k in self.names], axis=1))


def standing_positions(recording, names=None):
    """Mean position of each marker over a standing recording (frames in which it is missing are left out)."""
    names = recording.labels if names is None else names
    return {k: np.nanmean(recording.marker(k), axis=0) for k in names}
