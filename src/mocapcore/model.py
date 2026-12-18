"""A seven-segment lower-body model: pelvis, thighs, shanks and feet, from calibration to joint loads.

The pieces are the ones described in docs/METHODS.md; this module only wires them together for a common
marker set, so that a whole recording can be processed in a few lines:

    model = LowerBodyModel(standing_positions(Recording("standing.c3d")), hip_offset, foot_radius=0.048,
                           body_mass=70.0)
    markers = {k: lowpass(rec.marker(k), 6.0, rec.rate) for k in model.marker_names}
    poses = model.track(markers)
    angles = model.joint_angles(poses)
    kin = model.kinematics(poses, rec.rate)
    loads = model.inverse_dynamics(poses, kin, ground)          # ground: per side (force, point, moment)
    joints = model.joint_loads(poses, kin, loads)

Segment names: "PV", and "RTH", "RSK", "RFT", "LTH", "LSK", "LFT". Left segments are mirrored so that on
both sides x points to the subject's right, y forward and z up the segment.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from .angles import cardan_xyz
from .derivatives import angular_acceleration, angular_velocity, second_derivative
from .dynamics import BodySegment, joint_angular_velocity, joint_power, newton_euler, resolve
from .inertia import DEMPSTER_MASS_FRACTION, centre_of_mass, frustum_cg_fraction, frustum_inertia
from .rigid import to_lab
from .segments import End, Segment, pelvis_frame, segment_frame

SIDES = ("R", "L")
LEG = ("TH", "SK", "FT")
JOINTS = (("hip", "PV", "TH"), ("knee", "TH", "SK"), ("ankle", "SK", "FT"))


@dataclass
class MarkerNames:
    """Marker labels. Leg markers are given without the side letter, which is prefixed ("R"/"L")."""
    right_asis: str = "RASI"
    left_asis: str = "LASI"
    sacrum: str = "SACR"
    trochanter: str = "GTR"
    lateral_epicondyle: str = "LEP"
    medial_epicondyle: str = "MEP"
    lateral_malleolus: str = "LML"
    medial_malleolus: str = "MML"
    fifth_metatarsal: str = "5TH"
    heel: str = "CAL"
    thigh_cluster: tuple = ("TH1", "TH2", "TH3")
    shank_cluster: tuple = ("SH1", "SH2", "SH3")


@dataclass
class Kinematics:
    """Per segment, at every frame: orientation, centre of mass, its acceleration, angular velocity and
    angular acceleration (lab frame)."""
    R: np.ndarray
    cg: np.ndarray
    cg_acc: np.ndarray
    omega: np.ndarray
    alpha: np.ndarray


class LowerBodyModel:
    def __init__(self, standing: dict, hip_offset, foot_radius: float, body_mass: float | None = None,
                 names: MarkerNames = MarkerNames()):
        """standing: marker name -> standing position (3,) in metres (see ``standing_positions``).
        hip_offset: right hip joint centre in the pelvis frame (x right, y forward, z up), for instance
        from ``davis_hip_centre``; the left one is its mirror image. foot_radius: distance from the fifth
        metatarsal marker to the foot's long axis. body_mass (kg) adds masses and inertias (Dempster
        fractions, frustum shapes, pelvis a cylinder); it is needed for kinetics."""
        n, S = names, standing
        self.names, self.body_mass = n, body_mass
        self.hip_offset = np.asarray(hip_offset, float)
        pv = pelvis_frame(S[n.right_asis], S[n.left_asis], S[n.sacrum])
        self.segments = {"PV": Segment(pv, {k: S[k] for k in (n.right_asis, n.left_asis, n.sacrum)})}
        self.hip_standing = {}
        for s in SIDES:
            m = lambda k: S[s + k]
            hip = pv.origin + pv.R @ self.hip_local(s)
            self.hip_standing[s] = hip
            knee = End(lateral=m(n.lateral_epicondyle), medial=m(n.medial_epicondyle))
            ankle = End(lateral=m(n.lateral_malleolus), medial=m(n.medial_malleolus))
            left = s == "L"
            defs = {
                "TH": (segment_frame(End(joint=hip, lateral=m(n.trochanter)), knee, mirror=left),
                       (n.trochanter, n.lateral_epicondyle, n.medial_epicondyle) + tuple(n.thigh_cluster)),
                "SK": (segment_frame(knee, ankle, mirror=left),
                       (n.lateral_epicondyle, n.lateral_malleolus, n.medial_epicondyle, n.medial_malleolus) + tuple(n.shank_cluster)),
                "FT": (segment_frame(ankle, End(lateral=m(n.fifth_metatarsal), radius=foot_radius), mirror=left),
                       (n.fifth_metatarsal, n.heel, n.lateral_malleolus, n.medial_malleolus)),
            }
            for seg, (frame, labels) in defs.items():
                self.segments[s + seg] = Segment(frame, {s + k: S[s + k] for k in labels})
            if body_mass is not None:
                half = lambda a, b: float(np.linalg.norm(m(a) - m(b))) / 2
                radii = {"TH": (float(np.linalg.norm(m(n.trochanter) - hip)), half(n.lateral_epicondyle, n.medial_epicondyle)),
                         "SK": (half(n.lateral_epicondyle, n.medial_epicondyle), half(n.lateral_malleolus, n.medial_malleolus)),
                         "FT": (half(n.lateral_malleolus, n.medial_malleolus), foot_radius)}
                for seg, kind in zip(LEG, ("thigh", "shank", "foot")):
                    g = self.segments[s + seg]; rp, rd = radii[seg]; mass = DEMPSTER_MASS_FRACTION[kind] * body_mass
                    g.body = BodySegment(mass, frustum_inertia(mass, rp, rd, g.length),
                                         np.array([0.0, 0.0, -frustum_cg_fraction(rp, rd) * g.length]))
        if body_mass is not None:
            mass, h = DEMPSTER_MASS_FRACTION["pelvis"] * body_mass, pv.length
            self.segments["PV"].body = BodySegment(mass, frustum_inertia(mass, h, h, h), np.array([0.0, 0.0, -0.5 * h]))

    # ------------------------------------------------------------------ kinematics
    @property
    def marker_names(self):
        """Every marker the model tracks."""
        return sorted({k for seg in self.segments.values() for k in seg.names})

    def hip_local(self, side):
        """Hip joint centre of one side in the pelvis frame."""
        return self.hip_offset * ([1.0, 1.0, 1.0] if side == "R" else [-1.0, 1.0, 1.0])

    def track(self, markers: dict):
        """markers: name -> (frames, 3), filtered as wanted. Returns name -> (R, origin, residual)."""
        return {name: seg.track(markers) for name, seg in self.segments.items()}

    def hip_centres(self, poses):
        """Hip joint centres in the lab, per side, from the tracked pelvis."""
        R, o, _ = poses["PV"]
        return {s: to_lab(R, o, self.hip_local(s)) for s in SIDES}

    def joint_angles(self, poses):
        """Cardan x-y-z angles in degrees, keys like "R hip". Hip and knee: distal relative to proximal.
        Ankle: relative to the standing pose. Both sides in their own (mirrored) axes, so the left side's
        y and z angles have the opposite sense to the right's; negate them to report anatomically."""
        out = {}
        for s in SIDES:
            for joint, prox, dist in JOINTS:
                p = "PV" if prox == "PV" else s + prox
                d = s + dist
                standing = (self.segments[p].frame.R, self.segments[d].frame.R) if joint == "ankle" else ()
                out[f"{s} {joint}"] = cardan_xyz(poses[p][0], poses[d][0], *standing)
        return out

    def kinematics(self, poses, rate):
        """Name -> Kinematics: centre of mass by second differences, angular velocity and acceleration."""
        out = {}
        for name, seg in self.segments.items():
            R, o, _ = poses[name]
            cg = to_lab(R, o, seg.body.cg_local) if hasattr(seg, "body") else o
            w = angular_velocity(R, rate)
            out[name] = Kinematics(R, cg, second_derivative(cg, rate), w, angular_acceleration(w, rate))
        return out

    def centre_of_mass(self, kin):
        """Whole-body centre of mass of the model's segments (frames, 3)."""
        return centre_of_mass([seg.body.mass for seg in self.segments.values()], [kin[n].cg for n in self.segments])

    # ------------------------------------------------------------------ kinetics
    def inverse_dynamics(self, poses, kin, ground):
        """Force and moment at the proximal end of every segment (lab frame), from the feet up.

        ground: side -> (force, point, moment) at the marker frames, the total ground reaction on that
        foot: the force, a point on its line of action (the centre of pressure, or anything where the
        force is zero) and the free moment; see ``ground_on_feet``. Returns name -> (force, moment, point).
        """
        out = {}
        for s in SIDES:
            F, P, T = ground[s]
            below = None
            for seg in ("FT", "SK", "TH"):                                      # from the ground up
                name = s + seg; k = kin[name]; point = poses[name][1]
                if below is None:
                    moment = T + np.cross(P - k.cg, F)                      # about the centre of mass
                    Fd, Md, Pd = F, moment, k.cg
                else:
                    Fd, Md, Pd = -below[0], -below[1], below[2]
                Fp, Mp = newton_euler(self.segments[name].body, k.R, k.cg, k.cg_acc, k.omega, k.alpha, point, Fd, Md, Pd)
                out[name] = (Fp, Mp, point)
                below = out[name]
        k = kin["PV"]
        Fd, Md = np.zeros_like(k.cg), np.zeros_like(k.cg)
        for s in SIDES:
            Fp, Mp, P = out[s + "TH"]
            Fd -= Fp
            Md += -Mp + np.cross(P - k.cg, -Fp)
        out["PV"] = (*newton_euler(self.segments["PV"].body, k.R, k.cg, k.cg_acc, k.omega, k.alpha, poses["PV"][1], Fd, Md, k.cg),
                     poses["PV"][1])
        return out

    def joint_loads(self, poses, kin, loads, per_body_mass=True):
        """Per joint ("R hip", ...): moment and force (the distal segment's proximal load in the proximal
        segment axes), power per component and relative angular velocity (rad/s, distal axes). Divided by
        body mass unless per_body_mass is False. Signs as for ``joint_angles``."""
        scale = 1.0 / self.body_mass if per_body_mass else 1.0
        out = {}
        for s in SIDES:
            for joint, prox, dist in JOINTS:
                p = "PV" if prox == "PV" else s + prox
                d = s + dist
                Fp, Mp, _ = loads[d]
                Rp = kin[p].R
                m = resolve(Mp, Rp) * scale
                out[f"{s} {joint}"] = {
                    "moment": m,
                    "force": resolve(Fp, Rp) * scale,
                    "power": joint_power(m, kin[d].omega, kin[p].omega, Rp),
                    "angular_velocity": joint_angular_velocity(kin[p].omega, kin[d].omega, kin[d].R),
                }
        return out


def ground_on_feet(platforms, masks):
    """Total ground reaction on each foot at the marker frames.

    platforms: [(force, cop, free_moment)] per platform, each (frames, 3), cop NaN where unloaded.
    masks: side -> (frames, platforms) booleans, which platforms push on that foot (``assignment_masks``
    gives them per segment). With two platforms on one foot the forces add up, and the point is chosen so
    that the moment about the lab origin is kept, with the extra moment in the free-moment term.
    Returns side -> (force, point, moment)."""
    out = {}
    n = len(platforms[0][0])
    for side, mask in masks.items():
        F, Mo = np.zeros((n, 3)), np.zeros((n, 3))
        for i, (force, cop, free) in enumerate(platforms):
            on = mask[:, i:i + 1] & np.isfinite(cop).all(axis=1, keepdims=True) & np.isfinite(force).all(axis=1, keepdims=True)
            f = np.where(on, force, 0.0); c = np.where(on, cop, 0.0); t = np.where(on, np.nan_to_num(free), 0.0)
            F += f
            Mo += np.cross(c, f) + t                                     # about the lab origin
        out[side] = (F, np.zeros((n, 3)), Mo)                            # the whole moment as a couple at the origin
    return out
