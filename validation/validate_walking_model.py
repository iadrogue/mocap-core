"""Check the segment model against the public walking dataset (see validation/README.md).

For each trial: calibrate a seven-segment lower-body model on the participant's standing recording,
track it through the walking recording (markers low-pass filtered at 6 Hz), and compare segment ends,
hip joint centres, tracking residuals and joint angles with the values the dataset authors exported.

    python validation/validate_walking_model.py /path/to/dataset [--participants 2 3] [--trials 1 12]

Needs, besides the files used by validate_walking.py, the model templates of the Level 2 archive
(p<participant>modeltemplate.mdh, a few kilobytes each), which hold each participant's hip joint
centre offsets and foot radius.
"""
import argparse
import glob
import os
import re
import sys

import numpy as np
import scipy.io as sio

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "src"))
from mocapcore import (Recording, lowpass, End, Segment, segment_frame, pelvis_frame, davis_hip_centre,
                       standing_positions, to_lab, cardan_xyz, force_platforms, DEMPSTER_MASS_FRACTION,
                       frustum_cg_fraction, frustum_inertia, second_derivative, angular_velocity,
                       angular_acceleration, BodySegment, newton_euler, ground_wrench, at_frames, resolve, joint_power,
                       force_structures, assignment_masks, first_derivative, joint_angular_velocity,
                       centre_of_mass, to_segment_frame)

MARKER_CUTOFF, MARKER_REFLECTED = 6.0, 120
ANALOG_CUTOFF, ANALOG_REFLECTED, MIN_FORCE = 25.0, 6, -5.0
LEFT_ANGLE_SIGNS = np.array([1.0, -1.0, -1.0])       # the dataset reports left abduction and rotation negated


def unwrap(x):
    while isinstance(x, np.ndarray) and x.dtype == object and x.size:
        x = x.flat[0]
    return x


def find(root, pattern):
    hits = sorted(p for p in glob.glob(os.path.join(root, "**", pattern), recursive=True)
                  if not os.path.basename(p).startswith("._"))
    return hits[0] if hits else None


def read_template(path):
    text = open(path, encoding="latin-1").read()
    hip = [float(v) for v in re.findall(r"/MCS_(?:ML|AP|AXIAL)=([-\d.eE]+)", text)[:3]]
    radius = re.search(r"/METRIC_NAME=RFT_Distal_Radius\s+/METRIC_VALUE=([-\d.eE]+)", text)
    mass = re.search(r"/METRIC_NAME=Mass\s+/METRIC_VALUE=([-\d.eE]+)", text)
    if len(hip) != 3 or not radius or not mass:
        return None
    return np.array(hip), float(radius.group(1)), float(mass.group(1))


def build_model(S, hip_right, foot_radius, body_mass=None):
    """S: standing marker positions. Returns the segments; with body_mass, also their inertial properties."""
    pv = pelvis_frame(S["RASI"], S["LASI"], S["SACR"])
    model = {"PV": Segment(pv, {k: S[k] for k in ("RASI", "LASI", "SACR")})}
    for s, sign in (("R", 1.0), ("L", -1.0)):
        hip = pv.origin + pv.R @ (hip_right * [sign, 1, 1])
        knee = End(lateral=S[s + "LEP"], medial=S[s + "MEP"])
        ankle = End(lateral=S[s + "LML"], medial=S[s + "MML"])
        left = s == "L"
        frames = {
            "TH": (segment_frame(End(joint=hip, lateral=S[s + "GTR"]), knee, mirror=left), ("GTR", "LEP", "MEP", "TH1", "TH2", "TH3")),
            "SK": (segment_frame(knee, ankle, mirror=left), ("LEP", "LML", "MEP", "MML", "SH1", "SH2", "SH3")),
            "FT": (segment_frame(ankle, End(lateral=S[s + "5TH"], radius=foot_radius), mirror=left), ("5TH", "CAL", "LML", "MML")),
        }
        for name, (frame, names) in frames.items():
            model[s + name] = Segment(frame, {s + k: S[s + k] for k in names})
        if body_mass is not None:
            half = lambda a, b: float(np.linalg.norm(S[s + a] - S[s + b])) / 2
            radii = {"TH": (float(np.linalg.norm(S[s + "GTR"] - hip)), half("LEP", "MEP")),
                     "SK": (half("LEP", "MEP"), half("LML", "MML")),
                     "FT": (half("LML", "MML"), foot_radius)}
            for name, kind in (("TH", "thigh"), ("SK", "shank"), ("FT", "foot")):
                seg = model[s + name]; rp, rd = radii[name]; m = DEMPSTER_MASS_FRACTION[kind] * body_mass
                seg.body = BodySegment(m, frustum_inertia(m, rp, rd, seg.length), np.array([0.0, 0.0, -frustum_cg_fraction(rp, rd) * seg.length]))
    if body_mass is not None:
        m = DEMPSTER_MASS_FRACTION["pelvis"] * body_mass
        h = model["PV"].length                     # a cylinder of radius and length h (half the spine distance)
        model["PV"].body = BodySegment(m, frustum_inertia(m, h, h, h), np.array([0.0, 0.0, -0.5 * h]))
    return model


class Tally:
    def __init__(self):
        self.rows = {}

    def add(self, name, ours, ref, wrap=False):
        ours, ref = np.asarray(ours, float), np.asarray(ref, float)
        if ours.shape != ref.shape:
            return
        d = ours - ref
        if wrap:
            d = (d + 180.0) % 360.0 - 180.0
        d = np.abs(d[np.isfinite(d)])
        if d.size:
            self.rows.setdefault(name, []).append(d)

    def report(self):
        print(f"{'quantity':44s} {'values':>10s} {'median':>10s} {'95 %':>10s} {'largest':>10s}")
        for k, v in self.rows.items():
            d = np.concatenate(v)
            print(f"{k:44s} {d.size:10d} {np.median(d):10.2e} {np.percentile(d, 95):10.2e} {d.max():10.2e}")


EXPORT = {"PV": "rPv", "RTH": "rTh", "RSK": "rSh", "RFT": "rFt", "LTH": "lTh", "LSK": "lSh", "LFT": "lFt"}
GROUP = {"PV": "pelvis", "TH": "thigh", "SK": "shank", "FT": "foot"}


def check_trial(c3d_path, mat_path, model, hip_right, tally, body_mass=None, kinetics=False, agreement=None, use_export=False):
    rec = Recording(c3d_path)
    mat = sio.loadmat(mat_path)
    get = lambda k: unwrap(mat[k]).astype(float)
    needed = sorted({k for seg in model.values() for k in seg.names})
    if any(k not in rec.labels for k in needed):
        return False
    markers = {k: lowpass(rec.marker(k), MARKER_CUTOFF, rec.rate, MARKER_REFLECTED) for k in needed}
    pose = {name: seg.track(markers) for name, seg in model.items()}
    for name, seg in model.items():
        R, o, res = pose[name]
        g = GROUP[name[-2:]]
        tally.add(f"{g}: proximal end (m)", o, get(EXPORT[name] + "ProxEndPos"))
        tally.add(f"{g}: distal end (m)", to_lab(R, o, [0, 0, -seg.length]), get(EXPORT[name] + "DistEndPos"))
        tally.add(f"{g}: tracking residual (m)", res, get(EXPORT[name] + "SegResidual").ravel()[:len(res)])
    R, o, _ = pose["PV"]
    tally.add("hip joint centre (m)", to_lab(R, o, hip_right), get("HHR"))
    tally.add("hip joint centre (m)", to_lab(R, o, hip_right * [-1, 1, 1]), get("HHL"))
    if kinetics:
        check_kinetics(rec, mat, get, model, pose, body_mass, tally, agreement, use_export)
    for s in "RL":
        sign = LEFT_ANGLE_SIGNS if s == "L" else 1.0
        for joint, prox, dist, standing in (("hip", "PV", s + "TH", False), ("knee", s + "TH", s + "SK", False), ("ankle", s + "SK", s + "FT", True)):
            extra = (model[prox].frame.R, model[dist].frame.R) if standing else ()
            ang = cardan_xyz(pose[prox][0], pose[dist][0], *extra) * sign
            tally.add(f"{joint} angle (deg)", ang, get(f"{s.lower()}_{joint[:3]}_angle")[:, :3], wrap=True)
    return True


# names in the export: ends and end forces, centre of mass, angular velocity, rotational energy
NAMES = {"RFT": ("rFt", "rFt", "rFt", "rft"), "RSK": ("rSh", "rSk", "rSk", "rsk"), "RTH": ("rTh", "rTh", "rTh", "rth"),
         "LFT": ("lFt", "lFt", "lFt", "lft"), "LSK": ("lSh", "lSk", "lSh", "lsk"), "LTH": ("lTh", "lTh", "lTh", "lth"),
         "PV": ("rPv", "rPv", "rPv", None)}


def plate_outputs(rec, get):
    """Our force, centre of pressure and free moment of each platform, analog rate (see validate_walking.py)."""
    zeros, k, out = get("ForcePlatformZeros"), rec.analog_per_frame, []
    for p, (plate, chan) in enumerate(force_platforms(rec), start=1):
        filt = lowpass(rec.analog[:, chan], ANALOG_CUTOFF, rec.analog_rate, ANALOG_REFLECTED)
        z0, z1 = sorted(int(v) for v in zeros[:, p - 1])
        out.append(plate.compute(filt, plate.baseline(filt, (z0 - 1) * k, z1 * k - 1), MIN_FORCE))
    return out


def assignment_from_export(get, foot_prefix, n_plates=2):
    """Which platforms the dataset's software assigned to a foot, per analog sample (n, n_plates) booleans,
    read off the exported foot force. Used to check our own assignment, or in its place (--export-assignment)."""
    F = get(foot_prefix + "Force1")
    plates = [get(f"force{p}") for p in range(1, n_plates + 1)]
    on = np.any(F != 0, axis=1) & np.isfinite(F).all(axis=1)
    out = np.zeros((len(F), n_plates), bool)
    close = lambda a, b: np.all(np.abs(a - b) <= 1e-6 * np.maximum(1.0, np.abs(b)), axis=1)
    for i, f in enumerate(plates):
        out[:, i] = on & close(F, f)
    both = on & ~out.any(axis=1) & close(F, sum(plates))
    out[both] = True
    return out


class Agreement:
    """Force structures (per platform) on which our assignment and the export's agree."""
    def __init__(self):
        self.same, self.differ, self.frames, self.frames_differ = 0, 0, 0, 0
        self.contacts, self.contacts_differ = 0, 0          # structures with more than 20 N at some frame

    def report(self):
        n = self.same + self.differ
        if n:
            print(f"force structures assigned as in the export: {self.same} of {n} ({100.0 * self.same / n:.2f} %); "
                  f"of those above 20 N: {self.contacts - self.contacts_differ} of {self.contacts}; "
                  f"frames inside a differing structure: {self.frames_differ} of {self.frames} platform frames")


def check_kinetics(rec, mat, get, model, pose, body_mass, tally, agreement=None, use_export=False):
    fs, ratio = rec.rate, rec.analog_per_frame
    plates = plate_outputs(rec, get)
    kin = {}
    for name, seg in model.items():
        R, o, _ = pose[name]
        cg = to_lab(R, o, seg.body.cg_local)
        w = angular_velocity(R, fs)
        kin[name] = (R, cg, second_derivative(cg, fs), w, angular_acceleration(w, fs))
        ends, cgn, angn, en = NAMES[name]
        g = name[-2:] if name != "PV" else "PV"
        label = GROUP[g]
        tally.add(f"{label}: centre of mass (m)", cg, get(cgn + "CGPos"))
        tally.add(f"{label}: centre of mass acceleration (m/s2)", kin[name][2], get(cgn + "CGAcc"))
        tally.add(f"{label}: angular velocity (rad/s)", w, get(angn + "AngVel"))
        tally.add(f"{label}: angular acceleration (rad/s2)", kin[name][4], get(angn + "AngAcc"))
        tally.add(f"{label}: centre of mass velocity (m/s)", first_derivative(cg, fs), get(cgn + "CGVel"))
        tally.add(f"{label}: end velocity (m/s)", first_derivative(o, fs), get(ends + "ProxEndVel"))
        if name != "PV":
            tally.add(f"{label}: end velocity (m/s)", first_derivative(to_lab(R, o, [0, 0, -seg.length]), fs), get(ends + "DistEndVel"))
        if en:
            wl = resolve(w, R)
            tally.add(f"{label}: rotational energy (J)", 0.5 * np.sum(seg.body.inertia * wl * wl, axis=1), get(en + "_rotenergy").ravel())
    tally.add("whole-body centre of mass (m)", centre_of_mass([seg.body.mass for seg in model.values()],
                                                             [kin[n][1] for n in model]), get("centerofmass"))
    # a segment's centre of mass relative to the joint below it (the next segment's proximal end), in its own axes
    for s in "RL":
        for seg_name, below, key in (("PV", s + "TH", f"rpv_wrt_{s.lower()}hip"), (s + "TH", s + "SK", f"{s.lower()}th_wrt_{s.lower()}kne"),
                                     (s + "SK", s + "FT", f"{s.lower()}sk_wrt_{s.lower()}ank")):
            g = seg_name[-2:] if seg_name != "PV" else "PV"
            tally.add(f"{GROUP[g]}: centre of mass from the joint below (m)",
                      to_segment_frame(kin[seg_name][0], pose[below][1], kin[seg_name][1]), get(key))
    # which platform pushes on which segment: our rule, compared with what the export shows
    framed = [(at_frames(force, ratio)[:, 2], at_frames(cop, ratio)) for force, cop, _ in plates]
    ours = assignment_masks(framed, {name: kin[name][1] for name in model})
    export = {s: at_frames(assignment_from_export(get, s.lower() + "Ft", len(plates)), ratio) for s in "RL"}
    if agreement is not None:
        for i, (fz, _) in enumerate(framed):
            for a, b in force_structures(fz):
                mine = [n for n in model if ours[n][a:b, i].all()]
                theirs = [s + "FT" for s in "RL" if export[s][a:b, i].all()]
                agreement.same += mine == theirs
                agreement.differ += mine != theirs
                agreement.contacts += fz[a:b].max() > 20
                agreement.contacts_differ += (fz[a:b].max() > 20) and mine != theirs
                agreement.frames_differ += (b - a) * (mine != theirs)
            agreement.frames += len(fz)
    proximal = {}
    for s in "RL":
        F_ground, P_ground, T_ground = np.zeros((rec.n_frames, 3)), np.zeros((rec.n_frames, 3)), np.zeros((rec.n_frames, 3))
        asg = export[s] if use_export else ours[s + "FT"]
        moment_sum = np.zeros((rec.n_frames, 3))
        for i, (force, cop, free) in enumerate(plates):
            F, P, T = ground_wrench(at_frames(force, ratio), at_frames(cop, ratio), at_frames(free, ratio))
            F, P, T = (np.where(asg[:, i:i + 1], v, 0.0) for v in (F, P, T))
            F_ground += F; moment_sum += np.cross(P, F) + T                     # moment about the lab origin
        below = None
        for name in ("FT", "SK", "TH"):
            seg = model[s + name]; R, cg, acc, w, al = kin[s + name]
            P = pose[s + name][1]
            if below is None:
                # the ground wrench, expressed as a force at the centre of mass plus a couple
                Fd, Md, Pd = F_ground, moment_sum - np.cross(cg, F_ground), cg
            else:
                Fb, Mb, Pb = below
                Fd, Md, Pd = -Fb, -Mb, Pb
            Fp, Mp = newton_euler(seg.body, R, cg, acc, w, al, P, Fd, Md, Pd)
            ends = NAMES[s + name][0]
            tally.add(f"{GROUP[name]}: proximal force (N)", Fp, get(ends + "ProxEndForce"))
            tally.add(f"{GROUP[name]}: proximal moment (N m)", Mp, get(ends + "ProxEndTorque"))
            proximal[s + name] = (Fp, Mp, P)
            below = (Fp, Mp, P)
        sign = LEFT_ANGLE_SIGNS if s == "L" else 1.0
        for joint, dist, prox in (("ankle", s + "FT", s + "SK"), ("knee", s + "SK", s + "TH"), ("hip", s + "TH", "PV")):
            Fp, Mp, _ = proximal[dist]; Rp = kin[prox][0]
            m_local = resolve(Mp, Rp) / body_mass
            j = f"{s.lower()}_{joint[:3]}"
            tally.add(f"{joint} moment (N m/kg)", m_local * sign, get(j + "_moment"))
            tally.add(f"{joint} power (W/kg)", joint_power(m_local, kin[dist][3], kin[prox][3], Rp), get(j + "_power"))
            tally.add(f"{joint} force (N/kg)", resolve(Fp, Rp) / body_mass, get(j + "_force_loc"))
            tally.add(f"{joint} angular velocity (deg/s)",
                      np.degrees(joint_angular_velocity(kin[prox][3], kin[dist][3], kin[dist][0])) * sign, get(j + "_vel"))

    # the pelvis carries both thighs: their proximal loads, reversed, combined about the pelvis centre of mass
    R, cg, acc, w, al = kin["PV"]
    Fd, Md = np.zeros_like(cg), np.zeros_like(cg)
    for s in "RL":
        Fp, Mp, P = proximal[s + "TH"]
        Fd -= Fp; Md += -Mp + np.cross(P - cg, -Fp)
    Fp, Mp = newton_euler(model["PV"].body, R, cg, acc, w, al, pose["PV"][1], Fd, Md, cg)
    tally.add("pelvis: proximal force (N)", Fp, get("rPvProxEndForce"))
    tally.add("pelvis: proximal moment (N m)", Mp, get("rPvProxEndTorque"))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("dataset")
    ap.add_argument("--participants", type=int, nargs="*", default=list(range(1, 11)))
    ap.add_argument("--trials", type=int, nargs="*", default=list(range(1, 34)))
    ap.add_argument("--no-kinetics", action="store_true", help="segment kinematics only")
    ap.add_argument("--export-assignment", action="store_true",
                    help="take the platform-to-foot assignment from the export instead of our rule")
    a = ap.parse_args()
    tally, n, agreement = Tally(), 0, Agreement()
    for p in a.participants:
        template = find(a.dataset, f"p{p}modeltemplate.mdh")
        parsed = read_template(template) if template else None
        standing = find(a.dataset, f"p{p}_standing*.c3d")
        if not parsed or not standing:
            if any(find(a.dataset, f"p{p}export_T{t:02d}.mat") for t in a.trials):
                print(f"participant {p}: no usable model template or standing recording, skipped")
            continue
        hip_right, foot_radius, body_mass = parsed
        S = standing_positions(Recording(standing))
        model = build_model(S, hip_right, foot_radius, body_mass)
        # consistency of the stored hip offsets with the published regression: the leg length that gives
        # the stored lateral offset must also give the other two
        asis = float(np.linalg.norm(S["RASI"] - S["LASI"]))
        leg = ((asis / 2 - hip_right[0]) / np.sin(np.radians(28.4)) + 0.0153) / 0.115
        tally.add("hip offsets: regression - stored (m)", davis_hip_centre(leg, asis), hip_right)
        for t in a.trials:
            c3d_path, mat_path = find(a.dataset, f"p{p}_trial{t}.c3d"), find(a.dataset, f"p{p}export_T{t:02d}.mat")
            if c3d_path and mat_path and check_trial(c3d_path, mat_path, model, hip_right, tally, body_mass,
                                                             not a.no_kinetics, agreement, a.export_assignment):
                n += 1
                print(f"checked participant {p} trial {t}", flush=True)
    print(f"trials checked: {n}")
    tally.report()
    agreement.report()


if __name__ == "__main__":
    main()
