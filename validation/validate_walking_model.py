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
from mocapcore import (Recording, lowpass, standing_positions, to_lab, to_segment_frame, force_platforms, davis_hip_centre,
                       first_derivative, resolve, at_frames, force_structures, assignment_masks,
                       LowerBodyModel, ground_on_feet)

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


def make_model(S, hip_right, foot_radius, body_mass=None):
    """The library's lower-body model, calibrated on standing positions S."""
    return LowerBodyModel(S, hip_right, foot_radius, body_mass)


def build_model(S, hip_right, foot_radius, body_mass=None):
    """The model's segments as a dict (kept for older research scripts)."""
    return make_model(S, hip_right, foot_radius, body_mass).segments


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
    """model: a LowerBodyModel (or, for older callers, its segments dict with hip_right and body_mass)."""
    if isinstance(model, dict):
        raise TypeError("pass the LowerBodyModel from make_model()")
    rec = Recording(c3d_path)
    mat = sio.loadmat(mat_path)
    get = lambda k: unwrap(mat[k]).astype(float)
    if any(k not in rec.labels for k in model.marker_names):
        return False
    markers = {k: lowpass(rec.marker(k), MARKER_CUTOFF, rec.rate, MARKER_REFLECTED) for k in model.marker_names}
    pose = model.track(markers)
    for name, seg in model.segments.items():
        R, o, res = pose[name]
        g = GROUP[name[-2:]]
        tally.add(f"{g}: proximal end (m)", o, get(EXPORT[name] + "ProxEndPos"))
        tally.add(f"{g}: distal end (m)", to_lab(R, o, [0, 0, -seg.length]), get(EXPORT[name] + "DistEndPos"))
        tally.add(f"{g}: tracking residual (m)", res, get(EXPORT[name] + "SegResidual").ravel()[:len(res)])
    hips = model.hip_centres(pose)
    tally.add("hip joint centre (m)", hips["R"], get("HHR"))
    tally.add("hip joint centre (m)", hips["L"], get("HHL"))
    if kinetics:
        check_kinetics(rec, mat, get, model, pose, tally, agreement, use_export)
    for key, ang in model.joint_angles(pose).items():
        s, joint = key.split()
        sign = LEFT_ANGLE_SIGNS if s == "L" else 1.0
        tally.add(f"{joint} angle (deg)", ang * sign, get(f"{s.lower()}_{joint[:3]}_angle")[:, :3], wrap=True)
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


def check_kinetics(rec, mat, get, model, pose, tally, agreement=None, use_export=False):
    fs, ratio = rec.rate, rec.analog_per_frame
    segs = model.segments
    kin = model.kinematics(pose, fs)
    for name, seg in segs.items():
        k = kin[name]; R, o, _ = pose[name]
        ends, cgn, angn, en = NAMES[name]
        label = GROUP[name[-2:] if name != "PV" else "PV"]
        tally.add(f"{label}: centre of mass (m)", k.cg, get(cgn + "CGPos"))
        tally.add(f"{label}: centre of mass acceleration (m/s2)", k.cg_acc, get(cgn + "CGAcc"))
        tally.add(f"{label}: angular velocity (rad/s)", k.omega, get(angn + "AngVel"))
        tally.add(f"{label}: angular acceleration (rad/s2)", k.alpha, get(angn + "AngAcc"))
        tally.add(f"{label}: centre of mass velocity (m/s)", first_derivative(k.cg, fs), get(cgn + "CGVel"))
        tally.add(f"{label}: end velocity (m/s)", first_derivative(o, fs), get(ends + "ProxEndVel"))
        if name != "PV":
            tally.add(f"{label}: end velocity (m/s)", first_derivative(to_lab(R, o, [0, 0, -seg.length]), fs), get(ends + "DistEndVel"))
        if en:
            wl = resolve(k.omega, R)
            tally.add(f"{label}: rotational energy (J)", 0.5 * np.sum(seg.body.inertia * wl * wl, axis=1), get(en + "_rotenergy").ravel())
    tally.add("whole-body centre of mass (m)", model.centre_of_mass(kin), get("centerofmass"))
    # a segment's centre of mass relative to the joint below it (the next segment's proximal end), in its own axes
    for s in "RL":
        for seg_name, below, key in (("PV", s + "TH", f"rpv_wrt_{s.lower()}hip"), (s + "TH", s + "SK", f"{s.lower()}th_wrt_{s.lower()}kne"),
                                     (s + "SK", s + "FT", f"{s.lower()}sk_wrt_{s.lower()}ank")):
            label = GROUP[seg_name[-2:] if seg_name != "PV" else "PV"]
            tally.add(f"{label}: centre of mass from the joint below (m)",
                      to_segment_frame(kin[seg_name].R, pose[below][1], kin[seg_name].cg), get(key))
    # ground reaction per platform at the marker frames, and which platform pushes on which segment
    plates = [tuple(at_frames(v, ratio) for v in out) for out in plate_outputs(rec, get)]
    ours = assignment_masks([(f[:, 2], c) for f, c, _ in plates], {name: kin[name].cg for name in segs})
    export = {s: at_frames(assignment_from_export(get, s.lower() + "Ft", len(plates)), ratio) for s in "RL"}
    if agreement is not None:
        for i, (f, _, _) in enumerate(plates):
            fz = f[:, 2]
            for a, b in force_structures(fz):
                mine = [n for n in segs if ours[n][a:b, i].all()]
                theirs = [s + "FT" for s in "RL" if export[s][a:b, i].all()]
                agreement.same += mine == theirs
                agreement.differ += mine != theirs
                agreement.contacts += fz[a:b].max() > 20
                agreement.contacts_differ += (fz[a:b].max() > 20) and mine != theirs
                agreement.frames_differ += (b - a) * (mine != theirs)
            agreement.frames += len(fz)
    masks = {s: export[s] if use_export else ours[s + "FT"] for s in "RL"}
    loads = model.inverse_dynamics(pose, kin, ground_on_feet(plates, masks))
    for name, (Fp, Mp, _) in loads.items():
        label = GROUP[name[-2:] if name != "PV" else "PV"]
        tally.add(f"{label}: proximal force (N)", Fp, get(NAMES[name][0] + "ProxEndForce"))
        tally.add(f"{label}: proximal moment (N m)", Mp, get(NAMES[name][0] + "ProxEndTorque"))
    for key, q in model.joint_loads(pose, kin, loads).items():
        s, joint = key.split()
        sign = LEFT_ANGLE_SIGNS if s == "L" else 1.0
        j = f"{s.lower()}_{joint[:3]}"
        tally.add(f"{joint} moment (N m/kg)", q["moment"] * sign, get(j + "_moment"))
        tally.add(f"{joint} power (W/kg)", q["power"], get(j + "_power"))
        tally.add(f"{joint} force (N/kg)", q["force"], get(j + "_force_loc"))
        tally.add(f"{joint} angular velocity (deg/s)", np.degrees(q["angular_velocity"]) * sign, get(j + "_vel"))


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
        model = make_model(S, hip_right, foot_radius, body_mass)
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
