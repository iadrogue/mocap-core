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
                       standing_positions, to_lab, cardan_xyz)

MARKER_CUTOFF, MARKER_REFLECTED = 6.0, 120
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
    if len(hip) != 3 or not radius:
        return None
    return np.array(hip), float(radius.group(1))


def build_model(S, hip_right, foot_radius):
    """S: standing marker positions. Returns the segments, their standing frames and the hip offsets."""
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


def check_trial(c3d_path, mat_path, model, hip_right, tally):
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
    for s in "RL":
        sign = LEFT_ANGLE_SIGNS if s == "L" else 1.0
        for joint, prox, dist, standing in (("hip", "PV", s + "TH", False), ("knee", s + "TH", s + "SK", False), ("ankle", s + "SK", s + "FT", True)):
            extra = (model[prox].frame.R, model[dist].frame.R) if standing else ()
            ang = cardan_xyz(pose[prox][0], pose[dist][0], *extra) * sign
            tally.add(f"{joint} angle (deg)", ang, get(f"{s.lower()}_{joint[:3]}_angle")[:, :3], wrap=True)
    return True


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("dataset")
    ap.add_argument("--participants", type=int, nargs="*", default=list(range(1, 11)))
    ap.add_argument("--trials", type=int, nargs="*", default=list(range(1, 34)))
    a = ap.parse_args()
    tally, n = Tally(), 0
    for p in a.participants:
        template = find(a.dataset, f"p{p}modeltemplate.mdh")
        parsed = read_template(template) if template else None
        standing = find(a.dataset, f"p{p}_standing*.c3d")
        if not parsed or not standing:
            if any(find(a.dataset, f"p{p}export_T{t:02d}.mat") for t in a.trials):
                print(f"participant {p}: no usable model template or standing recording, skipped")
            continue
        hip_right, foot_radius = parsed
        S = standing_positions(Recording(standing))
        model = build_model(S, hip_right, foot_radius)
        # consistency of the stored hip offsets with the published regression: the leg length that gives
        # the stored lateral offset must also give the other two
        asis = float(np.linalg.norm(S["RASI"] - S["LASI"]))
        leg = ((asis / 2 - hip_right[0]) / np.sin(np.radians(28.4)) + 0.0153) / 0.115
        tally.add("hip offsets: regression - stored (m)", davis_hip_centre(leg, asis), hip_right)
        for t in a.trials:
            c3d_path, mat_path = find(a.dataset, f"p{p}_trial{t}.c3d"), find(a.dataset, f"p{p}export_T{t:02d}.mat")
            if c3d_path and mat_path and check_trial(c3d_path, mat_path, model, hip_right, tally):
                n += 1
                print(f"checked participant {p} trial {t}", flush=True)
    print(f"trials checked: {n}")
    tally.report()


if __name__ == "__main__":
    main()
