"""Value-by-value check against the public walking dataset of van der Zee, Mundinger and Kuo (2022, CC0).

    python validation/validate_walking.py /path/to/dataset [--participants 1 2] [--trials 1 2 3]

The dataset folder must hold the unpacked "Level 1 - C3D files" and "Level 3 - MATLAB files" (see
validation/README.md). For every trial the raw recording is read and processed with mocapcore, and each
value is compared with the one the dataset authors exported from their processing software. "identical"
means equal as single-precision numbers, which is the precision the reference values are stored in.
"""
from __future__ import annotations

import argparse
import glob
import os
import sys

import numpy as np
import scipy.io as sio

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "src"))
from mocapcore import Recording, lowpass, force_platforms            # noqa: E402

F32 = np.float32
MARKER_CUTOFF, MARKER_REFLECTED = 6.0, 120          # as documented by the dataset authors
ANALOG_CUTOFF, ANALOG_REFLECTED = 25.0, 6
MIN_FORCE = None                                    # set by --min-force


def unwrap(x):
    while isinstance(x, np.ndarray) and x.dtype == object and x.size:
        x = x.flat[0]
    return x


class Tally:
    def __init__(self):
        self.rows = {}
        self.skipped = {}

    def add(self, name, ours, ref):
        ours, ref = np.asarray(ours, float), np.asarray(ref, float)
        if ours.shape != ref.shape:                                 # signal absent from the export
            self.skipped[name] = self.skipped.get(name, 0) + 1
            return
        both_nan = np.isnan(ours) & np.isnan(ref)
        same = (ours.astype(F32) == ref.astype(F32)) | both_nan
        with np.errstate(invalid="ignore"):
            d = np.abs(ours - ref)
        d = d[np.isfinite(d)]
        r = self.rows.setdefault(name, [0, 0, 0.0])
        r[0] += int(same.sum()); r[1] += same.size; r[2] = max(r[2], float(d.max()) if d.size else 0.0)

    def report(self):
        print(f"{'signal':38s} {'values':>12s} {'identical':>12s} {'share':>10s} {'largest difference':>20s}")
        for k, (same, n, worst) in self.rows.items():
            print(f"{k:38s} {n:12d} {same:12d} {100 * same / n:9.4f}% {worst:20.3e}")
        for k, v in self.skipped.items():
            print(f"not compared: {k}: {v} signal(s)")


def check_trial(c3d_path, mat_path, tally):
    rec = Recording(c3d_path)
    m = sio.loadmat(mat_path)
    get = lambda k: unwrap(m[k])
    meta = rec.residuals_and_cameras()
    for j, lab in enumerate(rec.labels):
        ref = get(lab + "_pos")
        if ref.ndim != 2 or ref.shape[0] != rec.n_frames:
            tally.skipped["marker absent from the export"] = tally.skipped.get("marker absent from the export", 0) + 1
            continue
        tally.add("markers, as recorded (m)", rec.points[:, j, :], ref[:, :3])
        if meta is not None:
            tally.add("marker residual and camera mask", meta[:, j, :], ref[:, 3:5])
        tally.add("markers, low-pass 6 Hz (m)", lowpass(rec.points[:, j, :], MARKER_CUTOFF, rec.rate, MARKER_REFLECTED),
                  get(lab + "_pos_proc")[:, :3] if get(lab + "_pos_proc").ndim == 2 and get(lab + "_pos_proc").shape[0] == rec.n_frames else np.empty((0, 0)))
    zeros = get("ForcePlatformZeros")                               # zero range per platform (marker frames, 1-based)
    k = rec.analog_per_frame
    for p, (plate, chan) in enumerate(force_platforms(rec), start=1):
        raw = rec.analog[:, chan]
        names = [f"{q}{p}{a}" for q in "fm" for a in "xyz"]
        tally.add("analog, as recorded (V)", raw, np.column_stack([get(n + "original")[:, 0] for n in names]))
        filt = lowpass(raw, ANALOG_CUTOFF, rec.analog_rate, ANALOG_REFLECTED)
        tally.add("analog, low-pass 25 Hz (V)", filt, np.column_stack([get(n + "processed")[:, 0] for n in names]))
        z0, z1 = sorted(int(v) for v in zeros[:, p - 1])
        base = plate.baseline(filt, (z0 - 1) * k, z1 * k - 1)
        force, cop, free = plate.compute(filt, base, MIN_FORCE)
        rf, rc, rm = get(f"force{p}"), get(f"cop{p}"), get(f"freemoment{p}")
        tally.add("ground reaction force (N)", force, rf)
        tally.add("centre of pressure (m)", cop, rc)
        tally.add("free moment (N m)", free, rm)
        loaded = np.abs(rf[:, 2]) > 50.0                           # away from foot contact and toe-off
        tally.add("centre of pressure, load > 50 N (m)", cop[loaded], rc[loaded])
        tally.add("free moment, load > 50 N (N m)", free[loaded], rm[loaded])


def main(argv=None):
    global MIN_FORCE
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("dataset")
    ap.add_argument("--participants", type=int, nargs="*")
    ap.add_argument("--trials", type=int, nargs="*")
    ap.add_argument("--min-force", type=float, default=None)
    a = ap.parse_args(argv)
    MIN_FORCE = a.min_force
    c3d_root = glob.glob(os.path.join(a.dataset, "**", "Level 1 - C3D files"), recursive=True)
    mat_root = glob.glob(os.path.join(a.dataset, "**", "*exported data"), recursive=True)
    if not c3d_root or not mat_root:
        sys.exit("dataset folders not found: see validation/README.md")
    tally = Tally(); n = 0
    for mat_path in sorted(glob.glob(os.path.join(mat_root[0], "*", "*.mat"))):
        b = os.path.basename(mat_path)
        if b.startswith("._"):
            continue
        part = int(b.split("export")[0][1:]); trial = int(b.split("_T")[1][:2])
        if (a.participants and part not in a.participants) or (a.trials and trial not in a.trials):
            continue
        c3d_path = os.path.join(c3d_root[0], f"p{part}_c3dfiles", f"p{part}_trial{trial}.c3d")
        if not os.path.exists(c3d_path):
            continue
        check_trial(c3d_path, mat_path, tally); n += 1
        print(f"checked participant {part} trial {trial}", file=sys.stderr)
    print(f"trials checked: {n}")
    tally.report()


if __name__ == "__main__":
    main()
