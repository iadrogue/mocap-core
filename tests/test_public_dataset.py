"""Runs only when the public walking dataset is available: set MOCAPCORE_WALKING_DATA to its folder."""
import glob
import os
import sys

import numpy as np
import pytest

DATA = os.environ.get("MOCAPCORE_WALKING_DATA")
pytestmark = pytest.mark.skipif(not DATA, reason="MOCAPCORE_WALKING_DATA not set (see validation/README.md)")
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "validation"))


def test_first_available_trial_matches_the_reference():
    import validate_walking as v
    mats = sorted(p for p in glob.glob(os.path.join(DATA, "**", "*exported data", "*", "*.mat"), recursive=True)
                  if not os.path.basename(p).startswith("._"))
    assert mats, "no exported trials found"
    b = os.path.basename(mats[0]); part = int(b.split("export")[0][1:]); trial = int(b.split("_T")[1][:2])
    c3d = glob.glob(os.path.join(DATA, "**", f"p{part}_trial{trial}.c3d"), recursive=True)[0]
    v.MIN_FORCE = -5.0
    t = v.Tally(); v.check_trial(c3d, mats[0], t)
    share = {k: s / n for k, (s, n, _) in t.rows.items()}
    for k in ("markers, as recorded (m)", "markers, low-pass 6 Hz (m)", "analog, as recorded (V)", "analog, low-pass 25 Hz (V)"):
        assert share[k] == 1.0, k
    assert share["ground reaction force (N)"] > 0.99
    assert share["centre of pressure, load > 50 N (m)"] > 0.99
    assert share["free moment, load > 50 N (N m)"] > 0.97
