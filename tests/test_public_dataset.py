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
    for k in ("markers, as recorded (m)", "marker residual and camera mask", "markers, low-pass 6 Hz (m)",
              "analog, as recorded (V)", "analog, low-pass 25 Hz (V)"):
        assert share[k] == 1.0, k
    assert share["ground reaction force (N)"] > 0.99
    assert share["centre of pressure, load > 50 N (m)"] > 0.99
    assert share["free moment, load > 50 N (N m)"] > 0.97


def _first_participant():
    import validate_walking_model as v
    for template in sorted(glob.glob(os.path.join(DATA, "**", "p*modeltemplate.mdh"), recursive=True)):
        part = int(os.path.basename(template).split("model")[0][1:])
        parsed = v.read_template(template)
        mats = sorted(p for p in glob.glob(os.path.join(DATA, "**", f"p{part}export_T*.mat"), recursive=True)
                      if not os.path.basename(p).startswith("._"))
        standing = v.find(DATA, f"p{part}_standing*.c3d")
        if parsed and mats and standing:
            break
    else:
        pytest.skip("no participant with a model template, a standing recording and an exported trial")
    from mocapcore import Recording, standing_positions
    model = v.make_model(standing_positions(Recording(standing)), *parsed)
    trial = int(os.path.basename(mats[0]).split("_T")[1][:2])
    return v, model, parsed, v.find(DATA, f"p{part}_trial{trial}.c3d"), mats[0]


def test_segment_model_matches_the_reference():
    # kinetics with the export's own platform assignment, so that only the mechanics are compared
    v, model, parsed, c3d, mat = _first_participant()
    t = v.Tally()
    assert v.check_trial(c3d, mat, model, parsed[0], t, parsed[2], True, None, True)
    worst = {k: max(d.max() for d in rows) for k, rows in t.rows.items()}
    for k in ("pelvis: proximal end (m)", "hip joint centre (m)", "shank: proximal end (m)", "shank: distal end (m)",
              "foot: proximal end (m)", "foot: distal end (m)"):
        assert worst[k] < 5e-6, k
    assert worst["thigh: proximal end (m)"] < 2e-3 and worst["ankle angle (deg)"] < 0.01
    assert worst["hip angle (deg)"] < 1.0 and worst["knee angle (deg)"] < 1.0
    assert worst["ankle moment (N m/kg)"] < 1e-3 and worst["foot: proximal force (N)"] < 0.05
    assert worst["knee moment (N m/kg)"] < 0.05 and worst["hip moment (N m/kg)"] < 0.05


def test_force_assignment_rule_matches_the_reference():
    v, model, parsed, c3d, mat = _first_participant()
    a = v.Agreement()
    assert v.check_trial(c3d, mat, model, parsed[0], v.Tally(), parsed[2], True, a, False)
    assert a.same / (a.same + a.differ) > 0.97
    assert a.contacts - a.contacts_differ >= 0.95 * a.contacts


@pytest.mark.parametrize("part,trial", [(5, 15), (9, 15), (6, 1)])
def test_filter_end_samples_match_the_reference(part, trial):
    """Trials whose last filtered samples depend on the single-precision end reflection."""
    import validate_walking as v
    c3d = glob.glob(os.path.join(DATA, "**", f"p{part}_trial{trial}.c3d"), recursive=True)
    mat = glob.glob(os.path.join(DATA, "**", f"p{part}export_T{trial:02d}.mat"), recursive=True)
    if not c3d or not mat:
        pytest.skip(f"participant {part} trial {trial} not unpacked")
    v.MIN_FORCE = -5.0
    t = v.Tally(); v.check_trial(c3d[0], mat[0], t)
    share = {k: s / n for k, (s, n, _) in t.rows.items()}
    assert share["markers, low-pass 6 Hz (m)"] == 1.0
    assert share["analog, low-pass 25 Hz (V)"] == 1.0
