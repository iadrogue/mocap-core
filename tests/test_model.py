import numpy as np

from mocapcore import LowerBodyModel, davis_hip_centre, ground_on_feet


def _standing():
    """A plausible standing posture (metres, x right, y forward, z up)."""
    S = {"RASI": [0.12, 0.05, 0.95], "LASI": [-0.12, 0.05, 0.95], "SACR": [0.0, -0.12, 0.97]}
    for s, x in (("R", 0.1), ("L", -0.1)):
        out = 1.0 if s == "R" else -1.0
        S.update({s + "GTR": [x + out * 0.08, 0.0, 0.88], s + "LEP": [x + out * 0.05, 0.0, 0.5],
                  s + "MEP": [x - out * 0.05, 0.0, 0.5], s + "LML": [x + out * 0.035, -0.01, 0.08],
                  s + "MML": [x - out * 0.035, 0.0, 0.09], s + "5TH": [x + out * 0.045, 0.12, 0.03],
                  s + "CAL": [x, -0.06, 0.03],
                  s + "TH1": [x + out * 0.07, 0.05, 0.75], s + "TH2": [x + out * 0.07, 0.07, 0.65], s + "TH3": [x + out * 0.06, 0.03, 0.62],
                  s + "SH1": [x + out * 0.05, 0.05, 0.35], s + "SH2": [x + out * 0.05, 0.06, 0.25], s + "SH3": [x + out * 0.04, 0.03, 0.22]})
    return {k: np.array(v, float) for k, v in S.items()}


def test_standing_pose_is_reproduced_and_angles_are_neutral():
    S = _standing()
    model = LowerBodyModel(S, davis_hip_centre(0.88, 0.24), foot_radius=0.048, body_mass=70.0)
    markers = {k: np.tile(S[k], (5, 1)) for k in model.marker_names}
    poses = model.track(markers)
    for name, seg in model.segments.items():
        assert np.allclose(poses[name][1], seg.frame.origin, atol=1e-9)
        assert np.allclose(poses[name][0], seg.frame.R, atol=1e-9)
    ang = model.joint_angles(poses)
    assert np.allclose(ang["R ankle"], 0.0, atol=1e-7) and np.allclose(ang["L ankle"], 0.0, atol=1e-7)
    total = sum(seg.body.mass for seg in model.segments.values())
    assert np.isclose(total, 70.0 * (0.142 + 2 * (0.1 + 0.0465 + 0.0145)))


def test_static_inverse_dynamics_balances_weight():
    S = _standing()
    model = LowerBodyModel(S, davis_hip_centre(0.88, 0.24), foot_radius=0.048, body_mass=70.0)
    n = 7
    poses = model.track({k: np.tile(S[k], (n, 1)) for k in model.marker_names})
    kin = model.kinematics(poses, 100.0)
    for k in kin.values():                                      # standing still: no accelerations
        k.cg_acc[:] = 0.0; k.omega[:] = 0.0; k.alpha[:] = 0.0
    feet = {s: kin[s + "FT"].cg for s in "RL"}
    plates = [(np.tile([0.0, 0.0, 300.0], (n, 1)), feet["R"] * [1, 1, 0], np.zeros((n, 3))),
              (np.tile([0.0, 0.0, 300.0], (n, 1)), feet["L"] * [1, 1, 0], np.zeros((n, 3)))]
    masks = {"R": np.tile([True, False], (n, 1)), "L": np.tile([False, True], (n, 1))}
    loads = model.inverse_dynamics(poses, kin, ground_on_feet(plates, masks))
    legs = sum(model.segments[s + g].body.mass for s in "RL" for g in ("TH", "SK", "FT"))
    pelvis = model.segments["PV"].body.mass
    # what is left for the trunk to carry: 600 N of support minus the weight of pelvis and legs
    assert np.allclose(loads["PV"][0][:, 2], -(600.0 - 9.81 * (legs + pelvis)), atol=1e-9)
    # the foot pushes its own weight less on the shank
    assert np.allclose(loads["RFT"][0][:, 2], -(300.0 - 9.81 * model.segments["RFT"].body.mass), atol=1e-9)
    j = model.joint_loads(poses, kin, loads)
    assert set(j) == {f"{s} {x}" for s in "RL" for x in ("hip", "knee", "ankle")}
