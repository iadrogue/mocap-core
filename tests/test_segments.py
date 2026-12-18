import numpy as np
from mocapcore import End, Segment, segment_frame, pelvis_frame, davis_hip_centre, cardan_xyz


def _rot(axis, angle):
    axis = np.asarray(axis, float) / np.linalg.norm(axis)
    K = np.array([[0, -axis[2], axis[1]], [axis[2], 0, -axis[0]], [-axis[1], axis[0], 0]])
    return np.eye(3) + np.sin(angle) * K + (1 - np.cos(angle)) * K @ K


R0 = _rot([1, 2, 3], 0.6)
O0 = np.array([0.3, 1.1, 0.8])
lab = lambda p: R0 @ np.asarray(p, float) + O0


def test_frame_from_four_coplanar_markers():
    f = segment_frame(End(lateral=lab([0.06, 0, 0.004]), medial=lab([-0.06, 0, -0.004])),
                      End(lateral=lab([0.04, 0, -0.397]), medial=lab([-0.04, 0, -0.403])))
    assert np.allclose(f.R, R0, atol=1e-12) and np.allclose(f.origin, O0, atol=1e-12) and np.isclose(f.length, 0.4)


def test_mirror_turns_x_and_y():
    ends = (End(lateral=lab([0.06, 0, 0]), medial=lab([-0.06, 0, 0])), End(lateral=lab([0.04, 0, -0.4]), medial=lab([-0.04, 0, -0.4])))
    a, b = segment_frame(*ends), segment_frame(*ends, mirror=True)
    assert np.allclose(b.R, a.R * [-1, -1, 1]) and np.isclose(np.linalg.det(b.R), 1.0)


def test_joint_centre_and_pair():
    f = segment_frame(End(joint=lab([0, 0, 0])), End(lateral=lab([0.05, 0, -0.4]), medial=lab([-0.05, 0, -0.4])))
    assert np.allclose(f.R, R0, atol=1e-12) and np.allclose(f.origin, O0, atol=1e-12)


def test_lateral_marker_with_radius():
    r, L = 0.05, 0.15
    f = segment_frame(End(lateral=lab([0.04, 0, 0]), medial=lab([-0.04, 0, 0])), End(lateral=lab([r, 0, -L]), radius=r))
    assert np.allclose(f.R, R0, atol=1e-10) and np.allclose(f.origin, O0, atol=1e-10) and np.isclose(f.length, L)


def test_out_of_plane_points_are_shared_out():
    # four points that do not lie in one plane: the frame is a compromise, and the residuals balance
    f = segment_frame(End(lateral=lab([0.06, 0.01, 0]), medial=lab([-0.06, -0.01, 0])),
                      End(lateral=lab([0.04, -0.01, -0.4]), medial=lab([-0.04, 0.01, -0.4])))
    assert np.allclose(f.origin, O0, atol=1e-9)
    assert np.isclose(np.linalg.det(f.R), 1.0) and abs(np.degrees(np.arccos(f.R[:, 2] @ R0[:, 2]))) < 1e-6


def test_pelvis_frame():
    f = pelvis_frame(lab([0.12, 0, 0]), lab([-0.12, 0, 0]), lab([0, -0.2, 0]))
    assert np.allclose(f.R, R0, atol=1e-12) and np.allclose(f.origin, O0, atol=1e-12) and np.isclose(f.length, 0.12)
    g = pelvis_frame(lab([0.12, 0, 0]), lab([-0.12, 0, 0]), lab([0.03, -0.2, 0]))        # sacrum marker off-centre
    assert np.allclose(g.R[:, 2], R0[:, 2], atol=1e-12) and not np.allclose(g.origin, O0, atol=1e-4)


def test_davis_hip_centre():
    # values stored with the public dataset for one participant (six decimals)
    got = davis_hip_centre(0.869504, 0.218272)
    assert np.allclose(got, [0.068854, -0.049195, -0.094319], atol=2e-6)
    assert np.allclose(davis_hip_centre(0.869504, 0.218272, side="left"), got * [-1, 1, 1])


def test_tracking_and_angles():
    f = segment_frame(End(lateral=lab([0.06, 0, 0]), medial=lab([-0.06, 0, 0])), End(lateral=lab([0.04, 0, -0.4]), medial=lab([-0.04, 0, -0.4])))
    stand = {k: lab(v) for k, v in {"a": [0.06, 0, 0], "b": [-0.06, 0, 0], "c": [0.02, 0.05, -0.2], "d": [0.04, 0, -0.4]}.items()}
    seg = Segment(f, stand)
    assert np.allclose(seg.local(lab([0.01, 0.02, 0.03])), [0.01, 0.02, 0.03])
    angles = np.radians([[10.0, -5.0, 20.0], [-40.0, 12.0, 3.0]])
    moves = [_rot([1, 0, 0], a) @ _rot([0, 1, 0], b) @ _rot([0, 0, 1], c) for a, b, c in angles]
    markers = {k: np.array([R0 @ M @ R0.T @ (p - O0) + O0 for M in moves]) for k, p in stand.items()}
    R, o, res = seg.track(markers)
    assert np.allclose(o, O0) and res.max() < 1e-12
    assert np.allclose(cardan_xyz(np.broadcast_to(R0, R.shape), R), np.degrees(angles))
    assert np.allclose(cardan_xyz(R, R, R0, R0 @ _rot([1, 0, 0], 1.0)), cardan_xyz(R0, R0 @ _rot([1, 0, 0], -1.0)))
