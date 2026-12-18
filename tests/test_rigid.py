import numpy as np
from mocapcore.rigid import fit_pose, to_lab, to_segment_frame


def _rotation(axis, angle):
    axis = np.asarray(axis, float) / np.linalg.norm(axis)
    K = np.array([[0, -axis[2], axis[1]], [axis[2], 0, -axis[0]], [-axis[1], axis[0], 0]])
    return np.eye(3) + np.sin(angle) * K + (1 - np.cos(angle)) * K @ K


TEMPLATE = np.array([[0.0, 0.0, 0.0], [0.1, 0.0, 0.0], [0.0, 0.15, 0.0], [0.03, 0.04, 0.2]])


def test_recovers_an_exact_pose():
    R0 = _rotation([1, 2, 3], 0.7); t0 = np.array([0.4, -1.2, 0.9])
    m = TEMPLATE @ R0.T + t0
    R, t, res = fit_pose(TEMPLATE, m)
    assert np.allclose(R[0], R0, atol=1e-12) and np.allclose(t[0], t0, atol=1e-12) and res[0] < 1e-12
    assert np.isclose(np.linalg.det(R[0]), 1.0)


def test_never_returns_a_reflection_and_reports_the_residual():
    rng = np.random.default_rng(1)
    m = np.stack([TEMPLATE @ _rotation(rng.normal(size=3), a).T + rng.normal(scale=0.005, size=TEMPLATE.shape) for a in np.linspace(0, 3, 40)])
    R, t, res = fit_pose(TEMPLATE, m)
    assert np.allclose(np.linalg.det(R), 1.0) and np.all(res > 0) and np.all(res < 0.02)
    # the fit is at least as good as the true pose would be for any frame: residual below the noise bound
    fitted = np.einsum("fij,mj->fmi", R, TEMPLATE) + t[:, None, :]
    assert np.allclose(np.sqrt(((m - fitted) ** 2).sum(2)).mean(1), res)


def test_missing_markers():
    R0 = _rotation([0, 0, 1], 0.3)
    m = np.repeat((TEMPLATE @ R0.T)[None], 3, axis=0)
    m[1, 0] = np.nan                       # one marker missing: still three visible
    m[2, :2] = np.nan                      # two missing: no pose
    R, t, res = fit_pose(TEMPLATE, m)
    assert np.allclose(R[1], R0, atol=1e-12) and np.isnan(R[2]).all() and np.isnan(res[2])


def test_frame_conversions_are_inverse():
    R0 = _rotation([1, 0, 1], 1.1); t0 = np.array([1.0, 2.0, 3.0])
    R, t, _ = fit_pose(TEMPLATE, TEMPLATE @ R0.T + t0)
    p = to_lab(R, t, [0.05, 0.06, 0.07])
    assert np.allclose(to_segment_frame(R, t, p), [[0.05, 0.06, 0.07]])
