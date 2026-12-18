import numpy as np
from mocapcore import ForcePlatform

CORNERS = [[0.0, 600.0, 0.0], [400.0, 600.0, 0.0], [400.0, 0.0, 0.0], [0.0, 0.0, 0.0]]     # mm, C3D order


def test_axes_and_centre_from_corners():
    p = ForcePlatform(CORNERS)
    assert np.allclose(p.R, np.diag([-1.0, 1.0, -1.0]))
    assert np.allclose(p.centre, [0.2, 0.3, 0.0])


def test_type2_force_cop_and_free_moment():
    p = ForcePlatform(CORNERS, plate_type=2)
    # platform axes: 800 N pressing down the platform z, applied 0.05 m along platform x and 0.02 m along y
    fz, x, y = 800.0, 0.05, 0.02
    ch = np.array([[10.0, -20.0, fz, y * fz * 1000, -x * fz * 1000, 3000.0 + (x * -20.0 - y * 10.0) * 1000]])
    force, cop, free = p.compute(ch)
    assert np.allclose(force, [[-10.0, -20.0, -800.0]], atol=1e-4)
    assert np.allclose(cop, [[0.2 - x, 0.3 + y, 0.0]], atol=1e-6)
    assert np.allclose(free, [[0.0, 0.0, -3.0]], atol=1e-4)


def test_type4_uses_the_matrix_by_row_and_the_baseline():
    cal = np.diag([500.0, 500.0, 1000.0, 600000.0, 300000.0, 300000.0])
    cal[3, 0] = 1000.0                                # volts on the Mx channel leak into Fx: +1 N per volt after scaling
    p = ForcePlatform(CORNERS, plate_type=4, cal_matrix=cal)
    v = np.zeros((50, 6)); v[:, 2] = 0.1; v[:, 3] = 0.01
    v[40:, 2] = 0.9
    base = p.baseline(v, 0, 9)
    w = p.local(v, base)
    assert np.allclose(w[:40], 0.0, atol=1e-5)
    assert np.allclose(w[45], [0.0, 0.0, 800.0, 0.0, 0.0, 0.0], atol=1e-3)
    w0 = p.local(v)
    assert np.allclose(w0[0, 0], 0.01 * 1000.0 * 0.001, atol=1e-6) and np.allclose(w0[0, 3], 0.01 * 600.0, atol=1e-5)


def test_unloaded_samples():
    p = ForcePlatform([[0, 0, 0], [400, 0, 0], [400, 600, 0], [0, 600, 0]], plate_type=2)   # normal pointing up
    ch = np.array([[0.0, 0.0, 5.0, 0, 0, 0], [0.0, 0.0, 500.0, 0, 0, 0]])
    force, cop, free = p.compute(ch, min_force=20.0)
    assert np.all(force[0] == 0) and np.isnan(cop[0]).all() and force[1, 2] == 500.0


def test_type4_calibration_values_go_through_their_decimal_form():
    stored = np.float32(-3635.2998)                      # one step away from the float nearest -3635.3
    assert stored != np.float32(-3635.3)
    cal = np.eye(6) * 500.0
    cal[3, 0] = stored
    plate = ForcePlatform([[1, 1, 0], [-1, 1, 0], [-1, -1, 0], [1, -1, 0]], plate_type=4, cal_matrix=cal)
    assert plate.cal_matrix[3, 0] == np.float32(-3635.3)
