import numpy as np
from mocapcore import (frustum_cg_fraction, frustum_inertia, first_derivative, second_derivative, angular_velocity,
                       angular_acceleration, BodySegment, newton_euler, ground_wrench, at_frames, joint_power)


def _rot(axis, angle):
    axis = np.asarray(axis, float) / np.linalg.norm(axis)
    K = np.array([[0, -axis[2], axis[1]], [axis[2], 0, -axis[0]], [-axis[1], axis[0], 0]])
    return np.eye(3) + np.sin(angle) * K + (1 - np.cos(angle)) * K @ K


def test_frustum_limits():
    m, r, L = 3.0, 0.05, 0.4
    assert np.isclose(frustum_cg_fraction(r, r), 0.5)
    assert np.allclose(frustum_inertia(m, r, r, L), [m * (3 * r * r + L * L) / 12] * 2 + [m * r * r / 2])        # cylinder
    assert np.isclose(frustum_cg_fraction(r, 1e-9), 0.25, atol=1e-6)                                             # cone, base proximal
    Ic = frustum_inertia(m, r, 1e-9, L)
    assert np.isclose(Ic[2], 0.3 * m * r * r, rtol=1e-6)
    assert np.isclose(Ic[0], 3 * m / 80 * (4 * r * r + L * L), rtol=1e-6)                                         # about the CG
    assert np.isclose(frustum_cg_fraction(0.06, 0.04) + frustum_cg_fraction(0.04, 0.06), 1.0)


def test_frustum_against_numerical_integration():
    m, rp, rd, L = 2.0, 0.06, 0.035, 0.38
    z = (np.arange(200000) + 0.5) / 200000 * L                      # distance from the proximal end
    r = rp + (rd - rp) * z / L
    dm = np.pi * r * r; dm *= m / dm.sum()
    zc = (dm * z).sum() / m
    assert np.isclose(zc / L, frustum_cg_fraction(rp, rd), rtol=1e-8)
    Iz = (dm * r * r / 2).sum()
    Ix = (dm * (r * r / 4 + (z - zc) ** 2)).sum()
    assert np.allclose(frustum_inertia(m, rp, rd, L), [Ix, Ix, Iz], rtol=1e-6)


def test_derivatives_of_polynomials():
    fs = 100.0; t = np.arange(50) / fs
    x = np.stack([1 + 2 * t, 3 * t * t, -t], 1)
    assert np.allclose(first_derivative(x, fs)[1:-1], np.stack([2 + 0 * t, 6 * t, -1 + 0 * t], 1)[1:-1])
    assert np.allclose(second_derivative(x, fs)[1:-1], [0, 6, 0])
    assert np.isnan(first_derivative(x, fs)[[0, -1]]).all()


def test_angular_velocity_of_a_steady_rotation():
    fs = 120.0; axis = np.array([1.0, -2.0, 0.5]); axis /= np.linalg.norm(axis); rate = 7.0
    R = np.array([_rot(axis, rate * i / fs) @ _rot([0, 0, 1], 0.3) for i in range(40)])
    w = angular_velocity(R, fs)
    assert np.allclose(w[1:-1], rate * axis, atol=1e-12)
    assert np.allclose(angular_acceleration(w, fs)[2:-2], 0, atol=1e-9)


def test_newton_euler_static_and_split_body():
    n = 3; g = np.array([0, 0, -9.81])
    R = np.repeat(np.eye(3)[None], n, 0); zero = np.zeros((n, 3))
    seg = BodySegment(2.0, np.array([0.02, 0.02, 0.001]), np.array([0, 0, -0.2]))
    cg = np.tile([0.0, 0.0, 1.0], (n, 1)); prox = np.tile([0.1, 0.0, 1.2], (n, 1))
    F, M = newton_euler(seg, R, cg, zero, zero, zero, prox)
    assert np.allclose(F, -2.0 * g) and np.allclose(M, -np.cross(prox - cg, F))     # holds the weight, balances its lever
    # a hanging segment with a weight below it: same result as one body with the weight added
    load = np.tile([0.0, 0.0, -50.0], (n, 1)); at = np.tile([0.0, 0.3, 0.8], (n, 1))
    F2, M2 = newton_euler(seg, R, cg, zero, zero, zero, prox, load, zero, at)
    assert np.allclose(F2, -2.0 * g - load)
    total_moment_about_prox = np.cross(cg - prox, 2.0 * g) + np.cross(at - prox, load) + M2
    assert np.allclose(total_moment_about_prox, 0)


def test_newton_euler_rotating_body():
    # a body spinning steadily about a principal axis needs no moment; about a tilted axis it does (omega x I omega)
    n = 1; I = np.array([0.3, 0.2, 0.1]); seg = BodySegment(1.0, I, np.zeros(3))
    R = np.eye(3)[None]; c = np.zeros((1, 3)); z = np.zeros((1, 3))
    _, M = newton_euler(seg, R, c, np.array([[0, 0, -9.81]]), np.array([[0, 0, 5.0]]), z, c)
    assert np.allclose(M, 0)
    w = np.array([[1.0, 0.0, 2.0]])
    _, M = newton_euler(seg, R, c, np.array([[0, 0, -9.81]]), w, z, c)
    assert np.allclose(M, np.cross(w, I * w))


def test_ground_wrench_and_frames():
    F, P, T = ground_wrench([[0, 0, 500.0], [0, 0, 1.0]], [[0.1, 0.2, 0], [np.nan] * 3], [[0, 0, 2.0], [0, 0, 1.0]])
    assert np.allclose(F[1], 0) and np.allclose(T[1], 0) and np.allclose(P[0], [0.1, 0.2, 0])
    assert np.array_equal(at_frames(np.arange(30), 10), [0, 10, 20])


def test_joint_power_components_sum_to_total():
    R = np.array([_rot([0, 1, 1], 0.4)]); m_loc = np.array([[10.0, -3.0, 1.0]])
    wd, wp = np.array([[1.0, 2.0, 0.5]]), np.array([[0.2, -0.4, 0.1]])
    P = joint_power(m_loc, wd, wp, R)
    assert np.isclose(P.sum(), (R[0] @ m_loc[0]) @ (wd - wp)[0])


def test_joint_angular_velocity_is_relative_and_in_distal_axes():
    from mocapcore import joint_angular_velocity
    Rd = np.array([[[0.0, -1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 1.0]]])      # distal turned 90 deg about z
    w = joint_angular_velocity(np.array([[0.0, 0.0, 1.0]]), np.array([[1.0, 0.0, 1.0]]), Rd)
    assert np.allclose(w, [[0.0, -1.0, 0.0]])


def test_centre_of_mass_is_mass_weighted():
    from mocapcore import centre_of_mass
    c = centre_of_mass([1.0, 3.0], np.array([[[0.0, 0.0, 0.0]], [[4.0, 0.0, 0.0]]]))
    assert np.allclose(c, [[3.0, 0.0, 0.0]])
