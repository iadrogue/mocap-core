import numpy as np
from mocapcore import lowpass, butterworth_coefficients


def test_coefficients_have_unit_gain_at_dc():
    b0, b1, b2, a1, a2 = butterworth_coefficients(6.0, 120.0)
    assert abs((b0 + b1 + b2) / (1 - a1 - a2) - 1) < 1e-12


def test_constant_and_line_pass_unchanged():
    t = np.arange(600, dtype=float)
    assert np.allclose(lowpass(np.full(600, 1.25), 6.0, 120.0), 1.25)
    line = 0.5 + 0.001 * t
    assert np.abs(lowpass(line, 6.0, 120.0) - line).max() < 1e-5


def test_half_power_at_the_cutoff():
    fs, fc = 1000.0, 10.0
    t = np.arange(20000) / fs
    def gain(f):
        y = lowpass(np.sin(2 * np.pi * f * t), fc, fs, n_reflected=200)
        return np.abs(y[5000:15000]).max()
    assert abs(gain(fc) - 2 ** -0.5) < 2e-3          # -3 dB after both passes
    assert gain(1.0) > 0.999 and gain(100.0) < 1e-3


def test_gaps_split_the_signal():
    x = np.sin(np.arange(400) / 20.0)
    x[150:160] = np.nan
    y = lowpass(x, 6.0, 120.0)
    assert np.isnan(y[150:160]).all() and np.isfinite(y[:150]).all() and np.isfinite(y[160:]).all()
    assert np.array_equal(y[:150], lowpass(x[:150], 6.0, 120.0))


def test_output_is_single_precision_and_columns_are_independent():
    rng = np.random.default_rng(0)
    x = rng.normal(size=(300, 3))
    y = lowpass(x, 6.0, 120.0)
    assert np.array_equal(y, y.astype(np.float32).astype(float))
    assert np.array_equal(y[:, 1], lowpass(x[:, 1], 6.0, 120.0))
