"""Zero-lag Butterworth low-pass filter for motion-capture signals.

Second-order recursive low-pass run forward and then backward, which gives a fourth-order filter with no
phase shift. The cut-off is corrected for the two passes and pre-warped for the bilinear transform:

    wc = tan(pi * (fc / C) / fs),   C = (2**(1/passes) - 1)**0.25       (C = 0.802 for one double pass)

(D. A. Winter, Biomechanics and Motor Control of Human Movement, digital filtering chapter.)

Details that matter for agreeing with other software to the last stored digit:

* the signal is stored in single precision and so is every output of the recursion; the arithmetic of
  one step is double precision;
* the straight line through the first and last sample is removed before filtering and added back after;
* ``n_reflected`` samples are mirrored about each end point (odd reflection, computed in single
  precision) to settle the recursion;
* forward pass: the second output is the 1-2-1 average of the first three inputs; backward pass: the
  second output equals the second input;
* missing samples (NaN) split the signal, and every gap-free run is filtered on its own.
"""
from __future__ import annotations

import numpy as np

F32 = np.float32


def butterworth_coefficients(fc, fs, passes=1):
    """(b0, b1, b2, a1, a2) of the second-order section: y[n] = b0 x[n] + b1 x[n-1] + b2 x[n-2] + a1 y[n-1] + a2 y[n-2].

    fc: cut-off of the complete forward-backward filter (Hz); fs: sampling rate (Hz);
    passes: number of forward-backward passes the cut-off is corrected for (0: no correction)."""
    correction = (np.sqrt(2) ** (1 / passes) - 1) ** 0.25 if passes else 1.0
    wc = np.tan(np.pi * (fc / correction) / fs)
    k1, k2 = np.sqrt(2) * wc, wc * wc
    b0 = k2 / (1 + k1 + k2)
    k3 = 2 * b0 / k2
    return np.array([b0, 2 * b0, b0, -2 * b0 + k3, 1 - 2 * b0 - k3])


def _recursion(x, c, average_start):
    y = np.empty(x.shape[0], np.float64)
    y[0] = x[0]
    # 1-2-1 average accumulated in single precision: ((x0 + 2 x1) + x2) / 4
    y[1] = F32(F32(F32(x[0] + 2 * x[1]) + x[2]) / 4) if average_start else x[1]
    for n in range(2, x.shape[0]):
        y[n] = F32(c[0] * x[n] + c[1] * x[n - 1] + c[2] * x[n - 2] + c[3] * y[n - 1] + c[4] * y[n - 2])
    return y


try:                                        # optional: much faster
    from numba import njit
    _recursion = njit(cache=True)(_recursion)
except ImportError:                         # pragma: no cover
    pass


def _filter_run(x, c, n_reflected):
    """Filter one gap-free run."""
    x = np.asarray(x, F32)
    n_samples = len(x)
    if n_samples < 3:
        return x.astype(float)
    n = min(n_reflected, n_samples - 1)
    slope = F32((x[-1] - x[0]) / F32(n_samples - 1))
    line = (slope * np.arange(n_samples, dtype=F32)).astype(F32)
    d = ((x - line).astype(F32) - x[0]).astype(F32).astype(float)
    # odd reflection in single precision, F32(2 * end - sample): at the start the end value is exactly 0, at
    # the end it is the small residue of the detrending, and rounding there decides the last digit
    if n > 0:
        d32 = d.astype(F32)
        head = (F32(2) * d32[0] - d32[n:0:-1]).astype(F32).astype(float)
        tail = (F32(2) * d32[-1] - d32[-2:-n - 2:-1]).astype(F32).astype(float)
        ext = np.concatenate([head, d, tail])
    else:
        ext = d
    y = _recursion(np.ascontiguousarray(ext), c, True)
    y = _recursion(np.ascontiguousarray(y[::-1]), c, False)[::-1]
    y = y[n:n + n_samples]
    return (y + (x[0] + line).astype(F32).astype(float)).astype(F32).astype(float)


def lowpass(x, fc, fs, n_reflected=6, passes=1):
    """Low-pass filter ``x`` ((samples,) or (samples, k)) at ``fc`` Hz; sampling rate ``fs`` Hz.

    Returns an array of the same shape holding single-precision values. NaN samples stay NaN."""
    x = np.asarray(x, float)
    if x.ndim == 1:
        return lowpass(x[:, None], fc, fs, n_reflected, passes)[:, 0]
    c = butterworth_coefficients(fc, fs, passes)
    out = np.full_like(x, np.nan)
    for j in range(x.shape[1]):
        col = x[:, j]
        ok = np.isfinite(col)
        if not ok.any():
            continue
        edges = np.flatnonzero(np.diff(np.concatenate([[0], ok.astype(int), [0]])))
        for s, e in zip(edges[::2], edges[1::2]):
            out[s:e, j] = _filter_run(col[s:e], c, n_reflected)
    return out
