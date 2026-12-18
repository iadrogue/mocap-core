"""Force platforms: analog channels -> ground reaction force, centre of pressure, free moment (lab frame).

Platform axes from the four corners (C3D order 1..4):
    x = unit(c4 - c3),  z = unit(x cross (c2 - c3)),  y = z cross x,  centre = mean of the corners.

Type 4 (six channels in volts and a 6 x 6 calibration matrix stored by row):
    v      = channels - baseline            baseline = mean of the channels over the zero range
    v[3:6] scaled by 0.001                  the matrix gives moments in N mm
    (Fx, Fy, Fz, Mx, My, Mz) = v . C        i.e. the transposed matrix applied to the channel vector
Type 2 (six channels already in N and N mm): the channels are used as they are.

    force (lab)   = R F
    COP (lab)     = centre + R (-My / Fz, Mx / Fz, 0)        (plus the ORIGIN offset along the axes)
    free moment   = (Mz - (x Fy - y Fx)) along the platform normal

The single-precision steps (baseline sum, subtraction, the six-term sum) follow the storage precision of
the signals; see docs/METHODS.md and docs/VALIDATION.md for what has been checked.
"""
from __future__ import annotations

import numpy as np

F32 = np.float32


def _unit32(v):
    return (v / np.sqrt((v * v).sum(dtype=F32))).astype(F32)


class ForcePlatform:
    def __init__(self, corners_mm, origin_mm=(0.0, 0.0, 0.0), plate_type=2, cal_matrix=None):
        c = (np.asarray(corners_mm, F32) * F32(0.001)).astype(F32)            # metres, single precision
        x = _unit32(c[3] - c[2])
        z = _unit32(np.cross(x, _unit32(c[1] - c[2])).astype(F32))
        self.R = np.column_stack([x, np.cross(z, x).astype(F32), z]).astype(float)
        self.corners = c.astype(float)
        centre = c[0]
        for i in (1, 2, 3):
            centre = (centre + c[i]).astype(F32)
        self.centre = (centre / F32(4)).astype(F32).astype(float)
        # Height of the platform surface: along the normal the centre is taken from the corners converted in
        # double precision. Found on level platforms (docs/VALIDATION.md); not checked on tilted ones.
        n = self.R[:, 2]
        centre_d = np.asarray(corners_mm, F32).astype(float).mean(axis=0) / 1000.0
        self.centre = self.centre + n * float((centre_d - self.centre) @ n)
        self.origin = np.asarray(origin_mm, float) / 1000.0
        self.type = int(plate_type)
        # The calibration values are taken through their 6-significant-digit decimal form ("%g") and back to
        # single precision: some stored values lie one step away from the nearest float to that decimal, and
        # the reference uses the decimal (docs/VALIDATION.md, force platforms).
        self.cal_matrix = None if cal_matrix is None else np.array(
            [[float("%g" % float(np.float32(v))) for v in row] for row in np.asarray(cal_matrix, float)], F32)

    # ------------------------------------------------------------------
    def baseline(self, channels, first, last):
        """Mean of the six channels over samples first..last (0-based, inclusive), summed in single precision."""
        x = np.asarray(channels, F32)[first:last + 1]
        s = np.zeros(x.shape[1], F32)
        for row in x:
            s = (s + row).astype(F32)
        return (s / F32(len(x))).astype(F32)

    def local(self, channels, baseline=None):
        """(samples, 6) Fx Fy Fz (N), Mx My Mz (N m) in platform axes."""
        ch = np.asarray(channels, F32)
        if self.type == 4:
            if self.cal_matrix is None:
                raise ValueError("a type-4 platform needs its calibration matrix")
            v = ch if baseline is None else (ch - np.asarray(baseline, F32)).astype(F32)
            m = self.cal_matrix.copy()
            m[3:] = (m[3:] * F32(0.001)).astype(F32)
            out = np.zeros((len(v), 6), F32)
            for j in range(6):
                out = (out + (v[:, j:j + 1] * m[j]).astype(F32)).astype(F32)
            return out.astype(float)
        if self.type == 2:
            out = ch.copy() if baseline is None else (ch - np.asarray(baseline, F32)).astype(F32)
            out[:, 3:] = (out[:, 3:] * F32(0.001)).astype(F32)
            return out.astype(float)
        raise NotImplementedError(f"force platform type {self.type}")

    def compute(self, channels, baseline=None, min_force=None):
        """Force, centre of pressure and free moment in the lab frame, each (samples, 3), single-precision values.

        min_force: if given, samples whose force along the platform normal is not at least this many
        newtons are treated as unloaded: force and free moment 0, centre of pressure NaN."""
        w = self.local(channels, baseline)
        f, m = w[:, :3], w[:, 3:]
        oz = self.origin[2]
        with np.errstate(all="ignore"):
            cx = (oz * f[:, 0] - m[:, 1]) / f[:, 2] + self.origin[0]
            cy = (oz * f[:, 1] + m[:, 0]) / f[:, 2] + self.origin[1]
        tz = m[:, 2] - ((cx - self.origin[0]) * f[:, 1] - (cy - self.origin[1]) * f[:, 0])
        force = f @ self.R.T
        cop = self.centre + np.column_stack([cx, cy, np.zeros(len(w))]) @ self.R.T
        free = np.outer(tz, self.R[:, 2])
        if min_force is not None:
            off = ~(force[:, 2] >= min_force)             # reaction along the lab vertical, signed
            force[off] = 0.0
            free[off] = 0.0
            cop[off] = np.nan
        f32 = lambda a: np.asarray(a, F32).astype(float)
        return f32(force), f32(cop), f32(free)


def force_platforms(recording):
    """[(ForcePlatform, channel indices)] for every platform of a Recording."""
    out = []
    for p in recording.force_platform_parameters():
        out.append((ForcePlatform(p["corners"], p["origin"], p["type"], p["cal_matrix"]), p["channels"][:6]))
    return out
