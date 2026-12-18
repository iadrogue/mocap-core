"""Reading a C3D recording: marker trajectories, analog channels, force-platform parameters.

Values are kept the way acquisition and analysis software stores them, in single precision, and handed
out as float64 arrays holding those single-precision values. That makes results comparable value by
value with other software working on the same file.
"""
from __future__ import annotations

import struct

import ezc3d
import numpy as np

F32 = np.float32
_TO_METRES = {"mm": 1e-3, "cm": 1e-2, "m": 1.0}


class Recording:
    """One C3D file.

    Attributes
    ----------
    labels : list of str            marker names
    points : (frames, markers, 3)   positions in metres; samples the file marks invalid are NaN
    rate : float                    marker frame rate (Hz)
    analog_labels : list of str
    analog : (samples, channels)    analog channels in the file's units, at ``analog_rate``
    analog_rate : float
    """

    def __init__(self, path):
        self.path = str(path)
        c = ezc3d.c3d(self.path)
        self._c = c
        point = c["parameters"]["POINT"]
        self.labels = [s.strip() for s in point["LABELS"]["value"]]
        units = point["UNITS"]["value"][0].strip().lower() if point["UNITS"]["value"] else "mm"
        scale = _TO_METRES.get(units, 1e-3)
        # unit conversion in single precision: float32(value) * float32(scale). Doing it in double
        # precision changes about half of the samples by one single-precision step.
        raw = c["data"]["points"][:3].transpose(2, 1, 0).astype(F32)          # (frames, markers, 3)
        pts = (raw * F32(scale)).astype(F32).astype(float)
        residual = c["data"]["meta_points"]["residuals"][0].T                # (frames, markers)
        pts[residual < 0] = np.nan
        self.points = pts
        self.rate = float(c["header"]["points"]["frame_rate"])
        self.n_frames = pts.shape[0]

        analog = c["parameters"].get("ANALOG", {})
        self.analog_labels = [s.strip() for s in analog.get("LABELS", {}).get("value", [])]
        self.analog_rate = float(c["header"]["analogs"]["frame_rate"])
        a = c["data"]["analogs"][0].T                                        # (samples, channels)
        self.analog = np.asarray(a, F32).astype(float)
        self.analog_per_frame = int(round(self.analog_rate / self.rate)) if self.rate else 1

    # ------------------------------------------------------------------ markers
    def marker(self, name):
        """(frames, 3) trajectory of one marker."""
        return self.points[:, self.labels.index(name), :]

    def residuals_and_cameras(self):
        """Per sample the reconstruction residual and the camera mask, read from the 4th word of a point
        record: low byte the residual in units of the point scale factor, high byte one bit per camera.
        The residual is returned in the file's length unit (usually mm). Invalid samples (negative 4th
        word) are (-1, 0). Returns (frames, markers, 2), or None where the layout is not handled: big-endian
        files, and floating-point data written with DEC floats."""
        n_points = len(self.labels)
        point = self._c["parameters"]["POINT"]
        scale = float(np.ravel(point["SCALE"]["value"])[0])                  # decoded by ezc3d whatever the format
        start = int(np.ravel(point["DATA_START"]["value"])[0])
        with open(self.path, "rb") as f:
            header = f.read(512)
            words = struct.unpack("<256H", header)
            f.seek((header[0] - 1) * 512)
            processor = f.read(4)[3] - 83                                    # 1 Intel, 2 DEC, 3 MIPS (big endian)
            if processor == 3 or words[1] != n_points:
                return None
            record = words[1] * 4 + words[2]                                 # words per frame: points, then analog
            f.seek((start - 1) * 512)
            if scale < 0:                                                    # floating point: 4-byte words
                if processor != 1:
                    return None                                              # DEC floats: not decoded here
                raw = np.fromfile(f, "<f4", self.n_frames * record)
                if raw.size != self.n_frames * record:
                    return None
                w4 = raw.reshape(self.n_frames, record)[:, 3:4 * n_points:4]
                bad = w4 < 0
                v = np.where(bad, 0, w4).astype(np.int64)
            else:                                                            # integer: 2-byte words, the 4th signed
                raw = np.fromfile(f, "<i2", self.n_frames * record)
                if raw.size != self.n_frames * record:
                    return None
                w4 = raw.reshape(self.n_frames, record)[:, 3:4 * n_points:4].astype(np.int64)
                bad = w4 < 0
                v = np.where(bad, 0, w4)
        res = ((v & 255).astype(F32) * F32(abs(scale))).astype(F32).astype(float)
        cam = (v >> 8).astype(float)
        res[bad] = -1.0
        cam[bad] = 0.0
        return np.stack([res, cam], axis=2)

    # ------------------------------------------------------------------ force platforms
    def force_platform_parameters(self):
        """List of dicts, one per platform: type, corners (4, 3) in mm, origin (3,) in mm, channels
        (0-based indices into ``analog``), cal_matrix (6, 6) or None, zero (first, last frame)."""
        fp = self._c["parameters"].get("FORCE_PLATFORM")
        if not fp:
            return []
        n = int(np.ravel(fp["USED"]["value"])[0])
        if n <= 0:
            return []
        types = np.ravel(fp["TYPE"]["value"]).astype(int)
        corners = np.array(fp["CORNERS"]["value"], float).reshape(3, 4, n)
        origin = np.array(fp["ORIGIN"]["value"], float).reshape(3, n)
        channel = np.array(fp["CHANNEL"]["value"], int).reshape(-1, n)
        cal = np.array(fp["CAL_MATRIX"]["value"], float) if "CAL_MATRIX" in fp else None
        zero = np.ravel(fp["ZERO"]["value"]).astype(int) if "ZERO" in fp else np.array([0, 0])
        out = []
        for p in range(n):
            m = None
            if cal is not None and cal.size:
                m = cal.reshape(cal.shape[0], cal.shape[1], -1)[:, :, p]
            out.append(dict(type=int(types[p]), corners=corners[:, :, p].T.copy(), origin=origin[:, p].copy(),
                            channels=channel[:, p] - 1, cal_matrix=m, zero=(int(zero[0]), int(zero[-1]))))
        return out
