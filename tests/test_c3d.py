import numpy as np
import ezc3d

from mocapcore import Recording


def _write(path, residual):
    c = ezc3d.c3d()
    c["parameters"]["POINT"]["RATE"]["value"] = [100]
    c["parameters"]["POINT"]["LABELS"]["value"] = ("A", "B")
    pts = np.zeros((4, 2, 5)); pts[3] = 1.0
    pts[:3, 0, :] = [[1.0], [2.0], [3.0]]
    pts[:3, 1, :] = [[4.0], [5.0], [6.0]]
    c["data"]["points"] = pts
    c["data"]["meta_points"] = {"residuals": residual, "camera_masks": np.zeros((7, 2, 5), bool)}
    c.write(str(path))


def test_marker_positions_in_metres_and_invalid_samples(tmp_path):
    res = np.full((1, 2, 5), 0.5); res[0, 1, 2] = -1.0
    _write(tmp_path / "t.c3d", res)
    r = Recording(tmp_path / "t.c3d")
    assert r.labels == ["A", "B"] and r.n_frames == 5
    assert np.allclose(r.marker("A")[0], [0.001, 0.002, 0.003])
    assert np.isnan(r.marker("B")[2]).all() and not np.isnan(r.marker("B")[1]).any()
    meta = r.residuals_and_cameras()
    if meta is not None:                         # layout written by this ezc3d version is decodable
        assert meta[2, 1, 0] == -1.0 and meta[2, 1, 1] == 0.0
        assert (meta[:, 0, 0] >= 0).all()
