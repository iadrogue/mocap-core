import numpy as np

from mocapcore import assign_structures, assignment_masks, force_structures


def test_force_structures_are_runs_of_positive_force():
    fz = np.array([0, 3, 5, 0, -1, 2, 0, 0, 1])
    assert force_structures(fz) == [(1, 3), (5, 6), (8, 9)]


def _scene():
    n = 30
    fz = np.zeros(n); fz[5:15] = 600.0; fz[20:25] = 400.0
    cop = np.full((n, 3), np.nan)
    cop[5:15] = [0.1, 0.0, 0.0]
    cop[20:25] = [2.0, 0.0, 0.0]                      # far from everyone
    cg = {"right": np.tile([0.1, 0.0, 0.05], (n, 1)), "left": np.tile([0.1, 0.3, 0.05], (n, 1))}
    return fz, cop, cg


def test_nearest_centre_of_mass_within_the_limit_gets_the_structure():
    fz, cop, cg = _scene()
    assert assign_structures(fz, cop, cg) == [(5, 15, "right"), (20, 25, None)]


def test_the_average_over_the_structure_decides_including_noisy_edges():
    fz, cop, cg = _scene()
    cop[5] = [8.0, 0.0, 0.0]                          # one wild centre of pressure at touch-down
    assert assign_structures(fz, cop, cg)[0][2] is None
    assert assign_structures(fz, cop, cg, max_distance=1.0)[0][2] == "right"


def test_masks_per_segment_and_platform():
    fz, cop, cg = _scene()
    m = assignment_masks([(fz, cop), (np.zeros(30), np.full((30, 3), np.nan))], cg)
    assert m["right"][:, 0].sum() == 10 and not m["right"][:, 1].any() and not m["left"].any()
