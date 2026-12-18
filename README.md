# mocapcore

Core processing for optical motion-capture recordings, in plain Python:

| Step | What it does | Module |
|---|---|---|
| Read | marker trajectories, analog channels and force-platform parameters from a C3D file | `mocapcore.c3d` |
| Filter | zero-lag Butterworth low-pass with gap handling | `mocapcore.filters` |
| Force platforms | ground reaction force, centre of pressure and free moment in the lab frame | `mocapcore.forceplate` |
| Rigid-body pose | least-squares rotation and translation of a marker set | `mocapcore.rigid` |
| Segments | segment frames from anatomical markers, hip joint centre, tracking | `mocapcore.segments` |
| Joint angles | Cardan angles between segments | `mocapcore.angles` |
| Segment parameters | mass fractions, frustum centre of mass and inertia | `mocapcore.inertia` |
| Derivatives | velocities, accelerations, angular velocity from orientations | `mocapcore.derivatives` |
| Inverse dynamics | Newton-Euler from the ground up; joint moments, forces, powers | `mocapcore.dynamics` |
| Platform assignment | which force platform pushes on which segment | `mocapcore.assignment` |
| Lower-body model | pelvis, thighs, shanks, feet wired together, from calibration to joint loads | `mocapcore.model` |

The aim is not only to be correct to within a tolerance, but to give **the same stored numbers** as
established analysis software does on the same recording. Every step is therefore checked value by value
against a public-domain dataset that contains both the raw recordings and the processed results
(see [Validation](#validation)).

## Install

```
pip install -e .            # numpy and ezc3d
pip install -e .[test]      # plus pytest and scipy for the tests and the validation script
```

`numba` is optional; when it is installed the filter runs much faster. Tested with Python 3.10 to 3.12
(the C3D reader `ezc3d` must have a build for your Python version).

## Use

```python
from mocapcore import Recording, lowpass, force_platforms

rec = Recording("walk.c3d")
heel = rec.marker("RCAL")                               # (frames, 3) in metres, NaN where missing
heel_smooth = lowpass(heel, fc=6.0, fs=rec.rate, n_reflected=120)

for plate, channels in force_platforms(rec):
    volts = lowpass(rec.analog[:, channels], fc=25.0, fs=rec.analog_rate)
    baseline = plate.baseline(volts, first=0, last=199)   # samples with nothing on the platform
    force, cop, free_moment = plate.compute(volts, baseline, min_force=20.0)
```

A segment, calibrated on a standing recording and tracked through a movement:

```python
from mocapcore import End, Segment, segment_frame, standing_positions, cardan_xyz

S = standing_positions(Recording("standing.c3d"))
knee = End(lateral=S["RLEP"], medial=S["RMEP"])
ankle = End(lateral=S["RLML"], medial=S["RMML"])
shank = Segment(segment_frame(knee, ankle), {k: S[k] for k in ("RLEP", "RMEP", "RLML", "RMML", "RSH1")})
R, origin, residual = shank.track({k: lowpass(rec.marker(k), 6.0, rec.rate) for k in shank.names})
```

The whole lower body, from a standing calibration to joint moments (marker names configurable with
`MarkerNames`):

```python
from mocapcore import (LowerBodyModel, davis_hip_centre, assignment_masks, ground_on_feet, at_frames)

model = LowerBodyModel(S, davis_hip_centre(leg_length=0.88, asis_distance=0.24), foot_radius=0.048,
                       body_mass=70.0)
poses = model.track({k: lowpass(rec.marker(k), 6.0, rec.rate) for k in model.marker_names})
angles = model.joint_angles(poses)                       # {"R hip": (frames, 3) degrees, ...}
kin = model.kinematics(poses, rec.rate)

plates = []                                              # per platform, at the marker frames
for plate, channels in force_platforms(rec):
    volts = lowpass(rec.analog[:, channels], fc=25.0, fs=rec.analog_rate)
    out = plate.compute(volts, plate.baseline(volts, first=0, last=199), min_force=20.0)
    plates.append(tuple(at_frames(v, rec.analog_per_frame) for v in out))
segments = assignment_masks([(f[:, 2], cop) for f, cop, _ in plates], {n: kin[n].cg for n in model.segments})
loads = model.inverse_dynamics(poses, kin, ground_on_feet(plates, {s: segments[s + "FT"] for s in "RL"}))
joints = model.joint_loads(poses, kin, loads)            # {"R knee": {"moment": ..., "power": ...}, ...}
```

All results are float64 arrays holding single-precision values, the precision motion-capture data is
stored in.

## Validation

Reference: van der Zee, Mundinger and Kuo, *A biomechanics dataset of healthy human walking at various
speeds, step lengths and step widths*, Scientific Data (2022), released under CC0. It provides the raw
C3D recordings and, for the same trials, the values its authors exported from their processing software.

58 trials from all ten participants (`validation/validate_walking.py`, details in
[docs/VALIDATION.md](docs/VALIDATION.md)); "identical" means equal as single-precision numbers:

| Signal | Values compared | Identical |
|---|---:|---:|
| Markers as recorded | 42,841,815 | 100 % |
| Marker residual and camera mask | 28,561,210 | 100 % |
| Markers, low-pass 6 Hz | 42,582,615 | 100 % |
| Analog channels as recorded | 49,850,760 | 100 % |
| Analog channels, low-pass 25 Hz | 49,850,760 | 100 % |
| Ground reaction force | 24,925,380 | 100 % |
| Centre of pressure | 24,925,380 | 100 % |
| Free moment | 24,925,380 | 100 % |

Segment model and inverse dynamics, 51 trials from nine participants
(`validation/validate_walking_model.py`); absolute difference from the reference:

| Quantity | Median | Largest |
|---|---:|---:|
| Pelvis, shank and foot ends, hip joint centres | 0.00005 to 0.0004 mm | 0.003 mm |
| Thigh ends | 0.04 mm | 0.7 mm |
| Ankle angles | 0.0003 deg | 0.002 deg |
| Hip and knee angles | 0.005 deg | 0.7 deg |
| Ankle moment | 7e-7 N m/kg | 1.3e-4 N m/kg |
| Knee and hip moments | 1e-5 to 1e-4 N m/kg | 0.014 N m/kg |
| Velocities, joint angular velocities, whole-body centre of mass, pelvis loads | see the notes | |

Joint moments here use the export's platform-to-foot assignment. The library's own assignment rule
(nearest segment centre of mass, averaged over each contact) gives the same assignment for 98.8 % of
force structures and 97.7 % of contacts above 20 N.

The thigh is the one segment whose definition is not reproduced exactly; see the validation notes.

Every recorded and computed platform value is identical to the reference, including the centre of
pressure at near-zero loads.

To repeat the check, download the dataset as described in [validation/README.md](validation/README.md) and run

```
python validation/validate_walking.py /path/to/dataset --min-force -5
```

## Scope and limits

* Force platforms of C3D type 2 and type 4. Type 4 is validated on the dataset above; type 2 follows the
  same formulas and is covered by synthetic tests only.
* The reconstruction residual and camera mask of each marker sample are decoded for integer and Intel
  floating-point C3D files (not for DEC floating point).
* The rigid-body fit is the textbook closed form in double precision: agreement with other software is at
  the level of single-precision rounding, not bit for bit.
* Force platform assignment by the nearest-centre-of-mass rule; check it, or set it yourself, for
  contacts that start or end with a noisy centre of pressure.
* Not included: muscle models, upper body.

## Documentation

* [docs/METHODS.md](docs/METHODS.md): the formulas, and the precision details that decide the last digit
* [docs/VALIDATION.md](docs/VALIDATION.md): what was compared, how, and what is still open
* [docs/PROVENANCE.md](docs/PROVENANCE.md): where the methods and the reference data come from
* [docs/IMPROVING.md](docs/IMPROVING.md): open points, and ideas for further work

## Status

Version 0.1. The API may still change before 1.0; see [CHANGELOG.md](CHANGELOG.md).

## Contributing

Issues and pull requests are welcome; see [CONTRIBUTING.md](CONTRIBUTING.md). The open points listed in
[docs/IMPROVING.md](docs/IMPROVING.md) are good places to start.

## Citing

If you use this library in published work, please cite it (see [CITATION.cff](CITATION.cff)) and the
dataset it is validated on: van der Zee, T. J., Mundinger, E. M., & Kuo, A. D. (2022). A biomechanics
dataset of healthy human walking at various speeds, step lengths and step widths. *Scientific Data*.
https://doi.org/10.1038/s41597-022-01817-1

## Licence

MIT, see [LICENSE](LICENSE).
