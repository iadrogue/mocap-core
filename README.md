# mocapcore

Core processing for optical motion-capture recordings, in plain Python:

| Step | What it does | Module |
|---|---|---|
| Read | marker trajectories, analog channels and force-platform parameters from a C3D file | `mocapcore.c3d` |
| Filter | zero-lag Butterworth low-pass with gap handling | `mocapcore.filters` |
| Force platforms | ground reaction force, centre of pressure and free moment in the lab frame | `mocapcore.forceplate` |

The aim is not only to be correct to within a tolerance, but to give **the same stored numbers** as
established analysis software does on the same recording. Every step is therefore checked value by value
against a public-domain dataset that contains both the raw recordings and the processed results
(see [Validation](#validation)).

## Install

```
pip install -e .            # numpy and ezc3d
pip install -e .[test]      # plus pytest and scipy for the tests and the validation script
```

`numba` is optional; when it is installed the filter runs much faster.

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

All results are float64 arrays holding single-precision values, the precision motion-capture data is
stored in.

## Validation

Reference: van der Zee, Mundinger and Kuo, *A biomechanics dataset of healthy human walking at various
speeds, step lengths and step widths*, Scientific Data (2022), released under CC0. It provides the raw
C3D recordings and, for the same trials, the values its authors exported from their processing software.

Eight trials from five participants (`validation/validate_walking.py`, details in
[docs/VALIDATION.md](docs/VALIDATION.md)); "identical" means equal as single-precision numbers:

| Signal | Values compared | Identical |
|---|---:|---:|
| Markers as recorded | 5,918,400 | 100 % |
| Markers, low-pass 6 Hz | 5,875,200 | 100 % |
| Analog channels as recorded | 6,912,000 | 100 % |
| Analog channels, low-pass 25 Hz | 6,912,000 | 100 % |
| Ground reaction force | 3,456,000 | 99.74 % |
| Centre of pressure | 3,456,000 | 99.55 % |
| Free moment | 3,456,000 | 99.12 % |

Where force-platform values differ, they differ by one single-precision step (force at most 1.2e-4 N;
centre of pressure at most 1.2e-7 m and free moment at most 1.2e-5 N m while the platform carries more
than 50 N). Near foot contact and toe-off the centre of pressure divides by a force close to zero and
one step in the force becomes large; see the validation notes.

To repeat the check, download the dataset as described in [validation/README.md](validation/README.md) and run

```
python validation/validate_walking.py /path/to/dataset --min-force -5
```

## Scope and limits

* Force platforms of C3D type 2 and type 4. Type 4 is validated on the dataset above; type 2 follows the
  same formulas and is covered by synthetic tests only.
* The reconstruction residual and camera mask of each marker sample are decoded for floating-point C3D
  files only.
* Not included yet: segment models, joint angles and inverse dynamics.

## Documentation

* [docs/METHODS.md](docs/METHODS.md): the formulas, and the precision details that decide the last digit
* [docs/VALIDATION.md](docs/VALIDATION.md): what was compared, how, and what is still open
* [docs/PROVENANCE.md](docs/PROVENANCE.md): where the methods and the reference data come from

## Status

Version 0.1, not released. A licence has not been chosen yet.
