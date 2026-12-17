# Validation

## What is compared

Reference: the public walking dataset described in [validation/README.md](../validation/README.md)
(CC0). For every trial it holds the raw C3D recording and a file of values its authors exported from
their processing software, stored in single precision: markers as recorded and filtered, analog channels
as recorded and filtered, force, centre of pressure and free moment per platform, and segment and joint
results that are outside the present scope.

`validation/validate_walking.py` reads each raw recording, processes it with this library using the
settings the authors document, and compares every value with the exported one. Two values count as
identical when they are equal as single-precision numbers, or both missing.

## Result

Eight trials: participant 1 trials 1, 2, 20; participants 3, 5, 7, 9, 10 one trial each (10, 17, 25,
33, 5). 35 markers at 120 Hz and two type-4 force platforms at 1200 Hz, 60 s per trial.

| Signal | Values | Identical | Share | Largest difference |
|---|---:|---:|---:|---:|
| Markers as recorded (m) | 5,918,400 | 5,918,400 | 100 % | 0 |
| Markers, low-pass 6 Hz (m) | 5,875,200 | 5,875,200 | 100 % | 0 |
| Analog as recorded (V) | 6,912,000 | 6,912,000 | 100 % | 0 |
| Analog, low-pass 25 Hz (V) | 6,912,000 | 6,912,000 | 100 % | 0 |
| Ground reaction force (N) | 3,456,000 | 3,446,932 | 99.74 % | 1.2e-4 |
| Centre of pressure (m) | 3,456,000 | 3,440,575 | 99.55 % | see below |
| Free moment (N m) | 3,456,000 | 3,425,617 | 99.12 % | see below |
| Centre of pressure, load above 50 N | 2,110,533 | 2,106,963 | 99.83 % | 1.2e-7 |
| Free moment, load above 50 N | 2,110,533 | 2,086,750 | 98.87 % | 1.2e-5 |

Two filtered marker signals are absent from the exports and were not compared.

## Reading the force-platform rows

* The force differs from the reference in 0.26 % of the values, always by one single-precision step.
  The cause is not identified; candidates are the order of the six-term sum and the last digit of the
  baseline.
* The centre of pressure is a moment divided by the vertical force. On an instrumented treadmill each
  platform is unloaded for part of every stride, and around those instants the force passes through
  zero: one step in the force then moves the quotient by an arbitrary amount (differences of metres
  occur at loads of a fraction of a newton). The rows "load above 50 N" show the agreement where the
  quantity is meaningful.
* The free moment inherits both effects.

## Settings that are not in the files

* **Zero range.** The recordings' own `FORCE_PLATFORM:ZERO` parameter says frames 1-10. The authors chose
  a different range per platform and trial; it is stored in each export (`ForcePlatformZeros`, two
  marker frames per platform) and the validation uses it. The baseline is the mean of the filtered
  channels over all analog samples of that range.
* **Unloaded threshold.** The export script the authors published with their example code sets the
  force-platform threshold to -5 (N). The data agree: a sample is unloaded exactly when the vertical
  force is below -5 N (largest unloaded value -5.02 N, smallest loaded value -4.99 N, eight trials).
  `--min-force -5` reproduces it.

## Not validated

* Type-2 platforms (synthetic tests only), tilted platforms, a non-zero `ORIGIN` parameter.
* Reconstruction residual and camera mask of marker samples: the dataset's recordings are stored in
  integer format, for which they are not decoded here.
* Signals with gaps in filtered form beyond what the eight trials contain.
* The other 322 trials of the dataset. The script runs on as many as are unpacked.
