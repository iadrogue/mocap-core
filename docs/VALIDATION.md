# Validation

## What is compared

Reference: the public walking dataset described in [validation/README.md](../validation/README.md)
(CC0). For every trial it holds the raw C3D recording and a file of values its authors exported from
their processing software, stored in single precision: markers as recorded and filtered, analog channels
as recorded and filtered, force, centre of pressure and free moment per platform, and segment and joint
results.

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

## Segment model

`validation/validate_walking_model.py` calibrates a seven-segment model (pelvis, thighs, shanks, feet)
on each participant's standing recording, as described in the dataset's model files:

| Segment | Defined by | Tracked by |
|---|---|---|
| Pelvis | both ASIS, sacrum | the same three markers |
| Thigh | hip joint centre, greater trochanter (lateral); knee epicondyles | trochanter, epicondyles, three thigh markers |
| Shank | knee epicondyles; malleoli | epicondyles, malleoli, three shank markers |
| Foot | malleoli; fifth metatarsal (lateral) with a radius of 0.048 m | fifth metatarsal, heel, malleoli |

The hip joint centre offsets are read from each participant's model file. Eight trials, participants 2,
3, 5, 7, 9, 10 (participant 1 has an empty model file in the archive). Absolute differences from the
exported values:

| Quantity | Values | Median | 95 % | Largest |
|---|---:|---:|---:|---:|
| Pelvis ends (m) | 332,538 | 6e-8 | 3e-7 | 5e-7 |
| Hip joint centres (m) | 332,538 | 5e-8 | 2e-7 | 3e-7 |
| Shank ends (m) | 665,076 | 2e-7 | 9e-7 | 1.2e-6 |
| Foot ends (m) | 665,076 | 3e-7 | 1.2e-6 | 2.6e-6 |
| Thigh ends (m) | 665,076 | 4e-5 | 4.7e-4 | 6.6e-4 |
| Tracking residuals, all segments (m) | 387,961 | 3e-7 | 1.4e-6 | 3.7e-6 |
| Ankle angles (deg) | 332,538 | 0.0004 | 0.0009 | 0.0016 |
| Hip angles (deg) | 332,538 | 0.004 | 0.09 | 0.16 |
| Knee angles (deg) | 332,538 | 0.005 | 0.09 | 0.54 |

Positions are compared in metres at single precision, whose resolution near 1 m is 1.2e-7 m: pelvis,
hip centres, shank and foot agree at that level. They are not identical value for value, because the
rigid-body fit here is the textbook closed form in double precision.

The stored hip offsets agree with the published regression (`davis_hip_centre`) to the six decimals they
are stored with, once the leg length is known. The leg length itself is not in the files; the check
derives it from the lateral offset and tests the other two.

### Thigh

The thigh is the one segment not reproduced to rounding. Its proximal end has a joint centre and a single
lateral marker, a combination for which the reference rule could not be identified. Two forms were
compared on four legs: entering the epicondyle pair in the template as measured gives thigh ends within
0.3 to 2 mm of the reference; entering its axial offsets with the opposite sign gives 0.02 to 0.7 mm. The
library uses the second form because it is closer, not because it is understood. The difference grows
with the distance of the trochanter marker from the plane of the other three points. Hip and knee angles
inherit it (up to 0.16 and 0.54 degrees).

### Conventions of this dataset

* Hip and knee angles are plain Cardan x-y-z angles; ankle angles are relative to the standing pose.
* For the left side the dataset reports abduction-adduction and axial rotation negated.
* The tracking residual is the mean marker distance, not the root mean square.

## Not validated

* Type-2 platforms (synthetic tests only), tilted platforms, a non-zero `ORIGIN` parameter.
* Reconstruction residual and camera mask of marker samples: the dataset's recordings are stored in
  integer format, for which they are not decoded here.
* Segment centres of mass, velocities, joint moments and powers (exported in the dataset, not computed here yet).
* Signals with gaps in filtered form beyond what the eight trials contain.
* The other 322 trials of the dataset. The script runs on as many as are unpacked.
