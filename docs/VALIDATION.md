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

Eleven trials from eight participants: participant 1 trials 1, 2, 20; participant 2 trials 1, 12;
participant 3 trials 1, 10; participants 5, 7, 9, 10 one trial each (17, 25, 33, 5). 35 markers at
120 Hz and two type-4 force platforms at 1200 Hz, 60 s per trial (participant 3 trial 1: 42 s).

| Signal | Values | Identical | Share | Largest difference |
|---|---:|---:|---:|---:|
| Markers as recorded (m) | 7,957,815 | 7,957,815 | 100 % | 0 |
| Marker residual and camera mask | 5,305,210 | 5,305,210 | 100 % | 0 |
| Markers, low-pass 6 Hz (m) | 7,914,615 | 7,914,615 | 100 % | 0 |
| Analog as recorded (V) | 9,242,760 | 9,242,760 | 100 % | 0 |
| Analog, low-pass 25 Hz (V) | 9,242,760 | 9,242,760 | 100 % | 0 |
| Ground reaction force (N) | 4,621,380 | 4,593,349 | 99.39 % | 1.2e-4 |
| Centre of pressure (m) | 4,621,380 | 4,602,973 | 99.60 % | see below |
| Free moment (N m) | 4,621,380 | 4,573,782 | 98.97 % | see below |
| Centre of pressure, load above 50 N | 2,816,805 | 2,812,648 | 99.85 % | 1.2e-7 |
| Free moment, load above 50 N | 2,816,805 | 2,777,861 | 98.62 % | 1.2e-5 |

Two filtered marker signals are absent from the exports and were not compared. The recordings store
markers as integers with DEC-format floating-point parameters; the residual and camera mask are the
low and high byte of each sample's fourth word, the residual in units of the point scale (mm here).

## Reading the force-platform rows

* The force differs from the reference in 0.61 % of the values, always by one single-precision step.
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
  force is below -5 N (largest unloaded value -5.02 N, smallest loaded value -4.99 N, first eight trials).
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

The thigh is the one segment not reproduced to rounding: its proximal end has a joint centre and a single
lateral marker, a combination whose reference rule could not be identified. What is established, on ten
legs:

* its length is the distance from the hip joint centre to the knee midpoint, and its radii (from the
  inertial properties) are the hip-centre-to-trochanter distance and half the knee width;
* its frame is a least-squares fit of a flat template: in the exported frame the four defining points lie
  alternately above and below the frontal plane by the same amount, the signature of such a fit;
* the exact template keeps the trochanter at its true distance from the hip centre and the knee pair
  symmetric about the axis, but the trochanter's axial position and the pair's tilt differ from their
  values measured along the hip-knee axis by up to 1.8 mm; no single axis direction, iteration, virtual
  medial point or least-squares plane reproduces them.

The library enters the knee pair with its axial offsets reversed, which is closest (thigh ends 0.02 to
0.7 mm from the reference; the unreversed form gives 0.3 to 2 mm). Everything computed in thigh axes
inherits the difference: hip and knee angles up to 0.5 degrees, knee joint force up to 0.08 N/kg, knee and
hip moments up to 0.005 and 0.014 N m/kg.

## Inverse dynamics

Same eight trials. The model's masses, centres of mass and inertias follow section 7 of METHODS.md, with
the body mass from each participant's model file. For this table, which platform loads which foot is read
from the export (`--export-assignment`), so that only the mechanics are compared; the forces themselves
are this library's. With this library's own assignment (section 10 of METHODS.md, next section) the
medians and 95th percentiles are unchanged to two digits, and the largest differences become those of
the few contacts assigned differently. Absolute differences:

| Quantity | Values | Median | 95 % | Largest |
|---|---:|---:|---:|---:|
| Centre of mass, pelvis / shank / foot (m) | 831,345 | 2e-7 | 1e-6 | 3e-6 |
| Centre of mass acceleration, pelvis / shank / foot (m/s2) | 830,985 | 2e-4 | 1.4e-3 | 8e-3 |
| Angular velocity, pelvis / shank / foot (rad/s) | 831,105 | 6e-7 | 4e-6 | 9e-4 |
| Rotational energy, shank / foot (J) | 221,628 | 1e-7 | 2e-6 | 1e-5 |
| Ankle: force at the foot (N) | 332,346 | 1.4e-4 | 1.5e-3 | 9e-3 |
| Ankle moment (N m/kg) | 332,346 | 8e-7 | 1.3e-5 | 1.2e-4 |
| Ankle power (W/kg) | 332,346 | 4e-7 | 1.2e-5 | 4e-4 |
| Knee: force at the shank (N) | 332,346 | 8e-4 | 5e-3 | 0.025 |
| Knee moment (N m/kg) | 332,346 | 1.4e-5 | 3.6e-4 | 5e-3 |
| Hip moment (N m/kg) | 332,346 | 9e-5 | 1.7e-3 | 0.014 |
| Velocity of centre of mass and segment ends, pelvis / shank / foot (m/s) | 2,326,758 | 7e-7 | 5e-6 | 4e-5 |
| Ankle / knee joint angular velocity (deg/s) | 664,884 | 2e-4 | 2e-3 | 0.04 |
| Shank centre of mass from the ankle, shank axes (m) | 332,538 | 3e-7 | 1.3e-6 | 4e-6 |
| Whole-body centre of mass (m) | 166,269 | 1.2e-5 | 1.2e-4 | 1.8e-4 |

The pelvis's proximal force and moment, with the pelvis as a cylinder of radius and length h (section 7
of METHODS.md): fed the exported thigh loads and pelvis kinematics, they agree on all eight trials to
2e-4 N and 3e-5 N m; with this library's own chain they inherit the thigh difference (0.3 N, 0.12 N m).

Rows that involve the thigh (whole-body centre of mass, knee angular velocity through the thigh's
angular velocity; also thigh and hip rows not listed: hip angular velocity up to 0.7 deg/s, thigh and
pelvis centre of mass from the joint below up to 0.6 mm) carry the thigh difference. Fed the exported
segment centres of mass, the whole-body centre of mass agrees to 5e-8 m.

Accelerations are second differences of positions: a difference of 1e-7 m in position becomes up to
1.4e-3 m/s2 at 120 Hz, which is the size seen here; forces and moments follow from them. Knee and hip
values carry the thigh difference described above.

Checked separately with the exported kinematics as input, each equation of section 9 of METHODS.md
reproduces the exported forces and moments to about 1e-6 N and N m; the segment masses are exactly the
Dempster fractions (to 1e-6), and the inertias recovered from the exported rotational energy agree with
the frustum formulas to the same precision.

### Force platform assignment

The dataset's workspaces store no assignment commands, only the model's `Segment_to_COFP_Distance` of
0.5 m: the assignment is automatic. What the export shows:

* The assigned frames are always whole force structures (runs of frames with positive vertical force):
  no structure is partly assigned. At analog rate, a structure assigned from frame a to frame b-1 covers
  samples 10a+1 to 10b-1, so only frame-level decisions are visible.
* Per frame, neither the distance from the centre of pressure to a foot nor the force level separates
  assigned from unassigned frames; some loaded contacts (600 N, 140 frames) are not assigned at all.
* Per structure, the mean 3-D distance from the centre of pressure to the nearest foot's centre of mass
  separates them: assigned contacts above 20 N lie at 0.26 to 0.62 m, unassigned ones at 0.66 m or more,
  driven by touch-down and toe-off frames where the centre of pressure is far off. Using only the
  first frame, the peak, the median, the horizontal distance, an analog-rate mean, frames on the plate,
  or the window shifted by one frame at either end all agree less well.

Agreement of the rule with the export, all eight trials:

| | Agree | Of |
|---|---:|---:|
| Force structures | 8,232 (98.95 %) | 8,319 |
| Contacts above 20 N | 812 (97.9 %) | 829 |
| Platform frames | 109,353 (98.65 %) | 110,846 |

The 17 contacts that differ are assigned in the export but have a mean distance of 0.50 to 0.62 m here;
no unassigned contact is below 0.66 m. The best single limit on these data would be about 0.51 m rather than
0.5 m, so some detail is still missing (for instance in how the reference averages). It is left at the
documented 0.5 m.

### Conventions of this dataset

* Hip and knee angles are plain Cardan x-y-z angles; ankle angles are relative to the standing pose.
* For the left side the dataset reports abduction-adduction and axial rotation negated.
* The tracking residual is the mean marker distance, not the root mean square.

## Not validated

* Type-2 platforms (synthetic tests only), tilted platforms, a non-zero `ORIGIN` parameter.
* Reconstruction residual and camera mask of floating-point recordings written with DEC floats (not
  decoded; Intel floating-point and integer recordings are).
* The exact form of the force platform assignment (agreement 98.95 % of force structures, see above).
* Signals with gaps in filtered form beyond what the eight trials contain.
* The other 322 trials of the dataset. The script runs on as many as are unpacked.
