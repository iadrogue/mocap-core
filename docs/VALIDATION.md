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

58 trials from all ten participants: five per participant (trials 1, 8, 15, 22, 29), plus participant 1
trials 2 and 20, participant 2 trial 12, participant 3 trial 10, participants 5, 7, 9 trials 17, 25, 33.
35 markers at 120 Hz and two type-4 force platforms at 1200 Hz, 60 s per trial (a few shorter).

| Signal | Values | Identical | Share | Largest difference |
|---|---:|---:|---:|---:|
| Markers as recorded (m) | 42,841,815 | 42,841,815 | 100 % | 0 |
| Marker residual and camera mask | 28,561,210 | 28,561,210 | 100 % | 0 |
| Markers, low-pass 6 Hz (m) | 42,582,615 | 42,582,615 | 100 % | 0 |
| Analog as recorded (V) | 49,850,760 | 49,850,760 | 100 % | 0 |
| Analog, low-pass 25 Hz (V) | 49,850,760 | 49,850,760 | 100 % | 0 |
| Ground reaction force (N) | 24,925,380 | 24,925,380 | 100 % | 0 |
| Centre of pressure (m) | 24,925,380 | 24,925,380 | 100 % | 0 |
| Free moment (N m) | 24,925,380 | 24,925,380 | 100 % | 0 |

Twelve filtered marker signals are absent from the exports and were not compared. The recordings store
markers as integers with DEC-format floating-point parameters; the residual and camera mask are the
low and high byte of each sample's fourth word, the residual in units of the point scale (mm here).

## Reading the force-platform rows

* **Calibration values.** The six-by-six calibration matrix is taken through its 6-significant-digit
  decimal form and back to single precision before use (METHODS.md, section 3). Some values in these
  files lie one step away from the single-precision number nearest their own decimal: -3635.2998 is
  stored where the nearest float to -3635.3 is -3635.3000. With the stored values as they are, 0.4 % of
  the force values differed by one step (only horizontal components; 0.9 % of the free moment), and
  the centre of pressure, a moment divided by a force that passes through zero twice per stride,
  differed by up to kilometres near those instants. Found by solving for the coefficients the
  reference must have used: one step off in 2 to 4 of the 18 force-row coefficients per platform, the
  same in every trial of that platform, each time the float nearest the decimal.
* With that, force, centre of pressure and free moment are identical in every value, including the
  centre of pressure at loads of a fraction of a newton.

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

The hip joint centre offsets are read from each participant's model file. 51 trials: participants 2 to
10, five trials each (1, 8, 15, 22, 29) plus the earlier ones (participant 1 has an empty model file in
the archive). Absolute differences from the exported values:

| Quantity | Values | Median | 95 % | Largest |
|---|---:|---:|---:|---:|
| Pelvis: proximal end (m) | 1,095,069 | 4.7e-8 | 2.7e-7 | 4.2e-7 |
| Pelvis: distal end (m) | 1,095,069 | 7.5e-8 | 3.9e-7 | 5.2e-7 |
| Hip joint centre (m) | 2,190,138 | 4.8e-8 | 2.7e-7 | 4.8e-7 |
| Shank: proximal end (m) | 2,190,138 | 2.4e-7 | 9.1e-7 | 1.3e-6 |
| Shank: distal end (m) | 2,190,138 | 1.6e-7 | 6.5e-7 | 1.5e-6 |
| Foot: proximal end (m) | 2,190,138 | 1.9e-7 | 1.3e-6 | 2e-6 |
| Foot: distal end (m) | 2,190,138 | 4.1e-7 | 1.2e-6 | 2.6e-6 |
| Thigh: proximal end (m) | 2,190,138 | 4.4e-5 | 4.6e-4 | 6e-4 |
| Thigh: distal end (m) | 2,190,138 | 4.4e-5 | 4.3e-4 | 6.6e-4 |
| Pelvis: tracking residual (m) | 365,023 | 1.9e-7 | 5e-7 | 5.9e-7 |
| Thigh: tracking residual (m) | 730,046 | 2.2e-7 | 8.1e-7 | 1.3e-6 |
| Shank: tracking residual (m) | 730,046 | 2.9e-7 | 9.3e-7 | 1.8e-6 |
| Foot: tracking residual (m) | 730,046 | 3e-7 | 1.5e-6 | 3.9e-6 |
| Ankle angle (deg) | 2,190,138 | 3.1e-4 | 9e-4 | 1.7e-3 |
| Hip angle (deg) | 2,190,138 | 3.7e-3 | 0.09 | 0.16 |
| Knee angle (deg) | 2,190,138 | 5.2e-3 | 0.087 | 0.66 |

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

Checked again on 18 legs (participants 2 to 10): giving the points unequal weights in the fit (0.5 to 4
each), projecting the trochanter onto the frontal plane instead of turning it into it, keeping its
distance from the hip centre, or fitting a weighted plane through the centroid, the hip centre or the
knee midpoint are all further from the reference. The offset between the exact template and the
library's grows with the trochanter's distance from the plane of the hip centre and the epicondyles, but
not by a fixed law (the length that would make it a circular arc ranges from 0.8 to 2.4 m). A virtual
proximal pair around the hip centre, like the knee pair (at the trochanter's distance, half or twice
that, along the trochanter direction or across it, with or without the hip centre and trochanter as
extra points), is far further off: about 12 mrad median, against 0.3 mrad for the library's form.

The library enters the knee pair with its axial offsets reversed, which is closest (thigh ends 0.02 to
0.7 mm from the reference; the unreversed form gives 0.3 to 2 mm). Everything computed in thigh axes
inherits the difference: hip and knee angles up to 0.5 degrees, knee joint force up to 0.08 N/kg, knee and
hip moments up to 0.005 and 0.014 N m/kg.

## Inverse dynamics

Same 51 trials. The model's masses, centres of mass and inertias follow section 7 of METHODS.md, with
the body mass from each participant's model file. For this table, which platform loads which foot is read
from the export (`--export-assignment`), so that only the mechanics are compared; the forces themselves
are this library's. With this library's own assignment (section 10 of METHODS.md) the medians and 95th
percentiles are unchanged to two digits, and the largest differences become those of the few contacts
assigned differently. Thigh, hip and pelvis rows carry the thigh difference described above. Absolute
differences:

| Quantity | Values | Median | 95 % | Largest |
|---|---:|---:|---:|---:|
| Pelvis: centre of mass (m) | 1,095,069 | 4.7e-8 | 2.6e-7 | 4.7e-7 |
| Pelvis: centre of mass acceleration (m/s2) | 1,094,610 | 3e-4 | 1.8e-3 | 6.2e-3 |
| Pelvis: angular velocity (rad/s) | 1,094,763 | 1.4e-7 | 8.6e-7 | 6e-6 |
| Pelvis: angular acceleration (rad/s2) | 1,094,457 | 1e-5 | 8.7e-5 | 6e-4 |
| Pelvis: centre of mass velocity (m/s) | 1,094,610 | 7.1e-7 | 4.4e-6 | 1.4e-5 |
| Pelvis: end velocity (m/s) | 1,094,610 | 5e-7 | 3.1e-6 | 7.4e-6 |
| Thigh: centre of mass (m) | 2,190,138 | 3e-5 | 3.3e-4 | 5.1e-4 |
| Thigh: centre of mass acceleration (m/s2) | 2,189,220 | 6.7e-4 | 5e-3 | 0.044 |
| Thigh: angular velocity (rad/s) | 2,189,526 | 7e-7 | 6.3e-6 | 2.6e-4 |
| Thigh: angular acceleration (rad/s2) | 2,188,914 | 2.9e-5 | 2e-4 | 0.02 |
| Thigh: centre of mass velocity (m/s) | 2,189,220 | 2.6e-5 | 4.5e-4 | 3.1e-3 |
| Thigh: end velocity (m/s) | 4,378,440 | 3e-5 | 4.7e-4 | 3.9e-3 |
| Thigh: rotational energy (J) | 729,842 | 1.1e-5 | 1.7e-4 | 1.5e-3 |
| Shank: centre of mass (m) | 2,190,138 | 2.2e-7 | 1.2e-6 | 3.4e-6 |
| Shank: centre of mass acceleration (m/s2) | 2,189,220 | 2.3e-4 | 1.3e-3 | 5.4e-3 |
| Shank: angular velocity (rad/s) | 2,189,526 | 5.4e-7 | 3.6e-6 | 1.5e-4 |
| Shank: angular acceleration (rad/s2) | 2,188,914 | 2.7e-5 | 1.6e-4 | 0.018 |
| Shank: centre of mass velocity (m/s) | 2,189,220 | 7.9e-7 | 4.5e-6 | 2.9e-5 |
| Shank: end velocity (m/s) | 4,378,440 | 6.9e-7 | 3.7e-6 | 1.5e-5 |
| Shank: rotational energy (J) | 729,842 | 1.6e-7 | 2.7e-6 | 1.5e-5 |
| Foot: centre of mass (m) | 2,190,138 | 2.5e-7 | 9e-7 | 2.7e-6 |
| Foot: centre of mass acceleration (m/s2) | 2,189,220 | 1.4e-4 | 1.4e-3 | 8.3e-3 |
| Foot: angular velocity (rad/s) | 2,189,526 | 1e-6 | 6.6e-6 | 8.9e-4 |
| Foot: angular acceleration (rad/s2) | 2,188,914 | 5.1e-5 | 2.3e-4 | 0.093 |
| Foot: centre of mass velocity (m/s) | 2,189,220 | 6e-7 | 5.1e-6 | 4e-5 |
| Foot: end velocity (m/s) | 4,378,440 | 7e-7 | 5.8e-6 | 4.9e-5 |
| Foot: rotational energy (J) | 729,842 | 5e-8 | 1e-6 | 4.8e-6 |
| Whole-body centre of mass (m) | 1,095,069 | 1.1e-5 | 1.2e-4 | 1.8e-4 |
| Pelvis: centre of mass from the joint below (m) | 2,190,138 | 4.4e-5 | 4.5e-4 | 6e-4 |
| Thigh: centre of mass from the joint below (m) | 2,190,138 | 4e-5 | 4.4e-4 | 6.4e-4 |
| Shank: centre of mass from the joint below (m) | 2,190,138 | 3.1e-7 | 1.3e-6 | 4.3e-6 |
| Foot: proximal force (N) | 2,188,914 | 1.4e-4 | 1.5e-3 | 8.6e-3 |
| Foot: proximal moment (N m) | 2,188,914 | 3.2e-5 | 5.8e-4 | 3.8e-3 |
| Shank: proximal force (N) | 2,188,914 | 8e-4 | 4.9e-3 | 0.025 |
| Shank: proximal moment (N m) | 2,188,914 | 8.4e-5 | 9.7e-4 | 6.1e-3 |
| Thigh: proximal force (N) | 2,188,914 | 4.9e-3 | 0.034 | 0.26 |
| Thigh: proximal moment (N m) | 2,188,914 | 4.4e-3 | 0.075 | 0.82 |
| Pelvis: proximal force (N) | 1,094,457 | 9.3e-3 | 0.05 | 0.37 |
| Pelvis: proximal moment (N m) | 1,094,457 | 2.5e-3 | 0.018 | 0.12 |
| Hip moment (N m/kg) | 2,188,914 | 8.1e-5 | 1.2e-3 | 0.014 |
| Hip power (W/kg) | 2,188,914 | 4.4e-5 | 7.4e-4 | 0.043 |
| Hip force (N/kg) | 2,188,914 | 7.1e-5 | 5.2e-4 | 4.6e-3 |
| Hip angular velocity (deg/s) | 2,189,526 | 6.9e-3 | 0.15 | 0.93 |
| Knee moment (N m/kg) | 2,188,914 | 1.3e-5 | 3.3e-4 | 7.3e-3 |
| Knee power (W/kg) | 2,188,914 | 1.5e-5 | 3.4e-4 | 9e-3 |
| Knee force (N/kg) | 2,188,914 | 1.2e-4 | 6.4e-3 | 0.085 |
| Knee angular velocity (deg/s) | 2,189,526 | 1.8e-4 | 2.4e-3 | 0.018 |
| Ankle moment (N m/kg) | 2,188,914 | 6.5e-7 | 1.3e-5 | 1.3e-4 |
| Ankle power (W/kg) | 2,188,914 | 3.1e-7 | 1.1e-5 | 6e-4 |
| Ankle force (N/kg) | 2,188,914 | 4.8e-6 | 3.1e-5 | 5.5e-4 |
| Ankle angular velocity (deg/s) | 2,189,526 | 1.7e-4 | 1.6e-3 | 0.041 |

The pelvis's proximal force and moment, with the pelvis as a cylinder of radius and length h (section 7
of METHODS.md): fed the exported thigh loads and pelvis kinematics, they agree on eight trials to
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
  no structure is partly assigned. At analog rate (frames and samples counted from 0, frame f at sample
  10f), a structure of frames a to b-1 covers samples 10a-9 to 10b-1: every sample after the last
  frame without positive force up to the next one. Only frame-level decisions are visible.
* Per frame, neither the distance from the centre of pressure to a foot nor the force level separates
  assigned from unassigned frames; some loaded contacts (600 N, 140 frames) are not assigned at all.
* Per structure, the mean 3-D distance from the centre of pressure to the nearest foot's centre of mass
  separates them: assigned contacts above 20 N lie at 0.26 to 0.62 m, unassigned ones at 0.66 m or more,
  driven by touch-down and toe-off frames where the centre of pressure is far off. Using only the
  first frame, the peak, the median, the horizontal distance, an analog-rate mean, frames on the plate,
  or the window shifted by one frame at either end all agree less well.

Agreement of the rule with the export, 51 trials (with the exact platform outputs above):

| | Agree | Of |
|---|---:|---:|
| Force structures | 52,538 (98.82 %) | 53,164 |
| Contacts above 20 N | 5,696 (97.7 %) | 5,833 |
| Platform frames | 718,527 (98.42 %) | 730,046 |

The 0.5 m limit itself is confirmed: of the 53,164 structures, none that the export leaves unassigned has
a mean distance below 0.5 m here (the smallest is 0.50009 m). The differences are almost all one-sided:
about 600 structures that the export does assign have a mean of 0.50 to 0.65 m here, most of them tiny
(1 to 4 N, 2 to 4 frames), some full contacts whose mean is raised by a single frame near zero force
(at 0.002 N the centre of pressure lies 32 m away; that value is the exported one). The reference's
statistic is therefore lower than this mean for some structures and never higher across the limit. Ruled
out, each giving more differences than the plain mean (626 with the export read per structure): leaving
out or replacing (plate centre, lab origin, previous or next value) frames below a force threshold of
0.005 to 2 N; capping or dropping far frames; clamping the centre of pressure to the platform outline;
the mean over analog samples (any window, centre of mass held or interpolated); the centre of
pressure from another sample of the frame or averaged over the frame; the centre of mass one frame
earlier or later, or from unfiltered markers; distance to segment ends or the segment axis; median,
weighted, root-mean-square, trimmed or off-by-one means; structures defined by any positive sample in
the frame. The rule is kept as described in METHODS.md.

Checked further, again without finding the exact rule:

* The structure extended by the neighbouring frame (before, after or both): 2,800 to 3,272 differences.
* Frames dropped when their distance lies more than 1.5 to 5 standard deviations from the structure's
  mean (once or repeated): 664 or more.
* Structures defined on analog samples (runs of samples with positive force, centre of mass
  interpolated to the sample), with the mean, median or a trimmed mean: worse on six test trials.
* The centre of pressure moved to another height before measuring the distance (lab floor, or the
  platform surface plus or minus 0.02 to 0.2 m): the lab floor gives 1,640 differences.
* Some statistics do come closer without matching: a power mean of the distances with exponent 0.75
  gives 487 differences, and the platform surface raised by 0.02 m gives 524. Neither has a physical
  reason, and both are tuned to this data, so neither is adopted.

Two facts bound what the reference can be doing:

* **The differences are one-sided.** With the plain mean, the library never assigns a contact above
  20 N that the export leaves unassigned. All 135 such disagreements are contacts that the export assigns
  to a foot and the library leaves out. Any minimum force for the frames that enter the mean (0.5 to
  10 N) assigns 156 to 195 contacts that the export leaves out, so it trades one kind of difference for
  the other.
* **Frame distances alone cannot decide it.** Among two-frame structures, one at 0.562 m and 0.582 m
  from the nearest foot is assigned, while another at 0.467 m and 0.540 m is not. Both force values
  of each are small and positive. No statistic of the two distances puts both on the right side of the
  limit. The reference therefore uses something that is not in the exported frame values: for example
  data between the frames, a centre of pressure computed in another way inside the software, or
  earlier decisions.

The ideas that follow from this are in [IMPROVING.md](IMPROVING.md).

### Conventions of this dataset

* Hip and knee angles are plain Cardan x-y-z angles; ankle angles are relative to the standing pose.
* For the left side the dataset reports abduction-adduction and axial rotation negated.
* The tracking residual is the mean marker distance, not the root mean square.

## Not validated

* Type-2 platforms (synthetic tests only), tilted platforms, a non-zero `ORIGIN` parameter.
* Reconstruction residual and camera mask of floating-point recordings written with DEC floats (not
  decoded; Intel floating-point and integer recordings are).
* The last detail of the force platform assignment (98.8 % of force structures agree, see above).
* Signals with gaps in filtered form beyond what the 58 trials contain.
* The other 272 trials of the dataset. The script runs on as many as are unpacked.
