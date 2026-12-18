# Methods

Notation: "single precision" is IEEE 754 binary32, "double" is binary64. Motion-capture files store
values in single precision; results here are rounded to single precision wherever a value is stored.

## 1. Reading a recording (`mocapcore.c3d`)

* Marker coordinates are converted to metres in single precision: `float32(value) * float32(scale)`,
  with scale 0.001 for millimetres. Converting in double and rounding afterwards changes about half of
  all samples by one single-precision step.
* A sample the file marks as invalid (negative residual) becomes NaN in all three coordinates.
* `residuals_and_cameras()` decodes the fourth word of each point sample: low byte the reconstruction
  residual in units of the point scale (returned in the file's length unit), high byte one bit per
  camera. The scale and data start are taken from the POINT parameters, not the header, because files
  written with DEC processor format store the header scale as a DEC float. Integer and Intel
  floating-point data are handled.
* Analog channels are returned in the file's own units and at the analog rate, as single-precision values.
* Force-platform parameters (type, corners, origin, channels, calibration matrix, zero range) are returned
  per platform.

## 2. Low-pass filter (`mocapcore.filters`)

A second-order Butterworth low-pass

    y[n] = b0 x[n] + b1 x[n-1] + b2 x[n-2] + a1 y[n-1] + a2 y[n-2]

run forward and then backward over the signal. Two passes give a fourth-order filter without phase
shift, and lower the cut-off; the requested cut-off `fc` is therefore corrected first and then pre-warped:

    C  = (2^(1/passes) - 1)^(1/4)          0.8022 for one forward-backward pass
    wc = tan(pi (fc / C) / fs)
    k1 = sqrt(2) wc,  k2 = wc^2
    b0 = k2 / (1 + k1 + k2),  b1 = 2 b0,  b2 = b0
    k3 = 2 b0 / k2
    a1 = -2 b0 + k3,  a2 = 1 - 2 b0 - k3

(Winter, *Biomechanics and Motor Control of Human Movement*.) With these coefficients the complete filter
has -3 dB at `fc` (tested).

Steps, for each gap-free run of samples:

1. Round the input to single precision.
2. Remove the straight line through the first and the last sample: slope `(x[N-1] - x[0]) / (N - 1)`
   in single precision; subtract `slope * n`, then `x[0]`, each rounded to single precision.
3. Extend both ends by `n_reflected` samples mirrored about the end point (`2 d[0] - d[k]`), computed in
   single precision. At the far end the end value is a small residue of the detrending, and rounding the
   reflected values in double precision changes the last digit of the final few filtered samples.
4. Forward pass. `y[0] = x[0]`; `y[1] = ((x[0] + 2 x[1]) + x[2]) / 4` accumulated in single precision;
   afterwards the recursion, each step computed in double and stored in single precision.
5. Backward pass over the reversed output, the same recursion, with `y[1] = x[1]`.
6. Cut the extensions off and add the line back: `y + float32(x[0] + slope * n)`, stored in single precision.

Missing samples split a signal into runs; each run is filtered separately and the gaps stay missing.

## 3. Force platforms (`mocapcore.forceplate`)

### Platform frame

With the corners `c1..c4` in C3D order, converted to metres in single precision:

    x = unit(c4 - c3)        z = unit(x cross unit(c2 - c3))        y = z cross x
    centre = ((c1 + c2) + c3 + c4) / 4

`R = [x y z]` takes platform coordinates to the lab. For a platform lying flat with its top surface up,
`z` points down, so a downward push is a positive platform `Fz` and a positive (upward) lab reaction.

Along the platform normal the centre is taken from the corners converted in double precision (the
in-plane part stays single precision). This reproduces the stored height of the centre of pressure on
level platforms; it has not been checked on tilted ones.

### Channels to force and moment

*Type 2*: six channels `Fx Fy Fz` in N and `Mx My Mz` in N mm about the platform origin. Moments are
multiplied by 0.001 in single precision.

*Type 4*: six channels in volts and a 6 x 6 calibration matrix `C`, stored by row. Each value of `C` is
first written with 6 significant digits (`"%g"`) and read back in single precision; this matters where a
file stores a value one step away from the float nearest its decimal.

    baseline = mean of each channel over the zero range        (running sum in single precision)
    v        = channels - baseline                             (single precision)
    C[3:6]   = C[3:6] * 0.001                                  (rows 4-6, single precision)
    w        = sum over j of v[j] * C[j]                       (products and running sum in single precision)

`w = (Fx, Fy, Fz, Mx, My, Mz)` in N and N m, that is, the transposed matrix applied to the channel
vector. The zero range is a choice of whoever processes the data; `ForcePlatform.baseline` takes
0-based sample indices.

### Lab quantities

With `o` the `ORIGIN` parameter in metres (zero for many platforms):

    COPx = (oz Fx - My) / Fz + ox
    COPy = (oz Fy + Mx) / Fz + oy
    Tz   = Mz - ((COPx - ox) Fy - (COPy - oy) Fx)

    force (lab)       = R (Fx, Fy, Fz)
    centre of pressure = centre + R (COPx, COPy, 0)
    free moment        = Tz * z

These are computed in double precision from the single-precision `w` and stored in single precision.

### Unloaded platform

If `min_force` is given, samples whose lab vertical force is not at least `min_force` are unloaded:
force and free moment are zero and the centre of pressure is missing. The comparison is on the signed
value.

## 4. Rigid-body pose (`mocapcore.rigid`)

Given the positions `a_j` of a segment's markers in the segment frame (the template) and their measured
positions `b_j` in one frame of a recording, the pose is the rotation `R` and translation `t` minimising
`sum |R a_j + t - b_j|^2`. Closed form (Kabsch 1976; Arun, Huang and Blostein 1987; Soderkvist and Wedin
1993): with both sets centred, `H = sum b_j a_j^T = U S V^T`, `R = U diag(1, 1, det(U V^T)) V^T`,
`t = mean(b) - R mean(a)`. Markers missing in a frame are left out; with fewer than three the pose is
missing. The residual reported per frame is the mean distance between measured and fitted markers.

This is computed in double precision. Software that iterates in a different way agrees with it to about
the single-precision resolution of the result, not bit for bit.

## 5. Segment frames (`mocapcore.segments`)

A segment is calibrated on a standing recording, using the mean position of each marker over the
recording.

### Limb segments

Each end is given by a joint centre, by a lateral and a medial marker (the end is midway), or by a
lateral marker and a radius. A preliminary frame has z from the distal to the proximal end centre and x
along the medial-to-lateral direction of a marker pair, made perpendicular to z. Every defining point is
described by its distance from the z axis and its position along it; laid flat in the plane y = 0, these
descriptions form a rigid template (a joint centre sits on the axis). The segment frame is the
least-squares pose of this template on the points (section 4). The origin is the proximal end and the
distal end is at (0, 0, -length), the length being the distance between the two end centres.

If the defining points lie in one plane the result is the preliminary frame. If they do not (four
markers rarely do), the disagreement is shared among them, and the ends move away from the marker
midpoints by a fraction of a millimetre to a few millimetres.

*Lateral marker and radius.* The end centre is the point in the plane of the other end centre, the
marker and the medial-lateral direction from which the marker lies exactly `radius` to the lateral side,
at right angles to the segment axis. The length is then `sqrt(d^2 - radius^2)`, d being the distance from
the other end to the marker.

*Joint centre with a single lateral marker* (a thigh defined by the hip joint centre and the greater
trochanter). The marker enters the template like any other. In this case the axial offsets of the marker
pair at the other end are entered with the opposite sign. That is an empirical choice, explained in
docs/VALIDATION.md.

For the left side, `mirror=True` reverses x and y so that x points to the subject's right on both sides.

### Pelvis

From the two anterior superior iliac spines (ASIS) and the sacrum: a symmetric template with the spines at
(+h, 0, 0) and (-h, 0, 0) and the sacrum at (0, -d, 0), where h is half the ASIS distance and d the
distance from the ASIS midpoint to the sacrum, fitted to the three markers. A sacrum marker that is not
on the midline therefore turns the frame slightly about the vertical and moves the origin off the ASIS
midpoint. x right, y forward, z up; segment length h, pointing down.

### Hip joint centre

`davis_hip_centre` gives the regression of Davis et al. (1991) in the pelvis frame above, from leg length
and ASIS distance:

    C = 0.115 leg - 0.0153        x_dis = 0.1288 leg - 0.04856        theta = 28.4 deg, beta = 18 deg
    lateral  = ASIS/2 - C sin(theta)
    forward  = (-x_dis - r_marker) cos(beta) + C cos(theta) sin(beta)
    upward   = (-x_dis - r_marker) sin(beta) - C cos(theta) cos(beta)

### Tracking

The standing positions of the tracking markers, expressed in the segment frame, are the template; the
pose in each frame of a movement is its rigid-body fit to the (filtered) markers.

## 6. Joint angles (`mocapcore.angles`)

Cardan angles of the distal segment relative to the proximal one, about x, then y, then z of the moving
frame: `R_prox^T R_dist = Rx(a) Ry(b) Rz(c)`, so `b = asin(M13)`, `a = atan2(-M23, M33)`,
`c = atan2(-M12, M11)`. With x to the right, y forward and z up these are flexion-extension,
abduction-adduction and axial rotation.

Optionally the angles are taken relative to the standing pose: the relative rotation is multiplied on
the right by the transpose of its standing value, which is the same as re-aligning the distal frame with
the proximal one in standing. This is the usual way to report ankle angles, because a foot frame built
from heel and forefoot markers is far from parallel to the shank.

## 7. Body segment parameters (`mocapcore.inertia`)

*Mass*: a fixed fraction of body mass (Dempster 1955, as tabulated by Winter): foot 0.0145, shank 0.0465,
thigh 0.100, pelvis 0.142.

*Shape*: a limb segment is a uniform frustum of a cone (Hanavan 1964) between its two end radii. With
`x = r_distal / r_proximal`:

    centre of mass, from the proximal end:  L (1 + 2x + 3x^2) / (4 (1 + x + x^2))
    axial moment of inertia:               Izz = 3 m / 10 * r_p^2 (1 + x + x^2 + x^3 + x^4) / (1 + x + x^2)
    transverse, about the centre of mass:   Ixx = Iyy = Izz / 2 + 3 m L^2 (1 + 4x + 10x^2 + 4x^3 + x^4) / (80 (1 + x + x^2)^2)

The radius at an end is half the distance between its lateral and medial markers; for an end given by a
joint centre and one lateral marker, the distance from the joint centre to that marker; for an end given
by a lateral marker and a radius, that radius. The pelvis is a cylinder whose radius and length both equal
the pelvis length h (half the distance between the spines): `frustum_inertia(m, h, h, h)`, that is
Izz = m h^2 / 2 and Ixx = Iyy = m h^2 / 3, with the centre of mass at h / 2.

## 8. Derivatives (`mocapcore.derivatives`)

    velocity        v[i] = (x[i+1] - x[i-1]) / (2h)
    acceleration    a[i] = (x[i+1] - 2 x[i] + x[i-1]) / h^2
    angular velocity, lab frame:  the rotation R[i+1] R[i-1]^T as axis x angle, divided by 2h
    angular acceleration:         central difference of the angular velocity

The rotation-vector form of the angular velocity is exact for a constant rotation rate; the more common
`dR/dt R^T` with differenced matrix entries is not (it differs by about 1e-4 relative at walking speeds).

## 9. Inverse dynamics (`mocapcore.dynamics`)

For each segment, starting from the foot, with lab-frame vectors and the proximal force and moment being
what the segment above exerts on this one:

    F_prox = m (a_cg - g) - F_dist
    M_prox = R (I alpha' + omega' x I omega') - M_dist - (p_dist - cg) x F_dist - (p_prox - cg) x F_prox

where ' marks vectors in the segment axes and g = (0, 0, -9.81) m/s^2. At the foot the distal load is the
ground reaction force at the centre of pressure with the free moment, taken at the first analog sample of
each marker frame. For the shank and the thigh it is the opposite of the force and moment at the proximal
end of the segment below, applied at **that segment's proximal end**: the two segments are tracked
independently, so the ankle of the foot and the ankle of the shank are not the same point, and the
choice matters (up to several N m).

The pelvis carries both thighs: the opposites of the two thighs' proximal forces and moments, applied
at the thighs' proximal ends, are combined into one force and moment about the pelvis centre of mass,
and the equations give the load at the pelvis's own proximal end (what the trunk would have to supply).

Reported joint quantities, as in the reference dataset:

* joint moment: the proximal moment of the distal segment, expressed in the axes of the proximal segment,
  divided by body mass (N m/kg);
* joint force: the proximal force of the distal segment, likewise, divided by body mass (N/kg);
* joint power: per component, moment times the same component of the relative angular velocity
  (distal minus proximal) in the proximal axes, divided by body mass; the three add up to the joint power;
* joint angular velocity (`joint_angular_velocity`): distal minus proximal angular velocity, in the
  **distal** axes, reported in deg/s, with the left side's y and z negated like the angles.

Other quantities the reference reports, all reproduced with functions already described:

* velocities of the centre of mass and of the segment ends: `first_derivative` of the positions;
* whole-body centre of mass (`centre_of_mass`): the mass-weighted mean of the segment centres of mass
  (pelvis and legs in this model);
* a segment's centre of mass relative to the joint below it: centre of mass minus the proximal end of
  the next segment down, in the segment's own axes (`to_segment_frame`); for the pelvis, the next
  segment is the thigh of that side.

Which platform loads which foot is decided by section 10.

## 10. Force platform assignment (`mocapcore.assignment`)

A *force structure* is a maximal run of marker frames in which a platform's vertical force (at the first
analog sample of the frame) is positive. Every structure goes, as a whole, to one segment or to none:

    d_s     = mean over the frames of the structure of | cop - cg_s |     (3-D distance, metres)
    segment = argmin_s d_s,  provided d_s < max_distance  (default 0.5 m)

The candidates are the centres of mass of all segments passed in (in the validation: pelvis, thighs,
shanks and feet). Frames where the centre of pressure or a centre of mass is missing are left out of the
mean. Frames at touch-down and toe-off, where the force is a few newtons and the centre of pressure can
lie metres away, are **not** left out: they can push a clean contact over the limit, and the reference
software leaves those contacts unassigned too.

`assignment_masks` turns the result into one (frames, platforms) mask per segment. A segment can be
assigned two platforms at once; its ground reaction is then the sum.
