# Methods

Notation: "single precision" is IEEE 754 binary32, "double" is binary64. Motion-capture files store
values in single precision; results here are rounded to single precision wherever a value is stored.

## 1. Reading a recording (`mocapcore.c3d`)

* Marker coordinates are converted to metres in single precision: `float32(value) * float32(scale)`,
  with scale 0.001 for millimetres. Converting in double and rounding afterwards changes about half of
  all samples by one single-precision step.
* A sample the file marks as invalid (negative residual) becomes NaN in all three coordinates.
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
3. Extend both ends by `n_reflected` samples mirrored about the end point (`2 d[0] - d[k]`).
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

*Type 4*: six channels in volts and a 6 x 6 calibration matrix `C`, stored by row.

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
