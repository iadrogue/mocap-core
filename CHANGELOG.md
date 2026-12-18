# Changelog

## 0.1.0 (unreleased)

First public version.

* C3D reading: markers, analog channels, force-platform parameters, residual and camera mask.
* Zero-lag Butterworth low-pass filter with gap handling and end reflection.
* Force platforms of C3D type 2 and 4: force, centre of pressure and free moment in the lab frame.
* Rigid-body pose (least squares), segment frames, hip joint centre, tracking, Cardan joint angles.
* Segment parameters, derivatives, Newton-Euler inverse dynamics, joint forces, moments and powers.
* Automatic force-platform assignment by the nearest centre of mass.
* `LowerBodyModel`: a seven-segment lower-body model from calibration to joint loads.
* Value-by-value validation against a public walking dataset (see docs/VALIDATION.md).
