# Provenance

This file states plainly where the contents of the repository come from.

## Reference data

Only the public walking dataset named in [validation/README.md](../validation/README.md) is used as a
reference. Its authors released it under CC0. No data file from it is stored in this repository; the
validation script reads a local copy.

## Methods

* The filter design (second-order Butterworth, forward-backward, cut-off correction and pre-warping) and
  the force-platform formulas (axes from the corners, centre of pressure, free moment) are standard and
  published; see docs/METHODS.md for the references and the exact form used.
* The numerical details that decide the last stored digit (which steps are single precision, the
  start-up of the recursion, the handling of the ends, the baseline of type-4 platforms) are not
  published anywhere we know of. They were found by comparing computed values with reference values.
* Part of that work was first done in an earlier, private project on other recordings. Nothing from
  those recordings is in this repository. Every detail kept here has been confirmed on the public
  dataset, and where the public dataset showed a different behaviour (the form of the cut-off
  correction, the type of force platform) the public dataset decided.
* The rigid-body fit is the published closed form. The private project used a different, software-specific
  solver; that solver is deliberately not included here.
* Segment frames: that a frame is obtained by fitting a flat template of the defining points was first
  seen in the private project. The pelvis template, the lateral-marker-and-radius construction, the thigh
  case, the residual definition and the angle conventions were worked out on the public dataset, whose
  model files (plain text, part of the CC0 release) say which markers define each segment.
* Inverse dynamics: masses, the frustum model, the derivative and angular-velocity formulas, where the
  reaction of the segment below is applied, and the reporting conventions were identified on the public
  dataset. The private project had used the same frustum model with software-specific single-precision
  arithmetic; that arithmetic is not included, the textbook double-precision formulas are.
* The type-4 force-platform computation, the baseline rule, the height of the platform centre and the
  unloaded threshold were worked out on the public dataset alone.
* Force platform assignment: that the nearest segment centre of mass within a distance limit receives the
  force is how vendors of gait software describe their automatic assignment in public documentation. That
  the decision is made per run of positive force, with the 3-D distance averaged over the whole run, was
  established on the public dataset alone.

## What "validated" means here

Agreement of stored values with the values exported by the dataset authors' processing software, as
reported in docs/VALIDATION.md. It is evidence that this library and that software compute the same
thing on those recordings; it is not a statement about either being right in an absolute sense.
