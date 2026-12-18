# Improving the library

This page lists what is still open and how it could be closed, along with what would make the library
more useful. The open points are the two places where the library does not yet reproduce the reference
exactly: the force platform assignment and the thigh frame. The evidence for both is in
[VALIDATION.md](VALIDATION.md). The rule for any change stays the same: a method enters the library
only if it is published or confirmed by public data, and [PROVENANCE.md](PROVENANCE.md) records where it
came from.

## 1. Force platform assignment (98.8 % of structures agree)

**Where it stands.** The library assigns each force structure to the segment whose centre of mass is
nearest on average, up to 0.5 m. It disagrees with the export on 626 of 53,164 structures, 135 of them
above 20 N. Every one of those 135 is a contact that the export assigns and the library leaves out,
because one or two frames near zero force put the centre of pressure far away. The library never
assigns a loaded contact that the export leaves out. Two-frame cases show that the exported frame values
alone cannot reproduce the decision (VALIDATION.md, "Force platform assignment").

**Ideas, roughly in order of expected value:**

1. **Look for a second public dataset with exported assignments.** A dataset processed in the same
   way with other settings (another distance limit, another force threshold, other sampling rates)
   would separate hypotheses that this dataset cannot. A dataset at an analog-to-frame ratio other than
   10 would show whether data between the frames plays a part.
2. **Look for structure in the 626 differences.** Check whether they cluster by participant, platform,
   walking condition, or position in the trial, or follow a previous structure on the same platform.
   A link to the previous decision would point to state carried between structures.
3. **Test the data between frames more fully.** Analog-rate statistics were tried with the frame-level
   structure and with sample-level runs. Not yet tried: the force and centre of pressure averaged over
   the samples that each frame stands for, weighted by force, combined with the plain mean over frames.
4. **Give users a review step.** A helper that lists unassigned structures above a given force, with
   their mean distance to each segment, would let users confirm or override the decision. This matters
   more than the last 1.2 %: a contact that starts or ends with a noisy centre of pressure can be left
   out by the reference software too.
5. **Offer alternative rules, clearly labelled.** For example a minimum force for the frames that enter
   the mean, or assignment from gait events detected in the marker data. These do not match the
   reference (a minimum force trades one kind of difference for the other), so they must stay options,
   with the reference rule as the default.

**Tried without success (details in VALIDATION.md):** about thirty variants of the statistic, the
structure, the centre of mass, the centre of pressure, and force thresholds. A power mean (exponent 0.75)
and a centre of pressure raised by 0.02 m come closer (487 and 524 differences) but are tuned to this data,
so they are not adopted.

## 2. Thigh frame (ends within 0.02 to 0.7 mm)

**Where it stands.** The thigh has a joint centre and a single lateral marker at its proximal end. Its
frame is a least-squares fit of a flat template. The library's template differs from the reference's by
0.3 mrad (median) and up to 3 mrad. Hip and knee angles inherit up to 0.5 degrees, knee and hip moments
up to 0.005 and 0.014 N m/kg.

**Ideas:**

1. **More legs with other geometry.** The dataset's other 272 trials do not add legs (the 18 come from
   the standing trials of participants 2 to 10). A second public dataset with this thigh definition and
   exported segment poses would test the candidate templates on new anatomy.
2. **The thigh's radii.** In the model template the thigh's proximal and distal radius values are
   referenced but not defined, and the model sets a joint-radius ratio of 2. The library uses the
   hip-centre-to-trochanter distance and half the knee width, which reproduces the inertial
   properties. How the template uses them for the frame is not known. A dataset in which these values
   are defined would show their effect.
3. **Reduce the dependence.** Where 0.5 degrees matters, users can define the thigh like the shank,
   from a pair of points at each end; that rule is reproduced exactly.

**Tried without success (details in VALIDATION.md):** point weights, plane fits, projected or turned
trochanter, iterated axes, virtual medial points, and virtual proximal pairs around the hip centre.

## 3. Coverage

* **The rest of the dataset.** 58 of the 330 trials are checked. Running the validation over all of them
  needs only the download and time (`validation/validate_walking.py` takes as many as are unpacked).
* **Type-2 force platforms, tilted platforms, a non-zero `ORIGIN`.** These follow the same formulas but
  are covered by synthetic tests only. A public recording with type-2 platforms and exported forces
  would close this.
* **DEC floating-point C3D files.** The residual and camera mask are not decoded for them.
* **Other public datasets worth checking** (licence, and whether processed reference values are
  included, both need checking first): overground and treadmill walking and running datasets published
  with C3D files and processed kinematics and kinetics, for example those of Fukuchi et al. (2017, 2018)
  and Schreiber and Moissenet (2019).

## 4. Library

* **Tests that need no data.** Most tests are synthetic. The value-by-value checks need the dataset
  (`MOCAPCORE_WALKING_DATA`). A small, licence-compatible extract (one trial, cut short) inside the test
  folder would let continuous integration run them.
* **Continuous integration** across Python and NumPy versions. Single-precision steps are sensitive to
  how NumPy rounds, so a NumPy change should fail a test, not change a result quietly.
* **Features often needed next:** gait event detection from markers or force, time normalisation to
  the gait cycle, joint power, gap filling, upper-body segments, export to common formats (CSV, MAT, an
  OpenSim motion file).
* **Configurable assignment:** the distance limit is already a parameter; the statistic and the review
  helper above would follow the same pattern.

## 5. Before a first release

* Choose a licence (none has been chosen).
* Set the version and add a changelog.
* Cite the dataset and the published methods (see PROVENANCE.md) in the README as well.
