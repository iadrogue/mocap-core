# Reference dataset

T. J. van der Zee, E. M. Mundinger, A. D. Kuo, *A biomechanics dataset of healthy human walking at various
speeds, step lengths and step widths*, Scientific Data (2022), https://doi.org/10.1038/s41597-022-01817-1

Data: figshare collection 5897423, all parts under CC0
(https://springernature.figshare.com/collections/A_biomechanics_dataset_of_healthy_human_walking_at_various_speeds_step_lengths_and_step_widths/5897423).

| Part | Size | MD5 | Needed |
|---|---:|---|---|
| Level 1 - C3D files.zip | 1.07 GB | cf4c7af4ecd8bd2f072d0feee855b53f | yes |
| Level 3 - MATLAB files.zip | 9.05 GB | 2bddee137dd451708596cd9391fa6b22 | yes (the per-trial exports) |
| trial_look_up.xlsx | 11 kB | b760c6a0c9a1493c3e42101348034c08 | optional |
| Level 2 - CMO files.zip | 5.47 GB | 6934a7045a9d563c98813c584773b6c2 | only its `model templates` folder (text files, 10 kB each), for the segment model check |

Download with a browser (the file server refuses command-line clients) and unpack both archives into one
folder. The Level 3 archive is a ZIP64 file; if your `unzip` reports it as corrupt, use Python's `zipfile`
or 7-Zip. Only the per-trial export files (`p<participant>export_T<trial>.mat`) are used, and you may
unpack just a few of them.

```
dataset/
  Level 1 - C3D files/p1_c3dfiles/p1_trial1.c3d ...
  Level 3 - MATLAB files/<per-trial exports>/P1exportedfiles/p1export_T01.mat ...
  model templates/p2modeltemplate.mdh ...        (from the Level 2 archive; optional)
```

Then

```
python validation/validate_walking.py dataset --min-force -5
python validation/validate_walking_model.py dataset
MOCAPCORE_WALKING_DATA=dataset pytest
```

Processing settings used by the dataset authors, as documented with the data: markers low-pass 6 Hz with
120 reflected samples; analog channels low-pass 25 Hz; force-platform baseline taken over a range of 20
marker frames per platform, stored in each export as `ForcePlatformZeros`. The `--min-force -5` threshold
is the one set in the export script published with the authors' example code
(https://github.com/timvanderzee/human-walking-biomechanics, MIT licence).
