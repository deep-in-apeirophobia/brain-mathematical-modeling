# UCLA CNP resting fMRI in the COBRE layout

`prepare_ucla.py` turns the public fMRIPrep derivatives of the UCLA Consortium for Neuropsychiatric Phenomics
study into regional series that the COBRE forecasting analysis can read. Everything it writes goes to `ucla/`,
which git ignores because the files are participant-level.

No forecasting, connectivity or group-difference result was computed on these data. The numbers below are
counts, age and sex, kept frames, head motion, and quality checks pooled over both groups.

## Status

Built on 2027-01-01. All 172 participants with resting derivatives are downloaded and processed: 50 patients
and 122 controls. 162 pass the 60-frame rule: 43 patients and 119 controls. The download had no failed file.
The deep structures exist for a small subset only, see "Deep structures".

## Sources

| What | Where |
| --- | --- |
| Dataset | OpenNeuro ds000030, "UCLA Consortium for Neuropsychiatric Phenomics LA5c Study", https://openneuro.org/datasets/ds000030 |
| Participants table | https://raw.githubusercontent.com/OpenNeuroDatasets/ds000030/1.0.0/participants.tsv |
| fMRIPrep derivatives | `https://s3.amazonaws.com/openneuro/ds000030/ds000030_R1.0.5/uncompressed/derivatives/fmriprep/sub-X/func/`, public, no credentials |
| Data descriptor | Poldrack et al. 2016, Scientific Data, https://www.nature.com/articles/sdata2016110 |
| Derivatives paper | Gorgolewski et al. 2017, F1000Research 6:1262, https://f1000research.com/articles/6-1262/v2 |
| Parcellation | Schaefer 2018, 100 parcels, 7 networks, on fsaverage5. Key `schaefer_100` of `surface.npz` in this folder |

Licence: CC0. `dataset_description.json` at tag 1.0.0 says `"License": "CC0"`
(https://raw.githubusercontent.com/OpenNeuroDatasets/ds000030/1.0.0/dataset_description.json, copy in `ucla/`).
I read the JSON and did not open the OpenNeuro web page. The dataset asks users to cite the two papers above.

Per participant the script fetches three files: `sub-X_task-rest_bold_confounds.tsv` (53 KB) and
`sub-X_task-rest_bold_space-fsaverage5.{L,R}.func.gii` (6.6 MB each).

## TR and scan length

TR is 2 s. 171 of the 172 scans have 152 volumes (304 s). One scan, of a control, has 128. Its series is padded
with NaN from frame 129 on. The ids are in `data/ucla/qc_with_ids/`, which is not in git. Three sources agree on the TR:

- the per-scan sidecar `ds000030_R1.0.5/uncompressed/sub-XXXXX/func/sub-XXXXX_task-rest_bold.json` on S3 has `"RepetitionTime": 2`
- the NIfTI header of `sub-XXXXX_task-rest_bold_space-MNI152NLin2009cAsym_preproc.nii.gz` has dim 65 x 77 x 49 x 152,
  pixdim[4] = 2.0 with time unit seconds, voxels 3 x 3 x 4 mm (first 64 KB of the file, kept in `ucla/meta/mni_head.bin`)
- the GIFTI files carry `TimeStep = 2000.000000` (milliseconds) on every frame

The dataset-level `task-rest_bold.json` has no `RepetitionTime`, so it cannot be the citation.
`build` counts the volumes of every participant (`n_frames_total` in `ucla_subjects.csv`) and stops if a GIFTI
frame has a `TimeStep` other than 2000.

## Cohort

The claim to check was "about 50 schizophrenia participants and 127 controls, and scanner use differs sharply
between groups". The 50 is right. 127 is the number of controls with `rest == 1` in `participants.tsv`, but only
122 of them have fMRIPrep output. The scanner imbalance is real.

| | SCHZ | CONTROL |
| --- | --- | --- |
| In `participants.tsv` | 50 | 130 |
| `rest == 1` | 50 | 127 |
| `rest == 1` and resting fMRIPrep derivatives on S3 | 50 | 122 |

Five controls have a raw resting scan but no fMRIPrep folder at all. All five carry the `ghost`
flag. Three controls have no resting scan (`rest` is `n/a`).

Participants with derivatives, by scanner (`ScannerSerialNumber`) and ghost flag (`ghost_NoGhost`):

| | scanner 35343 | scanner 35426 | ghost | no ghost |
| --- | --- | --- | --- | --- |
| SCHZ (50) | 25 | 25 | 20 | 30 |
| CONTROL (122) | 100 | 22 | 14 | 108 |

| | 35343, no ghost | 35343, ghost | 35426, no ghost | 35426, ghost |
| --- | --- | --- | --- | --- |
| SCHZ | 11 | 14 | 19 | 6 |
| CONTROL | 89 | 11 | 19 | 3 |

Half the patients were scanned on 35426 against 18% of the controls, and 40% of the patients have the ghost flag
against 11% of the controls. Sex differs too: 38 of 50 patients are male against 65 of 122 controls. Any group
comparison needs scanner as a covariate or a scanner-matched control set.

`ucla/cohort.csv` holds the per-participant table with the S3 file sizes.

## Processing

`prepare_ucla.py build` does this for each participant.

1. Read both GIFTI files with nibabel and stack them as frames x 20484 vertices, left hemisphere first. This is
   the vertex order of `surface.npz`.
2. Average the vertices of each Schaefer parcel in each frame. Codes 1 to 50 are the left hemisphere, 51 to 100
   the right, 0 is the medial wall and is not used. The parcel order equals the first 100 names of
   `connectome.npz`. Vertices whose series is constant are left out of the average. fMRIPrep writes zeros where
   the volume did not cover the surface. The worst parcel in any participant still had 93% of its vertices.
3. Mark kept frames. A frame is dropped if `FramewiseDisplacement` > 0.5 mm, and so are the frame before it and the
   two frames after it. The first frame has no FD and counts as still.
4. Build the confound matrix: six discrete cosine regressors, the six motion parameters (`X`, `Y`, `Z`, `RotX`,
   `RotY`, `RotZ`) and `WhiteMatter`. Standardise each column over the whole scan and add an intercept. That is
   14 regressors. The 128-volume scan gets five cosines and 13 regressors.
5. Fit the regression on kept frames only, subtract the fit from all frames, z-score each region over kept
   frames, set dropped frames to NaN. Dropped frames stay in place, so frame t and frame t + 1 are always 2 s
   apart.
6. `gs` is the fMRIPrep `GlobalSignal` column, z-scored over kept frames, NaN on dropped frames. The script does
   not regress it from `ts`.
7. `include = 1` when at least 60 frames are kept. Every row is SCHZ or CONTROL already.

Two things the brief allowed for turned out to be needed.

- These confound files have no `Cosine*` columns. The script builds the drift terms itself:
  cos(pi k (2t + 1) / 2N) for k = 1 to 6 with N = 152. Six is floor(2 x N x TR x 0.01 Hz), so the fastest
  removed period is 101 s.
- These confound files have no CSF or ventricle column. The columns are `WhiteMatter`, `GlobalSignal`, three DVARS
  columns, `FramewiseDisplacement`, `tCompCor00` to `05`, `aCompCor00` to `05` and the six motion parameters. The
  regression therefore uses white matter only. I did not use the aCompCor components as a stand-in.

When a participant keeps 15 frames or fewer, the regression has nothing left to fit and the script writes an
all-NaN series. That happened for four participants (two controls, two patients), who keep 13, 6, 4 and 8 frames
and have `include = 0` anyway.

## Output

| File | Content |
| --- | --- |
| `ucla/ucla_ts.npz` | `ts`: participants x 152 frames x 100 regions, float32, NaN on dropped frames. `gs`: participants x 152. `ids`: participant ids in row order |
| `ucla/ucla_subjects.csv` | one row per participant, same order as the npz |
| `ucla/cohort.csv` | all 180 SCHZ and CONTROL participants, with `has_deriv` and S3 file sizes |
| `ucla/build_qc.csv` | per participant: volumes, regressor count, worst parcel coverage |
| `ucla/not_downloaded.txt` | participants with derivatives whose files were not on disk when `build` ran |
| `ucla/ucla_deep_ts.npz` | deep structures for a subset, see "Deep structures" |
| `ucla/check.log` | output of `check` on the final files |
| `ucla/raw/sub-X/` | the downloads |
| `ucla/raw_mni/sub-X/` | MNI volumes of the subset |
| `ucla/atlas/` | the template `aseg` |
| `ucla/meta/` | the header bytes, job log head and report used for the TR and version checks |

Columns of `ucla_subjects.csv`, with the same meaning as in `subjects.csv` where the name is shared:

| Column | Meaning |
| --- | --- |
| `id` | `participant_id`, for example `sub-XXXXX` |
| `age` | years |
| `sex` | `Male` or `Female` (from `gender` M or F) |
| `group` | `Patient` (SCHZ) or `Control` (CONTROL) |
| `scanner` | `ScannerSerialNumber`, 35343 or 35426 |
| `ghost` | 1 if `ghost_NoGhost` is `ghost`, else 0 |
| `frames` | kept frames |
| `fd` | mean FD over kept frames, mm |
| `fd_raw` | mean FD over all frames that have one (151), mm |
| `include` | 1 if `frames` >= 60 |
| `n_frames_total` | volumes in the scan |

There is no `dsm4` column. The public table gives only the diagnosis group.

## Counts after processing

172 participants, 162 included.

| Group | Scanner | Processed | Included | Excluded | Ghost flag | Median kept frames | Fewest kept frames | Mean FD, all frames | Mean FD, kept frames |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Control | 35343 | 100 | 97 | 3 | 11 | 148 | 6 | 0.172 | 0.121 |
| Control | 35426 | 22 | 22 | 0 | 3 | 152 | 77 | 0.121 | 0.105 |
| Patient | 35343 | 25 | 19 | 6 | 14 | 138 | 4 | 0.305 | 0.162 |
| Patient | 35426 | 25 | 24 | 1 | 6 | 130 | 55 | 0.205 | 0.152 |

Among the included only:

| Group | Scanner | n | Male | Mean age | Median kept frames | Mean FD, kept frames |
| --- | --- | --- | --- | --- | --- | --- |
| Control | 35343 | 97 | 52 | 31.4 | 148 | 0.117 |
| Control | 35426 | 22 | 11 | 31.0 | 152 | 0.105 |
| Patient | 35343 | 19 | 13 | 36.3 | 144 | 0.140 |
| Patient | 35426 | 24 | 20 | 35.7 | 132 | 0.148 |

The ten excluded participants all keep fewer than 60 frames: three controls (51, 13 and
6) and seven patients (4, 25, 57, 53, 8, 52 and 55). Nine of the ten were scanned on 35343. Among the included, kept frames run
from 61 to 152 and 72 participants keep all 152.

Patients move more than controls and lose more frames, as in COBRE. Scanner 35426 has only 22 included controls
for 24 included patients.

## Checks on the output

`prepare_ucla.py check` printed these on the final files. None of them is a forecasting, connectivity or group
outcome.

- `ts` is 172 x 152 x 100 float32, `gs` is 172 x 152 float32, and the row order equals `ucla_subjects.csv`.
- Every frame is either finite in all 100 regions or NaN in all of them. `gs` is NaN on the same frames.
- The NaN frames sit exactly where the scrubbing rule puts them when recomputed from the confound files, and the
  finite-frame count equals `frames`. Dropped frames were not squeezed out, so neighbouring frames are 2 s apart.
- No region is empty in any participant that has a series. Four excluded participants have no series at all,
  see above.
- Over kept frames every region has mean 0 (largest deviation 3e-8) and standard deviation 1.0000.
- Vertex order. In every participant 1722 of the 1736 medial-wall vertices of the Schaefer labels carry no signal
  in the fMRIPrep files, and at most 64 vertices inside parcels carry none. The two GIFTI files name themselves
  `CortexLeft` and `CortexRight`. Parcel centroids on the pial surface lie a median 3.4 mm (at most 7.7 mm) from
  the COBRE centroids in `connectome.npz`, in the same order.
- Lag-1 autocorrelation, pooled over both groups and never split by group. Over included participants and
  regions the median is 0.435, with 5% of values below 0.044 and 95% below 0.635. The same number for the COBRE
  cortex is 0.489 (5% at 0.157, 95% at 0.680). The lower UCLA value fits unsmoothed surface data.

Two things in the lag-1 check need a decision before the analysis runs.

- Seven of the 162 included participants have a median lag-1 below 0.2, and the lowest is -0.005. I looked at
  one, a patient, before any control was downloaded. Its parcel signals have lag-1 of 0.00 before any
  regression and its fMRIPrep global signal has lag-1 of -0.25, so the scan itself alternates from frame to
  frame. The pipeline did not cause it. `ucla/build_qc.csv` has the per-participant value in `lag1_median`. I
  did not tabulate it by group. An exclusion rule based on it should be fixed before anyone looks at outcomes.
- The four limbic parcels in the signal-dropout zone have the lowest lag-1. Pooled over all participants
  with a series, the region medians are 0.074 (`RH_Limbic_TempPole_1`), 0.078 (`RH_Limbic_OFC_1`), 0.079
  (`LH_Limbic_TempPole_1`) and 0.096 (`LH_Limbic_OFC_1`). White noise gives about zero. The highest region median
  is 0.556. In COBRE the lowest region median is 0.266. These four parcels carry little signal on the surface.

One more caution on the regression. In the four participants I examined, `WhiteMatter` correlates 0.47 to 0.76
with `GlobalSignal`, and the confound model removes 30% to 65% of parcel variance. White-matter regression here
may act partly like global-signal regression. I did not measure the same correlation in COBRE.

## Deep structures

`ucla/ucla_deep_ts.npz` holds the 16 non-cortical COBRE regions for the few participants whose 100 MB MNI
volume could be fetched before the deadline. The cortical file does not depend on it.

18 participants have it, all with `include = 1`:

| Group | Scanner 35343 | Scanner 35426 |
| --- | --- | --- |
| Patient (9) | 4 | 5 |
| Control (9) | 4 | 5 |

The row order of `ucla_deep_ts.npz` follows its own `ids` key, not the order of `ucla_ts.npz`.

Checks on this file: the NaN frames equal those of the cortical file for the same participants, no structure is
empty, every structure has mean 0 and standard deviation 1 over kept frames, and every structure has the same
voxel count in all 18 (thalamus 296 left and 272 right, accumbens 13 a side, cerebellar cortex about 1900 a
side). All 18 volumes are 65 x 77 x 49 x 152 with TR 2 s.

These series are noisy. Pooled over the 18 participants and 16 structures, the median lag-1 autocorrelation is
0.180, with 5% of values below -0.188. The same 16 regions in COBRE have a median of 0.382. Three of the 18,
all patients, are among the seven low-autocorrelation scans noted above, which pulls the
number down. Treat this file as a pilot. Eighteen participants cannot carry a replication.

How `build_deep` makes them:

1. Read `sub-X_task-rest_bold_space-MNI152NLin2009cAsym_preproc.nii.gz` (65 x 77 x 49 x 152, voxels 3 x 3 x 4 mm).
2. Take the structures from the FreeSurfer `aseg` of the same template,
   `tpl-MNI152NLin2009cAsym_res-02_seg-aseg_dseg.nii.gz` from TemplateFlow
   (https://templateflow.s3.amazonaws.com/tpl-MNI152NLin2009cAsym/tpl-MNI152NLin2009cAsym_res-02_seg-aseg_dseg.nii.gz).
   Codes: accumbens 26 and 58, amygdala 18 and 54, caudate 11 and 50, hippocampus 17 and 53, pallidum 13 and 52,
   putamen 12 and 51, thalamus 10 and 49, cerebellar cortex 8 and 47, left then right.
3. A BOLD voxel belongs to a structure when more than half of the 2 mm atlas voxels that fall in it carry that
   label and its series is not constant. The thalamus gets about 270 to 300 voxels a side, the accumbens 13.
4. Average the voxels, then run the same scrubbing, regression and z-score as for the cortex, with the same
   kept frames.

The region order is the COBRE order: `Laccumb, Lamyg, Lcaud, Lhippo, Lpal, Lput, Lthal`, the same seven on the
right, `Lcereb`, `Rcereb`. Keys: `ts` (participants x 152 x 16, float32), `ids`, `names`, `nvox`.

Differences from COBRE for these regions: the labels are FreeSurfer's, not Neuromorphometrics, the cerebellum
is cerebellar cortex only, and there is no 6 mm smoothing. The template `aseg` is one segmentation for
everyone, so it relies on fMRIPrep's normalisation.

## Differences from the COBRE pipeline

| | COBRE (`prepare.py`) | UCLA (`prepare_ucla.py`) |
| --- | --- | --- |
| Preprocessing | NIAK release on figshare 4197885 | fMRIPrep, run in May 2017 by the dataset authors |
| Sampling | MNI volumes smoothed and resampled to 6 mm, regions from volumetric Schaefer and Neuromorphometrics labels smoothed by 6 mm | fsaverage5 surface, no smoothing, regions from surface Schaefer labels |
| Regions | 116: 100 cortical, 14 deep, 2 cerebellar | 100 cortical in `ucla_ts.npz`. The 16 others only for the subset in `ucla_deep_ts.npz` |
| Frames | 150, TR 2 s | 152, TR 2 s |
| Slow drifts | NIAK `slow_drift` columns | six cosines built in the script, 0.01 Hz |
| Motion | six NIAK `motion` columns | six fMRIPrep parameters |
| Tissue signals | white matter and ventricles | white matter only, no CSF column exists |
| Scrubbing | NIAK `scrub` column (FD > 0.5 mm, 1 before, 2 after) | same rule, applied in the script to fMRIPrep FD |
| FD | NIAK's, from NIAK's motion estimates | fMRIPrep `FramewiseDisplacement`: Power et al. 2012, rotations on a 50 mm sphere, from fMRIPrep's motion estimates |
| `fd`, `fd_raw` | NIAK phenotype columns `FD Scrubbed` and `FD` | computed in the script from the FD column |
| Inclusion | group, DSM-IV code check, 60 kept frames | group, 60 kept frames. No DSM-IV codes are public |
| Storage | float16 | float32 |

The regression code is the same in both: intercept plus standardised columns, fitted on kept frames, then a
z-score over kept frames.

The two FD measures are close in definition but come from different motion estimates, so the 0.5 mm threshold
does not cut at exactly the same place in the two cohorts. Surface data are not smoothed, so UCLA regional series
are noisier at equal motion than the 6 mm COBRE ones, and partial-volume signal from white matter and CSF is
lower.

fMRIPrep version: I could not read it from the files. The subject report and the first 30 KB of the job log
(`ucla/meta/`) do not state it. The log is dated 2017-05-23, ran on ds000030_R1.0.3, applied slice-timing
correction and found no fieldmaps. From memory the F1000Research paper gives version 0.4.4. Check the paper
before citing that.

## Rerun

```sh
cd Schizophrenia-revised/data
python3 -I prepare_ucla.py cohort          # participants.tsv and S3 listing -> ucla/cohort.csv, about 1 minute
python3 -I prepare_ucla.py download 16     # 2.3 GB, resumes, 16 connections. Patients first, then controls alternating scanners
uv run --no-project --with nibabel,numpy,pandas python -I prepare_ucla.py build    # 4 processes, under a minute
uv run --no-project --with nibabel,numpy,pandas python -I prepare_ucla.py check    # quality control only

# optional, deep structures. 17 GB for everyone, so it takes a stop time (HH:MM UTC) and starts no file after it
python3 -I prepare_ucla.py download_mni 23:59
uv run --no-project --with nibabel,numpy,pandas python -I prepare_ucla.py build_deep
```

`download_mni` needs `ucla/atlas/tpl-MNI152NLin2009cAsym_res-02_seg-aseg_dseg.nii.gz` only at `build_deep` time.
Fetch it with curl from the TemplateFlow URL above. It goes through the included participants, a patient and
then a control from the same scanner, alternating scanners.

`download` skips files that already have the size S3 lists, retries failures with back-off and checks each
file's size. `build` processes whoever is complete on disk and lists the rest in `ucla/not_downloaded.txt`, so
it can run on a partial download. The downloads are untrusted data. Keep the script outside `ucla/raw` and run
Python with `-I`.

## Not done

- Deep structures for everyone. The MNI volumes are 17 GB for the 172 participants and the link gave 1 to 2 MB/s.
- The fMRIPrep version is not verified from the files.
- The licence comes from `dataset_description.json`. I did not open the OpenNeuro web page.
- No CSF or ventricle regressor, because the confound files have none.
- I did not compare the number of drift regressors with NIAK's `slow_drift` columns. The raw COBRE files are
  not in this checkout.
- Nothing was plotted.
