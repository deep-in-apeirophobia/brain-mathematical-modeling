# UCLA CNP (ds000030) parcellated resting-state series with thalamus

Built 2027-01-01 from the Bryant et al. Zenodo release. 166 people (118 Control, 48 Patient),
152 frames, 82 regions (68 cortical + 14 subcortical, thalamus included).

**Read this first:** a global grey-matter signal was regressed out of these series by the
authors (AROMA + 2P + GMR). That cannot be undone from this release.

## Files

| Path | Content |
|---|---|
| `ucla_zenodo/ucla_zenodo_ts.npz` | `ts` float32 (166, 152, 82) = subjects x frames x regions; `names` (82 region names, in order); `ids` (166 participant ids, same order as the csv). Load with `allow_pickle=False`. |
| `ucla_zenodo/ucla_zenodo_subjects.csv` | `id, group (Patient\|Control), age, sex, scanner, frames, fd, fd_source, fd_release, release_motion_exclusion` |
| `ucla_zenodo/ucla_zenodo_qc.json` | Quality-control numbers quoted below |
| `ucla_zenodo/prepare_ucla_zenodo.py` | Fetch and build script |
| `ucla_zenodo/raw/` | Downloads (data only, never executed). Ignored by git, as are the npz, the csv and the qc json. |

## Source and licence

- Zenodo record <https://zenodo.org/records/10431855>, DOI `10.5281/zenodo.10431855`
  (all-versions DOI `10.5281/zenodo.10431854`). Bryant, Aquino, Parkes, Fornito, Fulcher,
  "Data files to support 'Extracting interpretable signatures of whole-brain dynamics through
  systematic comparison'", published 2023-12-26. Licence: **CC BY 4.0** (the record's licence
  field; DataCite also lists ODC PDDL 1.0, which is the licence of the underlying ds000030).
- File: `fMRI_FeaturesDisorders_data.zip`, 1,592,712,405 bytes, md5 `4619b6939072bcff072b75376dd63958`,
  <https://zenodo.org/api/records/10431855/files/fMRI_FeaturesDisorders_data.zip/content>.
  Only these members were read, with HTTP range requests (about 42 MB in total):
  `input_data/UCLA_CNP_fMRI_TS.feather` (38.4 MB compressed, CRC checked),
  `input_data/UCLA_CNP_Brain_Region_Lookup.feather`, `input_data/UCLA_CNP_Brain_Region_info.csv`,
  `input_data/UCLA_CNP_sample_metadata.feather`, `movement_data/UCLA_CNP/UCLA_CNP_Mean_FD_Power.txt`.
  The archive's classification results were not downloaded.
- Paper: Bryant AG, Aquino K, Parkes L, Fornito A, Fulcher BD (2024), PLOS Comput Biol 20(12):
  e1012692, <https://doi.org/10.1371/journal.pcbi.1012692>.
  Code: <https://github.com/DynamicsAndNeuralSystems/fMRI_FeaturesDisorders>.
- Diagnosis, age, sex, scanner: <https://raw.githubusercontent.com/OpenNeuroDatasets/ds000030/1.0.0/participants.tsv>
  (`diagnosis`, `age`, `gender`, `ScannerSerialNumber`). SCHZ -> Patient, CONTROL -> Control; ADHD and BIPOLAR dropped.
- Motion (`fd`): mean of `FramewiseDisplacement` in each person's fMRIPrep confounds file,
  `https://s3.amazonaws.com/openneuro/ds000030/ds000030_R1.0.5/uncompressed/derivatives/fmriprep/sub-XXXXX/func/sub-XXXXX_task-rest_bold_confounds.tsv`.

## Parcellation

FreeSurfer `aparc+aseg`: 68 Desikan-Killiany cortical regions and 14 subcortical regions
(thalamus, caudate, putamen, pallidum, hippocampus, amygdala, accumbens, each side).
No cerebellum or brainstem. The thalamus is one region per side (no nuclei).
Order is the release's lookup table: 0-33 left cortex, 34-40 left subcortex, 41-74 right cortex,
75-81 right subcortex. Full list in `ucla_zenodo_qc.json` under `names`.

| Region | Left (0-based) | Right (0-based) |
|---|---|---|
| Thalamus (`Left-/Right-Thalamus-Proper`) | 34 | 75 |
| Precentral (`ctx-lh-/ctx-rh-precentral`) | 22 | 63 |
| Postcentral | 20 | 61 |
| Paracentral | 15 | 56 |

## Denoising applied by the authors

From the paper's methods and the file itself (`Noise_Proc` is `AROMA+2P+GMR` on every row):

- fMRIPrep v1.1.1, then ICA-AROMA.
- Then regression of mean white-matter and CSF signals (2P) **and the global grey-matter signal (GMR)**.
  So yes: a global (grey-matter) signal was regressed.
- Scrubbing: none described, and every person has all 152 frames, so no frames were removed.
- Temporal filtering: not stated in the paper. In the data, 38% of pooled power is above 0.1 Hz
  and 5% below 0.01 Hz, so there was no low-pass or band-pass filter. Whether a high-pass or
  detrend was applied I could not establish.
- TR 2 s, 152 frames (304 s). Values are in arbitrary units, demeaned per region, not z-scored
  (median regional SD 1.7).
- People excluded for motion: **not in this file.** The release holds all 260 participants.
  The paper excluded, at analysis time, anyone with mean FD above 0.55 mm by its own estimate
  (`fd_release`). In this subset that marks two controls, who are kept here and
  flagged in `release_motion_exclusion`. (One patient is also above 0.55 but is dropped below.) The ids are in `data/ucla/qc_with_ids/`, which is not in git.

## Who is in, who is out

- Release: 260 people (121 Control, 50 SCZ, 49 BP, 40 ADHD). `participants.tsv` has 130 CONTROL and 50 SCHZ.
- Nine CONTROL ids in `participants.tsv` are not in the release.
- Five people are all zeros in the release (the paper reports the same failure of the pipeline)
  and are dropped: three Control, two Patient.
- Kept: 166.

| Group | Scanner 35343 | Scanner 35426 | Total |
|---|---|---|---|
| Control | 96 | 22 | 118 |
| Patient | 24 | 24 | 48 |

Scanner and group are unbalanced: 81% of controls and 50% of patients are on scanner 35343.

## Motion

`fd` is the fMRIPrep mean framewise displacement (OpenNeuro derivatives R1.0.5); `fd_release` is the
authors' estimate (Power FD from their own realignment). They correlate at r = 0.95 across the
166 people, with `fd` about 1.45 times larger (median ratio). Pick one and use it throughout.

| Group | Scanner | n | mean `fd` | median `fd` | max `fd` |
|---|---|---|---|---|---|
| Control | 35343 | 96 | 0.169 | 0.115 | 1.052 |
| Control | 35426 | 22 | 0.121 | 0.105 | 0.404 |
| Patient | 35343 | 24 | 0.279 | 0.192 | 0.822 |
| Patient | 35426 | 24 | 0.206 | 0.195 | 0.449 |

Eight people (four controls, four patients) have `fd` above 0.55 mm.
Two, both controls, have `fd_release` above 0.55 mm. Nobody is removed for motion here.

## Sanity checks (pooled over everyone; no group contrasts)

- Shape (166, 152, 82), float32, 0 NaN, all finite, 0 constant regions.
- Lag-1 autocorrelation per person and region: median 0.34, 5th-95th percentile 0.03 to 0.64,
  range -0.23 to 0.84. Plausible for unfiltered BOLD at TR 2 s after ICA-AROMA and GMR;
  band-passed data would sit higher.
- Seven people have at least one region with SD above 10 (against a median of 1.7): five
  controls, two patients. They are kept and not otherwise examined.

## Freeze rule

No forecasting, connectivity, thalamic or group-difference quantity was computed or plotted on these
data. The script computes counts, frames, motion, autocorrelation and spectra pooled over everyone.

## Rerun

```bash
cd Schizophrenia-revised/data/ucla_zenodo
RUN="uv run --no-project --with requests,numpy,pandas,pyarrow python -I -B prepare_ucla_zenodo.py"
$RUN list       # zip directory (reads raw/zip_tail.bin if present, else the zip's last 4 MB)
$RUN fetch      # the members listed above into raw/, in resumable chunks
$RUN confounds  # participants.tsv and the fMRIPrep confounds files
$RUN build      # ucla_zenodo_ts.npz, ucla_zenodo_subjects.csv, ucla_zenodo_qc.json
```

Zenodo answered HTTP 500 to most requests on the day this was built, so `fetch` retries every
few seconds for up to 20 minutes per chunk. With `raw/` already filled, `build` alone takes about 15 s.
