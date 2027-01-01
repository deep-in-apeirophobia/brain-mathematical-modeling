# Data for the ADHD brain-network simulator

Task-activation data from the UCLA Consortium for Neuropsychiatric Phenomics (CNP) study, parcellated into
the simulator's 128 regions. Everything per participant is under `private/` (git-ignored). Files in this
folder itself hold group-level summaries, the atlas and task timing only.

## Source and licence

| what | source | licence |
|---|---|---|
| CNP participants, events, first-level task maps | OpenNeuro ds000030, release 1.0.5 on `s3.amazonaws.com/openneuro/ds000030/ds000030_R1.0.5/uncompressed/`; `participants.tsv` and `events.tsv` from the GitHub mirror `OpenNeuroDatasets/ds000030` tag 1.0.0. Data descriptor: Poldrack et al. 2016, Sci Data 3:160110. | **CC0** (`"License": "CC0"` in the dataset's `dataset_description.json`, read 2027-01-01) |
| Preprocessed derivatives (fMRIPrep + FSL FEAT first level, MRIQC) | `derivatives/task/`, `derivatives/mriqc/` of the same release. Gorgolewski et al. 2017, F1000Research 6:1262, doi:10.12688/f1000research.11964.2 | CC0, part of the same dataset |
| Cortex, regions 1-100 | Schaefer 2018, 100 parcels, 7 networks, `tpl-MNI152NLin2009cAsym_res-02_atlas-Schaefer2018_desc-100Parcels7Networks_dseg.nii.gz` from TemplateFlow. Schaefer et al. 2018, Cereb Cortex 28:3095. | MIT (CBIG repository licence) |
| Subcortex, regions 101-114 | Harvard-Oxford subcortical, 25 % threshold, `tpl-MNI152NLin6Asym_res-02_atlas-HOSPA_desc-th25_dseg.nii.gz` from TemplateFlow | FSL atlas licence: free for non-commercial use; see the FSL licence before redistributing |
| Cerebellum, regions 115-128 | Buckner et al. 2011 7-network cerebellar atlas, `Buckner_2011/atl-Buckner7_space-MNI_dseg.nii` from `DiedrichsenLab/cerebellar_atlases`. Buckner et al. 2011, J Neurophysiol 106:2322. | The repository's `atlas_description.json` says "See LICENSE file", and no LICENSE file is served at the repository root (404 on 2027-01-01). Treat as unlicensed: cite, and ask before redistributing the volume. |

The derived label volume (`atlas.npz`) stays local and is ignored by git. Rebuild it with step 04 before scoring.
The precomputed HCP group tractography and resting connectivity in `connectome.npz` come from the
[ENIGMA Toolbox](https://github.com/MICA-MNI/ENIGMA) via the repository’s schizophrenia project.
The cortical geometry in `surface.npz` uses FreeSurfer fsaverage5 via [Nilearn](https://nilearn.github.io/),
with parcel labels from the same toolbox. The interactive page uses rasterised views of this surface.

## Files

| file | content |
|---|---|
| `atlas.npz`, `atlas_labels.csv` | `labels` int16 volume (65 x 77 x 49, 3 x 3 x 4 mm, the grid of the cope maps, MNI152NLin2009cAsym), `affine`, `regions`, `network`, `group` (cortex/subcortex/cerebellum), `hemisphere`, `n_voxels`, `centroid_mm`, `small` (fewer than 8 voxels) |
| `contrasts.json` | `chosen` `{task: {cope: name}}`, `main` `{task: cope}`, `all` (every contrast name of each task) |
| `group_maps.npz` | per contrast x region, for CONTROL and ADHD: `{group}_mean`, `_sd`, `_n`, `_t` (one-sample), plus `welch_t_adhd_minus_control` and `welch_df`. The same with prefix `psc_` in percent signal change. No participant-level values; statistics with n < 5 are NaN. |
| `events/{task}.tsv`, `events/README.md` | design-only task timing, TR and volumes |
| `private/subjects.csv` | participant_id, diagnosis, age, gender, FEAT output per task, parcellated per task, mean framewise displacement per task (MRIQC) |
| `private/cnp_betas.npz` | `beta` [participant, contrast, region] raw FEAT cope, `psc` percent signal change, `coverage`, `participants`, `diagnosis`, `age`, `gender`, `contrast_task`, `contrast_name`, `contrast_cope`, `contrast_is_main`, `regions`, `network` |
| `private/behaviour_qc.csv` | per participant and task: trials, missed responses, longest run of misses, accuracy |
| `private/raw/` | downloaded files (untrusted; read with `python -I`) |

## Method notes

- **Atlas.** Nearest-neighbour resampling onto the cope grid. Cortex wins over subcortex, and cerebellum fills
  only voxels that are still empty. The Schaefer label order is asserted equal to `names[:100]` of
  `connectome.npz`, the subcortical order equal to `names[100:114]`. `connectome.npz` has 116 names
  (its last two are whole-hemisphere cerebellum), so regions 115-128 have no counterpart there yet.
  The Harvard-Oxford and Buckner atlases are in FSL MNI152 (NLin6) space, the cope maps in
  MNI152NLin2009cAsym; the two differ by about 1-2 mm, which is below the 3 x 3 x 4 mm voxel size.
  Cerebellar network identity was checked against the atlas lookup table: `Network1..7` carry the Yeo
  7-network colours (purple Vis, blue SomMot, green DorsAttn, violet SalVentAttn, cream Limbic, orange
  Cont, red Default). Left is x < 0.
- **Parcellation.** Mean cope over the region's voxels that are inside the participant's FEAT `mask.nii.gz`
  and non-zero. Coverage is the fraction of the region's voxels used; below 50 % the value is NaN.
- **Units.** FEAT was run on fMRIPrep output with `filtering_yn 0`, so there is no grand-mean scaling and
  `beta` is in scanner intensity units, which differ between participants. `psc` follows FSL featquery:
  100 x cope x PPheight / mean_func, with PPheight from each run's `design.con` and the region mean of
  `mean_func.nii.gz`. For difference contrasts PPheight is FEAT's effective-regressor height, as in featquery.
- **Contrast names** were compared with `contrasts.json` for every downloaded `design.con`.

## Rebuild

From this folder, in order (needs `curl`, `uv`; about 700 MB of downloads, 8 connections, resume-safe):

```sh
python3 -I pipeline/00_fetch_static.py     # participants, MRIQC table, atlases, one cope map (the grid)
python3 -I pipeline/01_list.py             # which participants have which FEAT task output
python3 -I pipeline/02_contrasts.py        # contrasts.json
python3 -I pipeline/03_download.py main    # one task-versus-baseline cope per task + masks
python3 -I pipeline/03_download.py rest    # remaining chosen copes, design.con, mean_func
PY="uv run --no-project --with nibabel --with numpy --with scipy python -I"
$PY pipeline/04_atlas.py                   # atlas.npz, atlas_labels.csv
$PY pipeline/05_parcellate.py              # private/cnp_betas.npz, private/subjects.csv
$PY pipeline/06_group.py                   # group_maps.npz
python3 -I pipeline/07_events.py           # events/*.tsv, private/behaviour_qc.csv
```

## What ended up in the arrays (built 2027-01-01)

173 participants are listed (130 CONTROL, 43 ADHD). A participant is in a task only if the release has FEAT
output for it. The chosen contrasts of one task all have the same participants (18 contrasts in total).

| task | chosen contrasts (cope) | CONTROL | ADHD | `psc` available |
|---|---|---|---|---|
| stopsignal | Go (1), StopSuccess (5), StopUnsuccess (7), StopSuccess-Go (12) | 119 | 39 | yes |
| taskswitch | ALL (1), SWITCH-NOSWITCH (39) | 119 | 39 | yes |
| scap | All (1), Load1 (5), Load3 (7), Load5 (9), Load7 (11), LinearUp_load (19) | 116 | 36 | yes |
| bart | Accept (1), Control (7), Explode (9) | 123 | 41 | no (mean_func not downloaded) |
| pamret | All (1), Control (25), All-Control (49) | 74 | 32 | no (mean_func not downloaded) |

Known gaps and caveats:

- Six participants (3 CONTROL, 3 ADHD) have a `pamret.feat` folder on S3 without `stats/`, `mask` or
  `design.con`; they are NaN for pamret. There is no `pamenc` first-level output in the release.
- Contrast names in all 738 downloaded `design.con` files equal `contrasts.json`.
- Temporal-pole parcels lose signal: `7Networks_LH_Limbic_TempPole_1`, `_2` and `7Networks_RH_Limbic_TempPole_1`
  are below 50 % coverage (NaN) in 38 %, 15 % and 41 % of maps.
- `Lcereb_Vis` has 4 voxels and `Rcereb_Vis` 14 on this grid; `Lcereb_Vis` is flagged `small`.
- Mean framewise displacement: the MRIQC group table covers only part of the sample (for example 114 of the
  158 stopsignal participants); the rest is empty in `subjects.csv`.
- Visual cortex is *negative* for stopsignal Go and bart Accept against the implicit baseline in both groups
  (voxelwise too, so it is not an atlas problem); the left hand area (`7Networks_LH_SomMot_5`) and the right
  cerebellum are strongly positive in every task, as expected for right-hand button presses.
- Behaviour (group level, from `events.tsv`): in scap, the 42 ADHD participants miss 138 of 2016 trials, and
  four of them account for 94; one run starts with 20 consecutive misses. In stopsignal one CONTROL run has
  no response on any of the 96 go trials. See `private/behaviour_qc.csv` before fitting.
