# Schizophrenia revised: forecasting resting fMRI two seconds ahead

[Interactive report](report/index.html) · [English PDF](atrin-hojjat-schizophrenia-revised-en.pdf) · [Persian PDF](atrin-hojjat-schizophrenia-revised.pdf)

Other brain regions help predict a region's resting fMRI signal two seconds ahead, beyond that region's own
history. This project asks whether that gain is real network coupling, whether it holds on a cohort it was not
developed on, and whether it differs in schizophrenia for reasons other than data quality.

It was developed on COBRE (42 patients, 55 controls), frozen in [PLAN_FROZEN.md](PLAN_FROZEN.md), and then tested
once on UCLA CNP (43 patients, 119 controls). It revises the earlier report in `schizophrenia/` (another worktree,
not on main); the three baseline scripts it started from are copied in `baseline/`.

## What was found

[FINDINGS.md](FINDINGS.md) is the single source for every statement in the reports. In short:

- **The gain replicates.** Models fitted on COBRE alone forecast 154 of 162 UCLA people better with all regions
  than with own history (ΔR² +.0408, 95% interval [.0365, .0455]). With an own-history baseline trained on other UCLA
  participants, the gain fell to +.0157 [.0103, .0211] in a post hoc check.
- **It is not evidence of directed coupling.** Most of the gain is the same forwards and backwards in time, which
  shared slow signals with independent noise also produce. The rest is one lead-lag pattern that is the same in
  both cohorts (r = .81 over 4,950 region pairs), and blood-flow delays can produce that as well as neurons can.
- **"A simpler model is as good" did not replicate.** On COBRE a pooled model beat the free one; on UCLA the free
  model is better, and the pre-stated drop rule is met in the transfer test.
- **Patients are less forecastable in both cohorts**, also after adjusting for motion, kept frames and scanner.
  Medication cannot be separated from diagnosis. Whether patients gain more from other regions is unresolved: no
  difference for the pooled model, and for the free model it depends on the scanner.
- **No mechanistic account is supported.** The structural connectome helps the forecast by very little beyond
  distance. A dynamic mean field model forecasts worse than own history. Extra measurement noise reproduces the
  patient difference in forecastability better than any parameter change in that model. Run on COBRE only.
- **The thalamic "state" is dropped.** It is ordinary thalamus-sensorimotor connectivity, and that connectivity
  difference did not replicate on UCLA.

An independent adversarial review of the findings is in [REVIEW_FINDINGS.md](REVIEW_FINDINGS.md). Its corrections
are in FINDINGS.md, and the checks it asked for are in `supplement.py` (post hoc, marked so everywhere).

Nothing here is a diagnostic tool or clinical advice.

## Layout

| Path | What |
| --- | --- |
| `core.py` | data loading, frame windows, the forecasting models (equations in its docstring), cross-validation, statistics |
| `controls.py` | the simple explanations of the gain, on one cohort: `./py controls.py cobre`, `cobre100`, `ucla` |
| `replicate.py` | UCLA: transfer from COBRE, within-cohort fit, lead-lag pattern across cohorts |
| `supplement.py` | post hoc checks asked for by the review (within-scanner tests, harder baseline, medication counts) |
| `mechanistic.py`, `wholebrain.py` | connectome-constrained linear models and the dynamic mean field model; [MECHANISTIC.md](MECHANISTIC.md) |
| `thalamus.py`, `thalamus_ucla.py` | the signed thalamus-sensorimotor contrast; [THALAMUS.md](THALAMUS.md) |
| `PLAN_FROZEN.md` | the plan for UCLA with claims, baselines, drop rules and code hashes, saved before the first UCLA run |
| `results/` | one JSON per analysis (group-level aggregates only) and the run logs |
| `figures/` | figures written by the scripts |
| `tests/` | 64 tests on synthetic data: `./py -m pytest tests -q` |
| `report/` | `build_report.py` and `template.html` build the interactive HTML report from `results/` |
| `sections-en/`, `sections-fa/`, `*.tex`, `macros.tex`, `references.bib`, `tools/`, `fonts/` | the English and Persian LaTeX reports; see [LATEX.md](LATEX.md) |
| `data/` | derived inputs and the scripts that build them; see [data/README.md](data/README.md) |
| `REFERENCES.md` | every external source, each checked against its DOI record |

## Run it

`./py` runs Python with a pinned scientific stack through `uv`, without installing anything into the repository.
BLAS threads default to 2.

```sh
cd Schizophrenia-revised
./py -m pytest tests -q                  # 64 tests, about 15 s
./py controls.py cobre                   # simple explanations on COBRE, 114 regions (about 4 min)
./py controls.py cobre100                # the same on cortex only: the anchor for UCLA
./py replicate.py                        # UCLA: transfer, within-cohort, lead-lag pattern (about 6 min)
./py supplement.py                       # post hoc checks (about 20 s)
./py thalamus.py; ./py thalamus_ucla.py  # thalamus-sensorimotor contrast, both cohorts
./py mechanistic.py                      # connectome and mean field models (about 9 min on 3 processes)
./py mechanistic.py --cortex
./py report/build_report.py              # report/index.html from results/
./py tools/make_macros.py                # macros.tex for the LaTeX reports
./py tools/make_macros_results.py        # macros-results.tex for the results sections
./py tools/make_figures.py               # shared figures for both editions
latexmk atrin-hojjat-schizophrenia-revised-en.tex   # English PDF
latexmk atrin-hojjat-schizophrenia-revised.tex      # Persian PDF (XeLaTeX, xepersian)
```

To package the HTML and both PDF links together, run `./py report/build_report.py --publish "$output_dir" en fa` with a fresh output directory. The report builders use the aggregate results and group atlas.

The cohort analyses need the participant-level files in `data/`, which are not in git. [data/README.md](data/README.md)
says how to rebuild them from the public sources.

## Hand-set, fitted, simulated, real

| | |
| --- | --- |
| Hand-set, never tuned on an outcome | two lags; horizon of one frame (2 s; 4 s as secondary); ridge .05 for the fixed all-region model and .1 for the direction-of-time fits; 40 mm radius; candidate grids (ridge .005 to .5, ranks 1 to 40, orders 1 to 6; six candidates and four inner folds per tuned family); five outer folds of people; at least 20 held-out windows per scored person; tie margin .005; scrubbing at 0.5 mm; at least 60 kept frames; thalamic opposition threshold 0.5 SD. The mean field model's biophysical constants are in `wholebrain.py` and MECHANISTIC.md section 5 |
| Fitted on training people only | all regression coefficients, principal components, pooled weights, every tuned ridge, rank and order; the 8 mean field parameters, fitted to training covariances and never to the forecast |
| Real data | every forecast score, group test and connectivity measure |
| Simulation | the mean field model's internal quantities (what its gain is made of, the one-parameter patient changes), the surrogates in `thalamus.py`, the look-ahead check in `supplement.py`, and the synthetic data in the tests |

## Data and licences

| Data | Source | Licence |
| --- | --- | --- |
| COBRE, NIAK-preprocessed | [figshare 4197885](https://doi.org/10.6084/m9.figshare.4197885.v1) | CC BY-NC |
| UCLA CNP, fMRIPrep derivatives | [OpenNeuro ds000030](https://openneuro.org/datasets/ds000030) | CC0 |
| UCLA CNP regional series with the thalamus | [Zenodo 10431855](https://doi.org/10.5281/zenodo.10431855) | CC BY 4.0 |
| HCP group connectome, parcellations | [ENIGMA Toolbox](https://doi.org/10.1038/s41592-021-01186-4) | BSD 3-Clause |

Participant-level records (time series, subject tables, per-person scores, the UCLA medication table) stay out of
git through `.gitignore` and are not in any published file. Result files hold group-level aggregates only.

## Limits

A two-second forecast of the blood-oxygen signal mixes neural activity, haemodynamic delay, head motion and
arousal. Medication, vascular differences and sleepiness may differ between patients and controls and did not
enter the models; in UCLA 39 of 43 patients and no control have a named medication. Confound regression used each
whole scan, so R2 is not real-time forecast skill. UCLA differs from COBRE in pipeline, sampling and coverage
(cortex only), and its thalamus data come from a release with global signal regression and no scrubbing. The
mechanistic models were not run on UCLA. The freeze rests on file times, because the folder was not in git when
the plan was saved. FINDINGS.md section 5 and its list of deviations from the plan have the rest.

## Compute

Everything ran on one laptop. No cloud machine was created: the DigitalOcean context for the Cactus team returned
401, so the UCLA surface files (2.3 GB) were downloaded locally and the 100 MB volumes were fetched for 18 people
only (`data/README_ucla.md`).
