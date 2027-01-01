# Frozen analysis plan for the second cohort (UCLA CNP)

Written 2027-01-01 20:00:06 UTC, after the COBRE analysis and **before any forecasting, connectivity, thalamic or
group-difference outcome was computed on UCLA CNP data**. Until this file existed, the UCLA data had only been
downloaded and parcellated by delegates who were told to report quality-control counts only (people, kept frames,
motion, by group and scanner).

Code frozen with this plan (SHA-256 at the time of writing, listed at the end): `core.py`, `controls.py`,
`replicate.py`, `thalamus.py`. `mechanistic.py` was still being written on COBRE by a delegate who has no
access to UCLA outcomes; it is run on UCLA unchanged once finished, and that is stated as such in the report.

## Cohorts

| | Developed on | Tested on |
| --- | --- | --- |
| Cohort | COBRE, 42 patients, 55 controls | UCLA CNP (OpenNeuro ds000030), schizophrenia and control groups |
| TR | 2 s | 2 s |
| Regions | 100 Schaefer parcels (+14 deep structures) | the same 100 Schaefer parcels, sampled on the fsaverage5 surface |
| Inclusion | diagnosis, at least 60 kept frames | the same rule |
| Cleaning | drift, 6 motion parameters, white matter, ventricles; scrubbing at FD > 0.5 mm | matched as closely as the fMRIPrep confounds allow (`data/README_ucla.md`) |

Scanner use differs between the UCLA groups, so every group comparison there includes scanner as a covariate and
is repeated inside each scanner that has at least 8 people per group.

## What is run, unchanged

1. `./py replicate.py`:
   - **transfer**: AR(2), VAR(2) with ridge .05, tuned VAR(2), global-signal model, 20 shared components and the
     tuned pooled (separable) model are fitted on all 97 COBRE people (100 cortical regions) and scored on every
     UCLA person with at least 20 windows. No coefficient, penalty or rank is refitted on UCLA.
   - **within**: `controls.run` on UCLA alone: 5 folds of people stratified by diagnosis, seed 0; the same
     model list, grids (six candidates per tuned family, four inner folds), 40 mm radius and .005 tie margin.
   - **pattern**: correlation between the COBRE lead-lag matrix (`results/leadlag_cobre100.npy`) and the UCLA one
     over the 4,950 region pairs, with a null that permutes region labels (5,000 permutations).
2. `thalamus.run` with the definition in `THALAMUS.md`, on a UCLA release that contains the thalamus.
3. `mechanistic.run` on the 100 cortical regions.

## Claims, baselines and the result that makes us drop each

All intervals are 95% bootstrap intervals over people (10,000 resamples). "Wins" counts people.

| # | Claim (COBRE value) | Baseline it must beat | Test on unseen people | Dropped if |
| --- | --- | --- | --- | --- |
| H1 **primary** | Other regions improve the 2 s forecast: VAR(2) minus AR(2) = +.0295 [.0241, .0350] on cortex | AR(2) | transfer COBRE to UCLA | the interval of the paired gain includes 0 in the transfer test. Also reported: within-UCLA folds and each scanner |
| H2 | The global signal is not the explanation: it gives 15% of the gain; the gain survives global signal regression | AR(2) plus global signal | within UCLA | the global-signal model reaches half or more of the tuned VAR gain, or the gain after regression has an interval including 0 |
| H3 | A simpler model is as good: the pooled (separable) model and 20 shared components tie or beat the tuned VAR | tuned VAR(2) | transfer and within UCLA | tuned VAR beats both simpler models by more than .005 (lower interval bound above .005). Then the unconstrained model is needed |
| H4 | The gain is beyond own history of matched length: 20 shared components add +.028 to AR(6) | AR(6) | within UCLA | the interval includes 0 |
| H5 | The gain is not spatial blur: regions farther than 40 mm carry it (+.028) | AR(2) | within UCLA | the far-only gain has an interval including 0 |
| H6 | Part of the gain needs the direction of time: forward fit minus direction-blind fit = +.0103 [.0077, .0130] on cortex (+.0095 with the deep structures); and who leads whom is a stable pattern (split-half r = .88 on cortex) | the direction-blind (symmetric) fit | transfer and within UCLA; pattern correlation across cohorts | forward minus symmetric has an interval including 0, or the cross-cohort pattern correlation is not above its permutation null (p >= .05). A correlation below .3 is reported as weak replication |
| H7a | Patients are less forecastable (AR(2) R2, d = -0.7), and about 40% of that difference goes with motion and kept frames | zero difference after adjustment | UCLA, adjusted for age, sex, FD, kept frames and scanner | called "beyond data quality" only if the adjusted difference has permutation p < .05 and the same sign inside each scanner with at least 8 people per group. Otherwise reported as not separable from data quality |
| H7b | The gain from other regions does not differ between groups (d = +0.04) | none (a null result) | UCLA, adjusted as above | reported as "not replicated" if UCLA shows an adjusted difference with p < .05 |
| H8 | Thalamus: patients have a more positive thalamus-sensorimotor correlation; nothing state-like beyond it | Gaussian and phase-randomised surrogates | `thalamus.run` on UCLA within scanner | rules (i) to (iii) in `THALAMUS.md`; rule (i) is already triggered on COBRE |
| H9 | Mechanistic models | AR(2), permuted connectome | `mechanistic.run` on UCLA cortex | see `MECHANISTIC.md` |

H1 in the transfer test is the single primary outcome. Everything else is secondary and is reported whatever
its result, without correction for multiple tests.

## Fixed in advance

- Forecast horizon 1 frame (2 s); 4 s is reported as secondary. Two lags. Ridge .05 for the fixed VAR and .1 for the
  lead-lag fits. Candidate grids: ridge {.005, .02, .05, .1, .2, .5}; ranks {1, 3, 5, 10, 20, 40}; orders 1 to 6.
- People with fewer than 20 held-out windows are not scored.
- No exclusion by the "ghost" flag. No outlier removal. No new covariates.
- Known differences that can lower UCLA numbers without falsifying a claim, stated now: surface sampling without
  6 mm smoothing, a different preprocessing pipeline (fMRIPrep against NIAK), cortex only.
- Any deviation from this plan is listed in the report under "Deviations from the frozen plan".

## Code hashes at freeze

```
81893f70bc902cd29ef17f7c31be87bf2b600d5ba1392c435823150f111eb6b1  core.py
fe1bef19eb22e76ae6c9a5ded3705168d954e6fbbff4d42e77fcb11f430fee68  controls.py
2fac42fd96c265cb4274f7d4547fd3e041271f6fb1231a09f126bda4ae10c8b9  replicate.py
58db6267985292107e3ded5e0a87e5f181b837107cee4c6779523577a4b894a5  thalamus.py
```
