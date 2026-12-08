# Model and simulation implementation handoff

The implementation and checks are complete. The final full simulation run took 7.9 seconds with the requested Nix environment. Both English fragments compiled in an isolated XeLaTeX/Biber harness. No file in `../adhd/` was changed.

## Files

- `simulations/model.py`
- `simulations/sim1_ratchet.py`
- `simulations/sim2_mood.py`
- `simulations/sim3_avoidance.py`
- `simulations/model_schematic.py`
- `simulations/run_all.py`
- `simulations/check_model.py`
- `simulations/README.md`
- `simulations/style.py`
- `sections-en/04-model.tex`
- `sections-en/05-sims.tex`
- `bib/model.bib`
- `notes/simulation_figures.html`

Generated figures, each as PDF and PNG:
- `figures/sim/model_schematic.pdf` and `.png`
- `figures/sim/sim1_ratchet.pdf` and `.png`
- `figures/sim/sim2_mood.pdf` and `.png`
- `figures/sim/sim3_avoidance.pdf` and `.png`
- `figures/sim/sim3_cohort.pdf` and `.png`

Saved results: `simulations/results/sim1_ratchet.json`, `sim2_mood.json`, `sim3_avoidance.json`, `model_schematic.json`, `validation.json`, `macro_values.json`, and `macros.tex`.

## Findings and limits

- The ideal success fractions are 0.50 at tau = 0.50 and 0.19 at tau = 0.90. Fixed learning rates fluctuate around the zero-drift expectile; analytic p and M are small-gain formulas. Location/scale invariance is exact with matched initial conditions.
- A skill jump at task 301 raises the first 20-task success averages from 0.50 to 0.80 and from 0.19 to 0.54. The late averages return to 0.50 and 0.19.
- Avoidance freezes both the standard and success estimate. With the strict gate, reducing tau alone cannot resume attempts. The flexible-standards and unchanged curves therefore coincide. Reducing lambda permits attempts and raises mean mood from −0.80 to 0.11 in the illustration. This is a structural result, not evidence against CBT or a comparison of therapies.
- Avoided tasks contribute −c to mood. This is an explicit bookkeeping assumption where the spec leaves the outcome unspecified. It caps low mood when somebody stops completely.
- The cohort uses independent latent tau and lambda, noisy questionnaire proxies, and no fitted parameters. Low mood and task avoidance are proxies rather than diagnoses or questionnaire scales.
- Synthetic strivings/low-mood r = 0.27 and concerns/low-mood r = 0.76. Limburg 2017 reports depressive-symptom r = 0.11 and 0.39. Synthetic effects are too large, especially concerns.
- Synthetic strivings/avoidance r = 0.24 and concerns/avoidance r = 0.71. Sirois 2017 reports strivings/procrastination r = −0.22 and concerns/procrastination r = 0.23. Strivings has the wrong sign; concerns is too strong. Sensitivity costs 0.60 and 1.20 preserve the positive strivings/avoidance sign.
- Partial correlations remove the other questionnaire proxy from predictor and outcome. They must not be called the same estimand as published semi-partial correlations, adjusted regression beta, or longitudinal beta.
- Smith 2016 baseline personal-standards r is 0.21, self-criticism r is 0.34. The prospective personal-standards beta is 0.10 and socially-prescribed beta is 0.13, controlling baseline depression and neuroticism.

## Bibliography keys

- Added by fetching DOI BibTeX: `gaudreau2010testing` in `bib/model.bib`, DOI https://doi.org/10.1016/j.paid.2009.11.031.
- Reused from `bib/general.bib`: `shafran2002clinical`, `smith2016are`, `sirois2017a`, `limburg2017the`.
- Reused from `bib/brain.bib`: `dabney2020distributional`.
- Reused from `bib/lead.bib`: `galloway2022efficacy`.

Limburg estimates verified in the author-uploaded manuscript, Table 2, corresponding to published Table 3: [full text](https://www.researchgate.net/publication/311939754_The_Relationship_Between_Perfectionism_and_Psychopathology_A_Meta-Analysis_Perfectionism_and_Psychopathology). Sirois values verified in the [publisher abstract](https://doi.org/10.1002/per.2098). Smith values checked in [Table 3 of the manuscript](https://ray.yorksj.ac.uk/id/eprint/2926/1/Smith.Sherry.Rnic.Saklofske.Enns.Gralnic.2016%20%283%29.pdf) and against `notes/effect_sizes.md`.

## Generated macros

All 75 macros are defined in `simulations/results/macros.tex`. Published values have `Published` or `Smith` in the name and are not simulation estimates.

| Macro | Value |
| --- | ---: |
| `\SimBalancedTau` | 0.50 |
| `\SimBalancedP` | 0.50 |
| `\SimBalancedExpectile` | 0.00 |
| `\SimBalancedPre` | 0.50 |
| `\SimBalancedBoost` | 0.80 |
| `\SimBalancedLate` | 0.50 |
| `\SimPerfectionistTau` | 0.90 |
| `\SimPerfectionistP` | 0.19 |
| `\SimPerfectionistExpectile` | 0.86 |
| `\SimPerfectionistPre` | 0.19 |
| `\SimPerfectionistBoost` | 0.54 |
| `\SimPerfectionistLate` | 0.19 |
| `\SimJumpTask` | 301 |
| `\SimTasks` | 1400 |
| `\SimTrajectoryPeople` | 1200 |
| `\SimCohortN` | 2000 |
| `\SimCohortTasks` | 800 |
| `\SimPriorTasks` | 40 |
| `\SimInterventionTask` | 100 |
| `\SimFreezeTask` | 79 |
| `\SimSkillJump` | 1.50 |
| `\SimBaseMu` | 0.00 |
| `\SimBaseSigma` | 1.00 |
| `\SimBoostWindow` | 20 |
| `\SimLateWindow` | 300 |
| `\SimStationaryTasks` | 6000 |
| `\SimTrajectoryGain` | 0.12 |
| `\SimSweepGain` | 0.02 |
| `\SimAvoidGain` | 0.04 |
| `\SimMoodEta` | 0.03 |
| `\SimCost` | 0.80 |
| `\SimScaleError` | 0.001 |
| `\SimScaleCombos` | 3 |
| `\SimSweepTasks` | 12000 |
| `\SimSweepBurn` | 3000 |
| `\SimSweepPeople` | 128 |
| `\SimQuestionnaireNoise` | 0.50 |
| `\SimCohortMeanAvoid` | 0.46 |
| `\SimScoreOverlap` | 0.00 |
| `\SimStuckP` | 0.20 |
| `\SimStuckLambda` | 2.00 |
| `\SimCompassionLambda` | 0.10 |
| `\SimFlexibleTau` | 0.50 |
| `\SimAvoidSweepTasks` | 600 |
| `\SimAvoidSweepReps` | 96 |
| `\SimCohortTauLo` | 0.50 |
| `\SimCohortTauHi` | 0.95 |
| `\SimCohortLambdaLo` | 0.10 |
| `\SimCohortLambdaHi` | 3.00 |
| `\SimBalancedAvoidThreshold` | 2.60 |
| `\SimPerfectionistAvoidThreshold` | 1.23 |
| `\SimNoChangeMood` | −0.80 |
| `\SimNoChangeAttempt` | 0.00 |
| `\SimFlexibleMood` | −0.80 |
| `\SimFlexibleAttempt` | 0.00 |
| `\SimCompassionMood` | 0.11 |
| `\SimCompassionAttempt` | 1.00 |
| `\SimStrivingsMoodR` | 0.27 |
| `\SimStrivingsMoodPartial` | 0.41 |
| `\SimStrivingsAvoidR` | 0.24 |
| `\SimStrivingsAvoidPartial` | 0.35 |
| `\SimConcernsMoodR` | 0.76 |
| `\SimConcernsMoodPartial` | 0.79 |
| `\SimConcernsAvoidR` | 0.71 |
| `\SimConcernsAvoidPartial` | 0.73 |
| `\SimPublishedStrivingsAvoid` | −0.22 |
| `\SimPublishedConcernsAvoid` | 0.23 |
| `\SimPublishedStrivingsMood` | 0.11 |
| `\SimPublishedConcernsMood` | 0.39 |
| `\SimPublishedStrivingsBeta` | −0.08 |
| `\SimPublishedConcernsBeta` | 0.42 |
| `\SimSmithStandardsR` | 0.21 |
| `\SimSmithCriticismR` | 0.34 |
| `\SimSmithStandardsBeta` | 0.10 |
| `\SimSmithSocialBeta` | 0.13 |

## Validation

`cd simulations && nix-shell --run "python run_all.py && python check_model.py"` passed. The checks cover independent quadrature of the expectile balance, symmetry, success monotonicity, pathwise location/scale invariance, frozen avoidance, reopening the gate through lambda, the training transient, simulated/analytic agreement, citation keys, macro coverage and figure files.

The English sections compiled with XeLaTeX, Biber, then two XeLaTeX passes in `/tmp/perfectionism-model-check/`. This harness uses only the two new fragments and the shared bibliography files. The report lead can build the combined master in the usual way.

For integration: the figures use relative paths `sim/<name>.pdf`, consistent with the master graphic path `figures/`. The schematic label is `fig:model-schematic`; the simulation labels are `fig:sim1-ratchet`, `fig:sim2-mood`, `fig:sim3-avoidance`, and `fig:sim3-cohort`.
