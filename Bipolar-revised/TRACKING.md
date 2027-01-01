# Tracking and forecasting on unseen simulated courses

This is a synthetic control for `bpd/simulations/sim6_tracking.py`. Every scan, label and rating comes from the original Model B. The results say what a tracker can recover if Model B is true and its parameters are known to hold for everyone. They say nothing about accuracy in patients.

## Findings

1. **The HMM tracks the current state on unseen courses.** I refitted it on 24 training courses. Its session majority agrees with 80.9% of labels on 40 test courses (95% interval 80.0 to 81.9). Carrying the previous visit's true label forward gives 82.6%.
2. **Plain functional connectivity (FC) does better than the HMM.** Logistic regression on whole-session correlations reaches 86.4% with the same six edges, and 90.5% with all 28.
3. **A scan adds little to three-day state accuracy once the label history is known.** History alone scores 84.5%. History plus six-edge FC scores 86.0%, a gain of 1.5 points (1.0 to 1.9). The HMM used alone as a forecast scores 72.4%.
4. **The original style of HMM alert is mostly false alarms.** The rule is "at least half the windows are in the matching state". From euthymia, 1,162 of 1,613 alerts were false. That is 2.6 false alerts per 30 at-risk days.
5. **Scans do help onset prediction here.** With thresholds set for about one false alert per 30 at-risk days, history catches 37% of onsets and history plus six-edge FC catches 63%. About 44% of that model's alerts are still false.

## Was the HMM rerun?

Yes, twice.

- **Original course.** I repeated the original analysis on seed 4 with its own HMM code. It reproduces the saved 73.36% and all 244 session predictions. That figure is in-sample: the same course supplied the scans, the state names and the score. I then applied this fitted HMM, unchanged, to the test courses. It scores 76.8%.
- **New training set.** I refitted the HMM on 5,856 training scans with the original initialisation, 10 restarts and stopping rule. Training labels alone name the states. Four more fits on training folds set the alert thresholds.

The out-of-course score is higher than the original in-sample score. Courses differ: the refitted HMM ranges from 75.3% to 87.2% across test courses, so seed 4 was a hard course. One course is too few to judge this method.

## Current state

9,720 visits on 40 test courses. "History" means true labels up to the previous visit.

| Predictor | Accuracy, % (95% interval) | Balanced accuracy, % |
|---|---|---|
| Most common training label | 46.6 (44.6 to 48.7) | 33.3 |
| Previous true label | 82.6 (82.0 to 83.3) | 80.4 |
| History | 84.5 (83.9 to 85.1) | 81.1 |
| Original HMM, unchanged | 76.8 (75.8 to 77.7) | 81.8 |
| Refitted HMM, session majority | 80.9 (80.0 to 81.9) | 84.6 |
| Whole-session FC, 6 edges | 86.4 (85.7 to 87.1) | 87.5 |
| Whole-session FC, 28 edges | 90.5 (89.8 to 91.1) | 90.8 |
| History + 6-edge FC | 91.7 (91.2 to 92.1) | 92.0 |

The HMM's weak point is euthymia. It calls 1,190 of 4,528 euthymic visits depressed.

## State three days later

9,680 visits. "History" now includes the current true label.

| Predictor | Accuracy, % (95% interval) | Log loss |
|---|---|---|
| Current true label carried forward | 82.6 (82.0 to 83.3) | n/a |
| History | 84.5 (83.9 to 85.1) | 0.398 |
| Refitted HMM majority carried forward | 72.4 (71.1 to 73.5) | n/a |
| 6-edge FC | 76.1 (75.2 to 76.9) | 0.547 |
| 28-edge FC | 79.7 (78.8 to 80.5) | 0.457 |
| Noisy mood rating, two visits | 75.8 (74.8 to 76.8) | 0.541 |
| History + 6-edge FC | 86.0 (85.3 to 86.6) | 0.353 |
| History + HMM shares | 86.3 (85.6 to 86.9) | 0.371 |
| History + noisy rating | 85.7 (85.1 to 86.3) | 0.364 |
| Exact hidden slow state (unattainable) | 97.6 (97.3 to 97.9) | 0.060 |

The last row simulates Model B forward from the exact hidden variables. It shows that the simulated disorder is nearly deterministic over three days, which makes forecasting easier than it should be in people.

## Onset among at-risk visits

At risk means the true current label is euthymic: 4,511 visits, 840 onsets (449 manic, 391 depressive). Onset means the label at the next visit is manic or depressed. Only 5 of 845 entries were over before the next visit.

The original style of alert, with the refitted HMM:

| Alert | Alerts | True | False | Precision, % | Recall, % | False per 30 at-risk days |
|---|---|---|---|---|---|---|
| Mania | 332 | 82 | 250 | 24.7 | 18.3 | 0.55 |
| Depression | 1,281 | 324 | 957 | 25.3 | 82.9 | 2.12 |
| Either | 1,613 | 451 | 1,162 | 28.0 | 53.7 | 2.58 |

"Either" scores any onset, so 45 alerts that named the wrong pole count as true there.

- **Depression alerts often look backward.** 53% of the false ones fall at visits recorded within six days of leaving a depression. Those visits are 22% of the at-risk total.
- **Mania alerts carry no longer-range warning.** 28% are followed by a manic visit within 12 days. The rate over all at-risk visits is 31%.

Logistic models for any onset. Training folds set each threshold to allow at most one false alert per 30 at-risk days, so test rates can land slightly above it:

| Predictor | AUROC | Brier skill | Precision, % | Recall, % | False per 30 at-risk days |
|---|---|---|---|---|---|
| History | 0.756 | 0.126 | 46.1 | 36.9 | 0.80 |
| 6-edge FC | 0.702 | 0.063 | 36.9 | 32.7 | 1.04 |
| HMM shares | 0.638 | 0.043 | 35.3 | 29.4 | 1.00 |
| History + 6-edge FC | 0.864 | 0.337 | 55.9 | 63.0 | 0.93 |
| History + 28-edge FC | 0.872 | 0.344 | 57.2 | 66.7 | 0.93 |
| History + HMM shares | 0.837 | 0.277 | 52.7 | 57.0 | 0.95 |
| History + noisy rating | 0.830 | 0.241 | 52.8 | 50.2 | 0.84 |

Adding six-edge FC to history raises AUROC by 0.108 (0.096 to 0.121). Brier skill is relative to the training onset rate. [`results/tracking.json`](results/tracking.json) has separate mania and depression scores, maximum-F1 thresholds and the remaining intervals.

## Method

- **Courses.** 24 training seeds (1000 to 1023) and 40 test seeds (2000 to 2039), 730 days each, one visit every three days. Seed 4 is in neither set.
- **Scans.** Full original sampling: 480 s kept, TR 2 s, 0.5 measurement noise, 22 windows per scan. No surrogate or reduced sampling. I compiled the fast-circuit loop with numba. A test checks that it matches the original function to 1e-10 over a 6-second run.
- **Models.** Multinomial logistic regression with scikit-learn's default penalty. Scaling and weights come from training courses only.
- **History.** Current state, last other pole, and days observed in the state, as both log days and six bins.
- **Noisy rating.** The model's mood index plus Gaussian noise at half its training SD. I chose that noise level to mirror the scan noise. It is not calibrated to a clinical scale.
- **Intervals.** 500 resamples of whole test courses with fitted models held fixed. They omit uncertainty from refitting on other training courses.

## Limitations

- All courses share one parameter set. This tests new courses, not new people, sites or parameter values.
- Labels are deterministic thresholds on the two hidden variables that also drive the scans. FC therefore has a direct route to the label that real scans may lack.
- The history predictors and the at-risk set use error-free labels every three days. Clinical ratings would be less reliable.
- "Onset" is a threshold crossing with no minimum duration, so it is not a DSM episode.
- I changed the history model once after seeing test results. The first version had only linear log-duration terms, which made the baseline weak (any-onset AUROC 0.602). The binned version is stronger (0.756) and reduced the apparent benefit of scans. I also added a two-visit FC combination in that pass.
- A three-day forecast cannot show more than three days of warning.

## Run

From the repository root. The full run needs several minutes and six worker processes. A rerun from the cache takes about two to three minutes on a busy machine. Delete the cache if you change a simulation or HMM setting.

```sh
mkdir -p /tmp/tracking-cache
uv run --no-project --with numpy --with scipy --with matplotlib --with scikit-learn --with numba \
  python Bipolar-revised/tracking.py --cache /tmp/tracking-cache
uv run --no-project --with pytest --with numpy --with scipy --with matplotlib --with scikit-learn --with numba \
  python -m pytest -p no:cacheprovider Bipolar-revised/tests/test_tracking.py
```
