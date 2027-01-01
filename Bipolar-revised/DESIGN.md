# What would change the conclusion?

Working analysis plan, 1 Jan 2027, before running the new comparisons. Exploratory, with prior access to the review, the same six-week data and their summary statistics. This is neither preregistration nor external replication.

1. Let two slow inputs recruit the fast circuit. Check that the joint high region is reachable and separately test whether it is occupied. No healthy-percentile cutoffs, mandatory alternation or unequal duration minima. The U1 prototype shows why those assumptions can decide the answer.
2. Contrast a deterministic phase sampled from Model B, phase plus independent depressive pressure, two independent noisy recovering drives and age-dependent high/low spells. Include memoryless spells and bypass the fast circuit as controls. Compare under one observation law with the same person-specific marginal calibration. Do not assign individual feedback gains. A reward-history term would require independent reward and surprise measurements.
3. For the new filters, select shared parameters within days 1–28 by scoring days 15–28 after calibration through 14. Score fixed models prospectively after day 28. Origins start at day 28 even for three-day forecasts. Use both scores at origin and target, propagate through gaps. Compare joint predictive log loss, native point errors and scale-balanced loss against simple baselines on identical records. Evaluate equal-person paired differences. Evidence for the circuit requires an incremental gain over direct drives. A short predictive win cannot establish the existence or absence of a long cycle.
4. Predict new next-day threshold crossings at risk, with false alarms on uneventful days. Use descriptive raw cutoffs of 1/3 of the workbook bounds, with 1/5 and 2/5 sensitivity and alert probability 0.2 with 0.1 and 0.3 alternatives. Include co-elevation, missing outcomes and probability calibration. These are analytical events only.
5. On synthetic courses, inspect how much six weeks identifies under known models. Compare weekly proxies under a range of thresholds and recovery intervals and report censoring. Keep clinical literature separate. Evaluate original simulation tracking on new courses separately from the diary task.

## What changed after the plan

Recorded the same day, after results were seen.

- **Cut-point bias.** An independent code review showed that estimating each person's cut points from 28 days penalises slow models, so a true cycle can lose to recovery. Differences between mechanisms are now read against `calibration.py`, which repeats the whole analysis on cohorts simulated from known models. The plan's rule "evidence for the circuit requires an incremental gain over direct drives" stands, with the simulated range replacing zero as the reference.
- **Added after the first fit.** The no-circuit model at the circuit model's tuning (`matched`), the 42-day spell memory (`long_tail`), the ordinal chain and logistic controls, the all-days alert scores and the leave-one-person-out ranges. The first two are marked `post_hoc` in `results/forecasts.json`.
- **Not done.** A joint fit of cut points and slow state, person-specific recovery rates, and a calibration of the spell models and the full-brake circuit.
