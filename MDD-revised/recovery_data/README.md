# Mood recovery after an engineered loss block (OpenNeuro ds003709)

A participant-level test of affect recovery after negative events in adolescent
depression. Only group aggregates are stored here. Participant files stay in a
temporary directory outside the work tree.

## Source

- OpenNeuro ds003709, "NIMH-CompyPsych MMI", CC0. Keren et al. (2021), eLife
  10:e62051, doi:10.7554/eLife.62051.
- 51 adolescents: 31 MDD (current or historical depression) and 20 healthy
  volunteers. MFQ is available for 46.
- Task: gambling trials during fMRI. A closed-loop controller steers outcomes
  toward a mood target: high (block 1), low (block 2), high (block 3). Mood is
  rated 11, 11 and 12 times, plus once at each block start, about every 37 s.
- Files used: `*_task-MMI_events.tsv` and `participants.tsv` (3.5 MB). No MRI.

## Reproduce

```
python3 -I fetch.py /tmp/some-dir          # refuses a directory inside a git work tree
uv run --no-project --with numpy python -I analyze.py /tmp/some-dir results.json
```

One core, under 1 minute, under 200 MB.

## Measures

Mood is `(slider - 70) / 885`, so 0 and 1 are the controller's targets. Each
person's baseline is the mean of their last 6 ratings in block 1. Deficit is
baseline minus mood. Block 3 is the recovery window: 13 ratings from 68 s to
530 s after the last rating of the loss block. Intervals are 95 % subject
bootstraps (4000 resamples); p values are permutation tests.

## Results

| Measure | MDD (n=31) | HV (n=20) | MDD - HV |
| --- | --- | --- | --- |
| Baseline mood | 0.61 | 0.78 | -0.17 [-0.25, -0.09] |
| Drop by end of loss block | 0.23 | 0.27 | -0.04 [-0.17, 0.07] |
| Rebound over the 68 s break, no outcomes | 0.08 | 0.04 | 0.04 [-0.02, 0.10] |
| Deficit, ratings 1-3 of block 3 | 0.12 | 0.09 | 0.03 [-0.04, 0.11] |
| Deficit, ratings 10-12 of block 3 | 0.07 | 0.04 | 0.02 [-0.04, 0.09] |
| Winnings per trial, loss block | -2.7 | -4.6 | 1.8 [0.4, 3.5] |
| Winnings per trial, recovery block | 3.4 | 4.9 | -1.6 [-2.4, -0.7] |

- **No detectable slowing of recovery in MDD.** With the induced drop and the
  recovery-block winnings held constant, the group effect on the late deficit
  is 0.02 [-0.06, 0.10]. MFQ does not track any recovery measure (|rho| < 0.16).
- **Recovery is incomplete in both groups.** Pooled, 0.05 to 0.07 of the scale
  is still missing 8 to 9 minutes after the loss block, about a quarter of the
  drop, despite steady wins.
- **Time constant.** A single exponential to baseline fitted to all 13 points
  gives 356 s pooled [162, 648], 496 s in MDD [195, 935] and 177 s in HV
  [65, 577]. The intervals overlap widely.
- **Temporal holdout.** Fitted on the first 7 points and scored on the last 6
  (pooled RMSE): exponential with a floor 0.007, persistence 0.012, exponential
  to baseline 0.032, full recovery 0.063. Within a group the floor model and
  persistence are about equal.

## Limits

- The input is not fixed. The controller gave MDD milder losses and smaller
  wins, so raw group curves mix mood dynamics with the input. The regression
  adjusts for this only linearly.
- The negative event is a run of monetary losses, not an emotional word or
  picture, and the readout is self-rated mood. This tests the minutes-long
  affect tail, not the 10 to 25 s amygdala tail in the Siegle targets.
- Adolescents, and the MDD group includes historical depression.
- The sample excludes group differences in late deficit above about 0.1 scale
  units. Smaller effects are untested.

## What a model can be run on prospectively

`results.json` holds, per group, the 13-point recovery curve with its times and
intervals, the 11-point loss-block curve, and the mean winnings per trial in
each block. A simulation can be driven with a loss pulse train of about 8
minutes followed by a gain train, and checked against: the drop (0.23 to 0.27),
the 68 s no-input rebound (0.04 to 0.08), the residual at 8 to 9 minutes (0.04
to 0.07), and a group difference in late deficit no larger than 0.10. Feeding
each participant's own outcome sequence to the model needs a rerun of
`analyze.py` on the temporary files; those sequences are not stored here.

## Searched and not used

- OpenNeuro ds003568 (Liuzzi et al., MEG version of the same task, 51
  adolescents): its events files hold triggers only, no slider values.
- OpenNeuro ds004315 and ds004317 (mood manipulation before a probabilistic
  selection task): no clinical depression group with repeated post-induction
  ratings found in the listing; not examined further.
- OpenNeuro ds000171 (music in depression): block listening, no recovery window.
- NDA study 758 (Siegle, prolonged pupil and psychophysiology after negative
  information): the closest design, but NDA needs an approved data-use
  agreement, so it is not openly accessible.
- No open participant-level dataset was found for sad-mood induction followed
  by distraction or rumination in depression, or for sustained pupil dilation
  after negative words.

## Held-out forecast of the recovery block, per participant

Added after the group analysis above. Code in `heldout.py`, aggregates in
`heldout.json`. Exploratory: the group curves had already been seen.

```
uv run --no-project --with numpy --with scipy python -I heldout.py /tmp/some-dir heldout.json
```

About 30 s on two cores.

### Method

Each model is fitted to one participant's blocks 1 and 2 (24 ratings: 2 at block
start, 22 in block; 54 outcomes) and then predicts that participant's 13
block-3 ratings from the block-3 outcomes with no refitting. Time is real time
in seconds from `onset_unadjusted`, so the breaks between runs and the one
outcome that falls between the last block-2 rating and the first block-3 rating
(true for all 51) are handled by the event times. Mood is on the 0..1 scale used
above; residual is observed minus predicted, so a negative late residual means
mood stayed below the forecast.

| Candidate | Form | Parameters |
| --- | --- | --- |
| Carry forward | last block-2 rating | 0 |
| Block-1 mean | mean of own 11 block-1 ratings | 0 |
| One integrator | `m0 + w * sum x_k exp(-(t - t_k)/tau)`, `w >= 0` | 3 |
| Two time constants | fast plus slow integrator, `tau_slow >= 3 tau_fast`, both weights `>= 0` | 5 |
| Asymmetric | one `tau`, separate weights `>= 0` for gains and losses | 4 |
| Drift (not in the brief) | one integrator minus a linear decline with time on task | 4 |

`tau` is searched on a log grid from 5 to 3000 s. Every model is fitted at three
levels: every parameter per participant; time constants shared across the 51
with `m0` and weights per participant; and time constants and weights shared
with only `m0` per participant. Shared parameters use training blocks only, and
are refitted in every bootstrap resample. Intervals are 95 % percentile
bootstraps over participants (2000 resamples, within group). The input is
`amount_change`; the dataset's `rpe` column is the sensitivity check.

### Results, input `amount_change`

Held-out RMSE on block 3, mean over participants [95 % interval].

| Model | RMSE MDD (n=31) | RMSE HV (n=20) | MDD - HV | Minus one integrator, same level, all | Late residual (last 3 ratings), all |
| --- | --- | --- | --- | --- | --- |
| Carry forward | 0.163 [0.123, 0.212] | 0.218 [0.135, 0.317] | -0.055 [-0.164, 0.042] | | 0.183 [0.132, 0.242] |
| Block-1 mean | 0.146 [0.103, 0.197] | 0.121 [0.092, 0.151] | 0.024 [-0.030, 0.084] | | -0.060 [-0.094, -0.026] |
| One integrator, per participant | 0.106 [0.081, 0.138] | 0.096 [0.074, 0.118] | 0.010 [-0.022, 0.049] | reference | -0.052 [-0.079, -0.022] |
| One integrator, shared tau | 0.110 [0.084, 0.140] | 0.097 [0.074, 0.120] | 0.013 [-0.020, 0.051] | reference | -0.050 [-0.078, -0.019] |
| One integrator, shared tau and weight | 0.114 [0.085, 0.146] | 0.121 [0.096, 0.142] | -0.007 [-0.035, 0.030] | reference | -0.030 [-0.061, 0.001] |
| Two time constants, per participant | 0.107 [0.082, 0.138] | 0.096 [0.074, 0.119] | 0.011 [-0.022, 0.049] | 0.001 [-0.002, 0.003] | -0.054 [-0.081, -0.023] |
| Two time constants, shared taus | 0.104 [0.080, 0.135] | 0.095 [0.073, 0.117] | 0.009 [-0.023, 0.047] | -0.004 [-0.008, -0.000] | -0.050 [-0.077, -0.021] |
| Two time constants, shared taus and weights | 0.112 [0.085, 0.144] | 0.119 [0.095, 0.141] | -0.007 [-0.035, 0.030] | -0.002 [-0.003, 0.001] | -0.031 [-0.062, 0.001] |
| Asymmetric, per participant | 0.099 [0.076, 0.127] | 0.095 [0.072, 0.119] | 0.004 [-0.029, 0.040] | -0.005 [-0.011, 0.001] | -0.021 [-0.051, 0.010] |
| Asymmetric, shared tau | 0.109 [0.082, 0.137] | 0.091 [0.070, 0.114] | 0.017 [-0.016, 0.051] | -0.003 [-0.007, 0.000] | -0.043 [-0.070, -0.012] |
| Asymmetric, shared tau and weights | 0.118 [0.090, 0.148] | 0.120 [0.095, 0.140] | -0.002 [-0.032, 0.033] | 0.002 [-0.001, 0.004] | -0.035 [-0.065, -0.006] |
| Drift, shared tau | 0.107 [0.085, 0.134] | 0.152 [0.100, 0.218] | -0.045 [-0.112, 0.013] | 0.020 [-0.000, 0.048] | 0.082 [0.038, 0.140] |

- **The simple recovery account forecasts block 3 better than either constant.**
  One integrator per participant against the block-1 mean: -0.034
  [-0.057, -0.015]; against carry forward: -0.083 [-0.130, -0.042]. It beats
  carry forward in 33 of 51 participants.
- **A second, slower time constant adds nothing that can be measured.** The
  largest gain is 0.004 RMSE (4 % of the error, interval touching zero) with
  shared time constants, and zero per participant. It does not remove the late
  shortfall.
- **Asymmetric weights do not reliably improve the forecast either.** Gains are
  at most 0.005 with intervals that include zero. Per participant the late
  shortfall shrinks to -0.021 [-0.051, 0.010], but not at the shared levels.
- **Held-out error does not differ by group** for any integrator model: all
  MDD - HV intervals include zero, and the group contrast of every paired
  improvement includes zero too.
- **A late shortfall remains.** Over the last three ratings (about 8 to 9
  minutes into recovery) mood is 0.05 below the one-integrator forecast:
  MDD -0.062 [-0.098, -0.026], HV -0.037 [-0.083, 0.015], difference -0.024
  [-0.087, 0.034]. That matches the 0.05 to 0.07 residual deficit in the group
  analysis, and it is not larger in MDD.
- **A linear drift does not explain it.** Fitted on blocks 1 and 2 the drift
  absorbs the loss block, then over-corrects: late residual +0.082 and a worse
  forecast. With one downward block in training, a slow decline and the loss
  response cannot be separated.

### Time constant of the one integrator

| Fit | MDD | HV | Ratio MDD / HV |
| --- | --- | --- | --- |
| Shared tau per group, weights per participant | 114 s [76, 131] | 66 s [44, 100] | 1.7 [1.0, 2.6] |
| Shared tau and weight per group | 100 s [76, 131] | 51 s [34, 66] | 2.0 [1.3, 3.4] |
| Per participant, geometric mean | 86 s [57, 130] | 53 s [35, 76] | 1.6 [0.96, 3.0] |
| Shared tau per group, input `rpe` | 131 s [100, 150] | 51 s [39, 76] | 2.6 [1.5, 3.4] |

The time constant is about two minutes in MDD and about one in HV at group
level, a ratio of 1.6 to 2.6 across the four fits in the table. Two intervals
exclude 1, one touches it and the per-participant one includes it.
Using group-specific time constants does not improve the held-out forecast
(-0.001 [-0.004, 0.001]), so this is a parameter difference without predictive
consequence in this sample, and the controller gave the groups different inputs.
Intervals sit on a grid with 15 % steps.

### What was and was not identifiable

- **One integrator, per participant: weakly.** With 24 ratings and 3 parameters
  the 95 % profile interval for `tau` spans a median factor of 3.9, and reaches
  the edge of the grid in 18 % of participants. In simulations with each
  person's own event times, weight and noise, the fitted `tau` is within a
  factor of 2 of the truth in 74 to 81 % of fits for true values of 30 to 300 s
  and 42 % at 1000 s. The shared `tau` is recovered within a factor of 2 in at
  least 95 % of simulations at every value.
- **Two time constants: not per participant.** 35 % of fits collapse to one
  component and the median drop in training error is 0.3 %. At group level the
  fast component goes to the bottom of the grid (5 to 7 s, the most recent
  outcome) and the slow one to 100 to 150 s, which is the single time constant.
  Nothing slower than about 150 s is supported; a component slower than the
  16-minute training span could not be seen by this design.
- **Asymmetric weights: per participant only loosely; group level yes.** With
  shared parameters per group, MDD weights losses above gains (0.060 against
  0.036 per 10 points) and HV the reverse (0.021 against 0.085); the group
  contrast of that asymmetry is 0.088 [0.028, 0.136]. With `rpe` as input it is
  0.047 [-0.034, 0.092], so it is not robust, and it gives no held-out gain
  (-0.003 [-0.009, 0.001]).

### Sensitivity: `rpe` as the input

Forecasts are worse with the `rpe` column. One integrator per participant:
MDD 0.156 [0.109, 0.216], HV 0.110 [0.081, 0.142], no better than the block-1
mean (0.002 [-0.008, 0.013]), with a late residual of -0.108 [-0.153, -0.062].
Two time constants again add nothing (0.001 [-0.003, 0.004]). Asymmetric weights
help here at the shared levels (-0.015 [-0.027, -0.004] and -0.017
[-0.033, -0.004]), mostly in MDD, where the fitted weight on positive `rpe` is
zero. That gain is absent with `amount_change`, so it reflects the input
definition. The `rpe` column appears to be the controller's value, and its
scale differs between blocks and people. Profile intervals for `tau` are wider (median factor
10, 33 % at the grid edge). All numbers are in `heldout.json`.

### Limits

- Adolescents; the MDD group includes historical depression. Nothing here
  speaks to episode duration.
- The event is a run of monetary losses and the readout is self-rated mood.
- The controller is closed-loop. Outcomes depend on earlier ratings and differ
  by group (MDD got milder losses and smaller wins), so input and group are
  confounded, and block-3 outcomes carry information about block-3 mood.
- Timescale is minutes. Outcomes are about 10 s apart and ratings about 37 s
  apart, so this cannot test the 5 to 25 s amygdala timescale or a 5 s
  adaptation variable.
- Training has one high block and one low block, so time constant, weight
  asymmetry and drift are fitted from a single downward transition.
- Ratings near the top of the slider are censored for a few participants;
  predictions are clipped to 0..1.
- Exploratory. Many model-by-level contrasts were computed with no correction,
  and `amount_change` was chosen as the main input after both were seen.
