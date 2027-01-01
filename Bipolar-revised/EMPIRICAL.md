# Forecast baselines on the public digiBP daily ratings

`empirical.py` loads the public digiBP workbook, scores nine statistical forecast rules for the two daily symptom totals, and exposes the split and the scoring so a mechanistic model can be judged by the same rules. Aggregates are in `results/empirical.json`. No participant-level values are written to the repository.

## What the baselines show

Fit through day 28 and issue forecasts starting that evening. Targets are days 29–42 at one day and 31–42 at three days. This fixes an early draft that included three-day forecasts issued before fitting had ended. The table uses training-SD units, with 95% participant bootstrap intervals from 2,000 refits. It is a supplementary analysis. The main range-normalized comparison in the report includes two more people and an additional simple smoothing rule.

| Rule | Next day | Three days |
|---|---|---|
| Personal mean | 1.166 [0.971, 1.356] | 1.172 [0.959, 1.396] |
| Carry forward | 1.129 [0.996, 1.264] | 1.306 [1.122, 1.518] |
| Opposing axis | 1.075 [0.926, 1.224] | 1.157 [0.948, 1.379] |
| Rank one | 1.109 [0.921, 1.290] | 1.161 [0.940, 1.388] |
| Own lag | 1.037 [0.894, 1.188] | 1.146 [0.933, 1.375] |
| Both lags | 1.032 [0.894, 1.180] | 1.149 [0.937, 1.380] |
| Shrunk individual slopes | 1.053 [0.889, 1.202] | 1.144 [0.946, 1.371] |
| Own lag plus weighted history | 1.026 [0.886, 1.181] | 1.159 [0.946, 1.389] |
| Both lags and histories | 1.022 [0.886, 1.180] | 1.162 [0.952, 1.394] |

41 people contribute 962 and 883 training pairs. The 39 with eligible test data contribute 464 and 398 test pairs. The next-day MSE gain of own lag over rank one is .154 [.022, .351], with 27 wins in 39. At three days the difference is .033 [−.006, .070]. Cross-lags add .011 [−.016, .046] and −.007 [−.031, .012]. These are prediction contrasts among linear rules. They cannot establish neural dimensionality.

The own-lag weights for D and M are .265 and .179 one day ahead and .092 and .061 three days ahead. Estimating a personal mean over just 28 days can attenuate the coefficients. Interpret them as forecast weights. Native-unit RMSE is 4.66 and 3.03 points at one day and 4.96 and 3.34 at three days. The file also provides pooled-pair MAE.

An RMSE above 1 for the mean indicates greater deviation from that mean during the test than during training. Small training SDs and sparse test records can give a few errors considerable weight. Requiring at least five test pairs leaves 35 people, 452 next-day pairs, and a rank-one versus own-lag MSE gap of .084 [.015, .169].

## Reproduction of the earlier review

The same code with days 1–21 for training and next-day targets on days 22–42 gives the review's table exactly: 38 people, 670 pairs, RMSE 1.416, 1.375, 1.345, 1.334, 1.300 and 1.296. Own lags beat rank one for 29 of 38 people, with a gain of .091 and a fixed-fit interval of [.034, .167]. Cross-effects add .009 [−.006, .025]. The 14-day and 28-day rows (1.755 against 1.943, and 1.129 against 1.037) and the sleep-and-steps comparison (32 people, 515 pairs, 1.257 to 1.253, gain .011 [−.009, .034]) match too. `tests/test_empirical.py::test_reproduces_review` pins all of these.

The review's interval held the fitted coefficients fixed. Refitting in each resample widens the rank-one gap to [.007, .221]. It still excludes zero.

## Data

| | |
|---|---|
| Source | `cochran4/digiBP`, `longitudinal_analysis_data.xlsx`, MIT licence |
| Commit | `85701c564ae14d66f26920c22191b8545b7211ad` |
| SHA-256 | `de7bf32f8e40c686808049136cb40f74fda9c272cd42a0551e89b64a7b6629cb` |
| Cache | `$DIGIBP_CACHE` or `~/.cache/digibp/<commit>/`, outside the repository, set read-only |
| Columns | `user_name`, `day`, `restingHR`, `steps`, `sleep`, `d`, `m` |

The file is downloaded from the pinned commit once, checked against the checksum on every load and never rewritten. A mismatch raises `ValueError` and a failed download leaves nothing in the cache. `Bipolar-revised/.gitignore` already excludes `*.xlsx`.

The workbook has 43 people and 42 days. Both scores are present on 1,614 of 1,806 person-days (89%) and are always missing together. There is no medication column, and no diagnosis, age or episode label, so no medication sensitivity is possible with this file.

### Missing ratings

- Ratings are present on 91% of days 1–28 and 86% of days 29–42. By week: 87%, 95%, 93%, 89%, 87%, 85%.
- 18 people rated every day. The median is 41 rated days, the lower quartile 36.5 and the minimum 10.
- There are 92 gaps: 63 of one day, 12 of two, 13 of three to six, and 4 of a week or more. The longest is 22 days.
- Three people stopped before day 36. Two have no rating at all on days 29–42 and are never scored. Two more fail the training requirements (no variation in one score), leaving 41 to train.
- Ratings given the day before a missed day do not differ detectably from ratings given the day before a rated day: +.03 SD for depression [−.19, .27] and −.01 SD for mania [−.27, .25], across the 23 and 24 people who have both kinds of day. This test is weak. It cannot see the unrated days themselves.

## Method

**Pairs.** A pair is an origin day *o* and a target day *o + h*. Both scores must be rated on both days. Training pairs have a target on or before day 28. Test pairs have an origin on or after day 28 and a target no later than day 42. A forecast uses only ratings on or before its origin.

**Eligibility.** A person trains if each score has at least seven rated training days and a nonzero training SD. A person is scored if they also have at least one test pair.

**Scaling.** Each score is centred and divided by that person's mean and SD (ddof = 0) over rated days 1–28. All coefficients are shared across people and fitted by least squares without an intercept on the pooled training pairs, separately for each horizon (direct forecasts, no iteration).

**Rules.**

| Key in the JSON | Definition |
|---|---|
| `mean` | Predict 0, the personal training mean |
| `persistence` | Predict the origin scores |
| `opposite_axis` | Project on (d − m)/√2, one coefficient, predict along the same axis |
| `rank_one` | Fit the 2×2 rule, then project its predictions on the first singular direction of the fitted training values |
| `ar_separate` | Each score from its own origin value, one coefficient per score |
| `var_bivariate` | Both origin scores predict both targets |
| `ar_person_shrunk` | Own-lag slope per person, shrunk toward the shared slope: (Σxy + λφ)/(Σx² + λ) |
| `own_history_ewma` | Own origin value plus own exponentially weighted mean of all ratings up to the origin |
| `bivariate_ewma` | Both scores' origin values and weighted means predict both targets |

Choose smoothing and slope shrinkage using a second split at day 21. Recompute scaling and eligibility at day 21, validate from origins on or after day 21 with targets no later than day 28, then refit through day 28. The same procedure runs in each resample. The weighted-history regressions selected weights .7 and .1. Shrinkage selected 1 and 300. Boundary choices warrant caution.

**Loss.** Squared error in SD units, averaged over both scores and a person's test pairs, then averaged equally over people. RMSE is its square root. The JSON also gives the split by score, the pooled-pair RMSE and native-unit RMSE and MAE.

**Uncertainty.** Participants are the resampling unit throughout.
- `ci95_refit` and `rmse_ci95_refit`: 2,000 resamples of the 41 training people. Each resample reselects hyperparameters, refits every rule and rescores. Sensitivity runs use 500.
- `ci95_fixed_fit`: 10,000 resamples of per-person loss differences with the fits held fixed, as in the review.
- `wins`, `sign_test_p`: people for whom the second rule has lower loss, with a two-sided sign test.
- `leave_one_person_out`: shared coefficients fitted without the scored person. Personal scaling still uses that person’s own prefix.

All seeds are 42. No correction is made for the number of comparisons.

## Sensitivity

The sensitivity section of the JSON contains horizons 2, 5 and 7, alternative training windows, minimum pair counts, covariate subsets and carried-forward origins up to seven days old. Each uses 500 bootstrap refits. For example, carrying forward the last available rating allows 492 next-day test pairs. The own-lag versus rank-one gain remains .102 [.020, .217].

For the 34 people with 357 eligible next-day pairs, adding origin-day sleep to the bivariate lag model reduces MSE by .003 [−.013, .020]. Including steps and resting heart rate as well leaves 33 people with 349 pairs and a gain of −.001 [−.039, .019]. Compare rules on the same wearable subset. Calendar alignment of sleep, timing within the day and treatment confounding remain unknown.

## API for a mechanistic model

```python
import sys; sys.path.insert(0, "Bipolar-revised")
import empirical as E

Y = E.load_data()            # (43, 42, 2) float. Y[i, day-1, 0] = d, Y[i, day-1, 1] = m. NaN = not rated.
C = E.load_covariates()      # (43, 42, 3): restingHR, steps, sleep
fit_on = E.training_view(Y)  # the same array with days 29-42 set to NaN

def forecaster(history, h):
    """history: (origin_day, 2) native ratings for one person, days 1..origin, NaN where unrated.
    Return the (d, m) forecast for day origin + h in native units."""
    ...

pred = E.run_forecaster(forecaster, Y, h=1)     # only ever passes the past
mine = E.score_forecasts(pred, Y, h=1)          # rmse, per_participant_mse, participants, native errors
base = E.baseline_losses(Y, h=1)                # rule name -> per-person MSE, same people, same order
E.paired_compare(base["ar_separate"], mine["per_participant_mse"])   # gain, interval, wins
```

- `run_forecaster` does not tell the function which person it is forecasting. A model with per-person parameters can close over them, or build `pred` directly.
- To build `pred` directly: `pred[i, t]` is the forecast of `Y[i, t]` issued on day `t + 1 − h`. It must be finite for every scored test pair and is ignored elsewhere. `E.make_split(Y, 28, h)` gives the pairs: `split.test[i, o]` is true when origin index `o` and target index `o + h` form a test pair, and `split.scored` marks the people who count.
- `score_forecasts` returns `per_participant_mse` aligned with `participants` (row indices into `Y`). Keep these in memory. Do not write them to the repository.
- `paired_compare` holds fits fixed. It understates uncertainty for a model whose parameters were estimated on the same people.
- `E.baseline_forecasts(Y, h)` returns each rule's native forecasts in the same layout, for alert thresholds or calibration plots.
- `E.Problem(Y, train_end, h, cov=None, locf=False)` with `E.evaluate(problem)` reruns any row of the tables.
- `E.ewma(z, alpha)` takes a (people, days, 2) array and returns the weighted mean of ratings up to each day.

## Limits

- Forty-two days and 43 people. Nothing here concerns episodes, recurrence or periodicity.
- Every test person also supplied training days. The result is about future days of observed people. Scaling still needs that person's own 28 days.
- The scores are bounded counts with many zeros (25% of depression ratings, 46% of mania ratings). All rules are linear with squared-error loss and give no predictive intervals, so calibration and alert thresholds are not assessed here.
- Unrated days are skipped. The carried-forward check covers forecasts from stale ratings. Nothing covers the ratings people did not give.
- The refit bootstrap keeps each resampled person's scaling fixed, since it depends only on their own data.
- Hyperparameter grids were set before looking at test results and not tuned afterwards. The training window, horizons and five-pair threshold were tried as listed and all are reported.
- Medication, diagnosis and clinician-rated state are not in the workbook.

## Run

```sh
uv run --no-project --with numpy --with openpyxl python Bipolar-revised/empirical.py        # about one minute
uv run --no-project --with numpy --with openpyxl --with pytest python -m pytest Bipolar-revised/tests/test_empirical.py -q
```

An optional argument sets the number of refit resamples (default 2,000).
