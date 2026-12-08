# Probes of the existing BD and MDD models

TEMP study, 2026-11-24. Four probes of what the two re-implemented models already do when pushed toward the three
targets: chronic stress leading to anxiety disorder, anxiety disorder leading to MDD, and depressive and manic periods
in BD. Nothing was fitted to these targets. The models were imported read-only from `../../../bpd/simulations/` and
`../../../mdd/simulations/`.

## How to run

From `simulations/`:

```
OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1 nix-shell --run "python probes/run_all.py"
```

Runtime on 16 cores: P1 14 s, P2 18 s, P3 69 s, P4 about 4.5 min (multiprocessing). Each probe writes
`results/<probe>.json` and `figures/<probe>.png`.

| File | Contents |
| --- | --- |
| `_common.py` | read-only imports, batched Model B integrator, episode statistics, slow-layer fixed points, figure style |
| `p1_stress_unipolar.py` | P1, healthy Model B under stress steps and constant stress |
| `p2_bd_stress.py` | P2, BD Model B under constant stress |
| `p3_timescales.py` | P3, rescaled slow time constants in BD Model B |
| `p4_mdd_stress_subset.py` | P4, stress-linked subset of the MDD changes in the Wilson–Cowan model |

## Conventions and checks

- Model B states follow `model_b.classify`. Depressed means s > 0.5. Manic means s ≤ 0.5 and m > 0.35. An episode
  is a maximal run of one state. Episodes per year count every run, including runs cut by the window, as in
  `bpd/simulations/sim3_sweep.py`. Where it matters, a DSM-length count is also given (manic ≥ 7 d, depressive
  ≥ 14 d).
- Stress S is the existing `stress` parameter. It adds to the argument of the sgACC sigmoid,
  `sigmoid(w_s s − θ_s − w_ms m + S)`, with w_s = 5.5 and θ_s = 4. At the healthy rest point that argument is
  about −3.9, so S is in the same units.
- `_common.simulate_batch` integrates many Model B runs at once. It uses the same equations, Euler step (0.05 d) and
  per-seed noise stream as `model_b.simulate_course`. For the reference course (BD, seed 4) the two agree to
  2·10⁻¹⁴ in m and s, and give the same statistics (22% manic, 35% depressed, 12.0 episodes/yr, manic 11.2 d,
  depressive 25.6 d). At S = 0 the 16-seed BD statistics of P2 equal those in `bpd/simulations/results/sim3_sweep.json`
  (16.9% manic, 38.5% depressed, 11.25 episodes/yr).
- Fixed points of the slow layer are exact. At equilibrium a = k_a m and (1 + k_a) m = g (VTA*(m, s) − VTA₀). For
  each s, every root m was found on a grid of 4001 points, and the stress that makes (m, s) a fixed point is
  S = logit(s) − w_s s + θ_s + w_ms m. Stability comes from the numerical Jacobian.

## P1. Unipolar depression from stress in healthy Model B

**Question.** With healthy parameters (g = 0.5), does a period of stress cause depression? Does depression outlast the
stress, and does mania appear?

**Runs.**

- Stress steps. S ∈ {0.4, 0.5, …, 3.0} held for D ∈ {7, 14, 21, 30, 45, 60, 90, 120, 180} days after a 60-day
  burn-in. Stress then returns to 0 and the run continues to day D_max + 400, so every run has at least 400 days of
  follow-up.
- Seeds and control. 16 seeds (1000–1015) per cell, the same seeds in every cell, plus a no-stress control run on
  the same seeds.
- Constant stress. S ∈ {0, 0.1, …, 2.0}, 16 seeds × 4 years, each started once in the euthymic state and once in
  the depressed state (m, a, s) = (−0.035, −0.07, 0.95).

![P1](figures/p1_stress_unipolar.png)

**Deterministic structure (panel d).** The healthy slow layer is bistable for 0.77 < S < 1.46. A stable depressed
state appears at S = 0.77, and the euthymic state disappears at S = 1.46. There is no depressed fixed point at
S = 0.

**(a) Dose × duration (panel a).** Smallest S at which at least half of the 16 seeds switch on (s > 0.5):

| D (days) | 7 | 14 | 21 | 30 | 45 | 60 | 90 | 120 | 180 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| S for ≥ 50% switching | 2.5 | 2.0 | 1.8 | 1.7 | 1.5 | 1.4 | 1.3 | 1.3 | 1.2 |
| lowest S that switches any seed | 2.0 | 1.7 | 1.1 | 1.0 | 0.9 | 0.9 | 0.9 | 0.9 | 0.9 |

Dose and duration trade off. Onset takes 5 d at S = 3, 14 d at S = 2 and about 30 d at S = 1.6 (medians). Long steps
switch seeds below the deterministic fold (1.46), because inside the bistable band life events (ξ) can push m down
far enough to switch s on.

**(b) Persistence after the stress ends (panels b, c).** 2046 runs were depressed when the stress ended. In all of
them s fell below 0.5 again: median 10 d after offset, 90th percentile 18 d, maximum 28 d. Seven-day steps give
shorter tails (median 1–5 d), because s had not reached the upper branch. No run was still depressed at the end of
follow-up, and no run had a new depressive onset after the stress. This follows from the fixed points: S = 0 lies
outside the bistable band, so depression has nothing to hold it once the stress is gone. Hysteresis appears only
under constant stress inside the band (panel e). From a euthymic start the share of depressed days is 28% at S = 1.0,
62% at 1.1 and 87% at 1.2. From a depressed start it is 47%, 79% and 96%.

**(c) Mania (panel f).** None caused by stress. One of the 16 seeds has a 0.17-day excursion above m = 0.35 at
baseline, with or without stress. Compared with its own no-stress control, stress added at most 0.5 manic day in one
run. It raised the largest m in the 120 days after offset by at most 0.04. The mean of that peak is 0.19–0.22, below
the 0.35 threshold. With g = 0.5 the reward loop is too weak to overshoot when depression lifts.

**Stationary statistics at constant stress** (16 seeds × 4 years, euthymic start):

| S | 0–0.5 | 0.7 | 0.8 | 0.9 | 1.0 | 1.1 | 1.2 | 1.4 | 2.0 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| % days depressed | 0 | 0.4 | 1.2 | 6.4 | 28 | 62 | 87 | 96 | 99 |
| mean depressive episode (d) | – | 17 | 28 | 50 | 153 | 283 | 522* | 1249* | 1443* |
| depressive episodes / yr | 0 | 0.08 | 0.16 | 0.47 | 0.67 | 0.80 | 0.61 | 0.28* | 0.25* |

\* cut by the 4-year window. No manic day occurred at any constant stress level.

**Fragility.**

- The edges of the dose map rest on 1–3 of 16 seeds and depend on the life-event amplitude (σ_ξ = 0.12).
- The noisy hysteresis band (about 0.9–1.2) is narrower than the deterministic one (0.77–1.46), so any statement
  about "the" switching threshold depends on whether noise is included.
- The persistence after offset (about 10 d) is set by τ_s = 4 d, which was not chosen with this in mind.

**Conclusion.** Healthy Model B turns stress into unipolar depression with a dose–duration trade-off and no mania.
Depression outlasts the stress by 1–4 weeks and then always ends, because the model has no depressed attractor at zero
stress. Chronic stress inside the bistable band (S ≈ 0.9–1.1) gives recurring depressions lasting about 2 to 9 months. This is
the only setting in either model with MDD-like episode lengths, but it lasts only while the stress lasts.

## P2. Stress in BD Model B

**Question.** Does any constant stress level give the depressed:manic day ratio of real BD-I, and what does it cost?
The reference is Judd et al. (2002), where BD-I patients spent 31.9% of weeks with depressive symptoms and 8.9% with
manic or hypomanic ones, a ratio of 3.6:1, and were symptomatic in 47% of weeks.

**Runs.**

- Main sweep. BD parameters (g = 1.6), S ∈ {−1.0, −0.8, −0.6, −0.4, −0.3, −0.2, −0.15, −0.1, −0.05, 0, 0.05,
  0.1, 0.15, 0.2, 0.25, 0.3, 0.35, 0.4, 0.5, 0.6, 0.8, 1.0}. 16 seeds (0–15) × 2 years, dt = 0.05 d, 60-day
  burn-in, the same setting as `sim3_sweep.py`.
- Checks. The same sweep with 16 seeds × 10 years. One noise-free 2-year run per level (period measured over the
  second year). The fixed points at each level.

![P2](figures/p2_bd_stress.png)

| S | % manic | % depressed | dep:manic | % ill | episodes/yr | manic (d) | depressive (d) | mania → depression | dep:manic, 10 yr |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| −1.0 | 27.4 | 2.0 | 0.07 | 29 | 10.7 | 10.2 | 7.9 | 9% | 0.08 |
| −0.4 | 23.6 | 16.2 | 0.69 | 40 | 12.8 | 10.4 | 13.0 | 55% | 0.72 |
| −0.2 | 20.5 | 24.9 | 1.22 | 45 | 12.4 | 10.3 | 17.9 | 68% | 1.30 |
| 0 | 16.9 | 38.5 | 2.27 | 55 | 11.2 | 10.1 | 27.3 | 82% | 2.33 |
| 0.1 | 15.4 | 44.8 | 2.90 | 60 | 10.6 | 10.3 | 31.9 | 86% | 3.23 |
| **0.15** | **13.5** | **49.3** | **3.65** | **63** | **9.8** | **9.8** | **37.6** | **87%** | **3.98** |
| 0.2 | 12.5 | 53.4 | 4.26 | 66 | 8.8 | 10.2 | 44.9 | 89% | 5.04 |
| 0.3 | 8.7 | 67.6 | 7.76 | 76 | 6.6 | 10.5 | 68.6 | 95% | 8.34 |
| 0.4 | 6.3 | 77.2 | 12.3 | 83 | 5.1 | 9.9 | 102 | 95% | 15.1 |
| 0.6 | 1.7 | 92.6 | 55 | 94 | 2.0 | 9.4 | 258* | 100% | 61 |

\* 2-year runs cut depressive episodes short from S ≈ 0.4 upward. 10-year means are 132 d at S = 0.4 and 388 d at
0.6. All levels are in `results/p2_bd_stress.json`.

**Where 3:1 is reached.** The ratio passes 3:1 between S = 0.10 and 0.15. The 2-year runs cross at 0.15 (3.65) and
the 10-year runs at 0.10 (3.23). Judd's 3.6:1 falls at S ≈ 0.15. The deterministic bistable band of BD Model B is
0.154 < S < 1.24, so the ratio reaches realistic values exactly where a stable depressed state begins to coexist with
the mood oscillation.

**What it costs.**

- Ill time rises from 55% to 63% of days.
- Depressive episodes lengthen (27 → 38 d) while manic episodes stay about 10 d at every stress level from −1 to
  0.6. The ratio moves only through depression.
- Episode frequency barely changes (11.2 → 9.8 per year), still about ten times too high.
- Above S ≈ 0.2 the noise-free system enters depression and stays. Every recovery in the noisy runs then needs a life
  event, and the share of depressed days climbs steeply (53% at 0.2, 77% at 0.4).

**Negative stress.** The ratio falls below 1 at S ≈ −0.25. Mania takes up to 27% of days, and the mania → depression
sequence weakens (9% at S = −1). Mania never disappears. The euthymic point is an unstable focus at every level from
−1 to 1 (leading eigenvalue Re 0.017–0.019 d⁻¹, Im 0.17–0.19 d⁻¹), because stress acts only through s, which is near 0
at that point.

**Noise-free runs.** Up to S = 0.1 the noise-free system cycles. Its period, measured between manic onsets, is 34 d
at S = −1, 50 d at 0 and 68 d at 0.1. At S = 0.15 it still cycles, but each depression lasts 104 d (slow passage near
the fold). From S = 0.2 on it stays depressed after the first cycle.

**Fragility.**

- The crossing point of 3:1 depends on window length and seed set (0.10 vs 0.15).
- The seed SD of % depressed days is 6–7 points.
- The ratio is very steep around the fold, from 2.9 at S = 0.10 to 4.3 at 0.20.
- The ratio uses the model's own state thresholds, which are not syndromal criteria.

**Conclusion.** A small positive stress (S ≈ 0.1–0.15) gives the BD-I depressed:manic ratio without touching the
mania mechanism. It does so by pushing the model to the edge of a stable depressed state, so depression lengthens and
total ill time rises, while episode frequency and manic length stay far from patients. Negative stress makes the
course mania-dominant but cannot stop the cycle.

## P3. Time scales of BD episodes

**Question.** BD Model B gives about 11 episodes per year, manic episodes of about 10 d and depressive ones of about
27 d. Can rescaling the slow time constants bring this to the brief's target while keeping the mania → depression
sequence? I read the target ("< 1–2 episodes/yr, episodes of months") as at most 2 episodes per year, manic
episodes of at least 30 d and depressive episodes of at least 60 d.

**Runs.** BD parameters, S = 0, k ∈ {1, 2, 3, 4, 6, 8, 12}. 16 seeds × 30 years after a 2-year burn-in, started at
(m, a, s) = (0.4, 0, 0.02). One noise-free run per cell. Euthymic-point eigenvalues, and the Hopf gain g_crit. Three
variants:

- **A.** τ_m, τ_a, τ_s and τ_ξ × k, as asked. With σ_ξ unchanged this is an exact rescaling of time for the stochastic
  system, so it is mainly a check.
- **B.** τ_a × k only, as asked.
- **C.** τ_m, τ_a, τ_s × k with life events kept at τ_ξ = 10 d. I added this variant because life events are
  unlikely to slow down with the mood clock.

![P3](figures/p3_timescales.png)

| Variant | k | episodes/yr | manic (d) | depressive (d) | % manic | % depressed | mania → depression | noise-free period (d) | CV of manic-onset intervals | g_crit |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| A = B = C | 1 | 10.7 | 10 | 29 | 16 | 38 | 79% | 50 | 0.45 | 1.47 |
| A | 4 | 2.70 | 41 | 113 | 16 | 38 | 79% | 198 | 0.42 | 1.47 |
| A | 6 | **1.79** | **61** | **166** | 16 | 38 | 82% | 297 | 0.41 | 1.47 |
| A | 12 | **0.92** | **122** | **331** | 17 | 38 | 83% | 593 | 0.41 | 1.47 |
| C | 4 | 2.90 | 37 | 92 | 16 | 32 | 77% | 198 | 0.36 | 1.47 |
| C | 6 | **1.92** | **53** | **133** | 16 | 30 | 71% | 297 | 0.40 | 1.47 |
| C | 12 | **0.95** | **98** | **266** | 16 | 26 | 58% | 593 | 0.42 | 1.47 |
| B | 4 | 6.20 | 27 | 73 | 23 | 63 | 100% | 142 | 0.22 | 1.27 |
| B | 6 | 5.02 | 36 | 92 | 24 | 64 | 100% | 186 | 0.20 | 1.25 |
| B | 12 | 3.30 | 59 | 143 | 26 | 65 | 99% | 311 | 0.21 | 1.22 |

Bold rows meet the target. All cells are in `results/p3_timescales.json`.

**Noise-driven or oscillation-driven.** At k = 1 the noise-free system already cycles: 14.5 episodes per year, a
50-day period, CV 0, and every mania followed by depression. Life events lower the rate to 10.7 per year, lengthen
depressions (15 → 29 d), break the sequence in about 20% of manias and make the intervals irregular (CV 0.45).
Switching is therefore oscillation-driven, with noise on top. The linear period at the euthymic point (2π/Im λ) is
33 d. The cycle period (50 d) is longer because the cycle is large and partly relaxational.

**A, all four constants.** Rates fall as 1/k and lengths grow as k. The day shares, the 2.3:1 ratio, the sequence and
g_crit do not change. The noise-free and linear periods scale with k. The noise-free period agrees with 50·k to about
2%, the residual being the fixed Euler step. The target is met from k = 6 (τ_m = 18 d, τ_a = 90 d, τ_s = 24 d,
τ_ξ = 60 d). The cost is that life events must then be correlated over 60–120 days, which is not a life-event time
scale. The ratio stays at 2.3:1.

**C, life events kept at 10 d.** Frequency and lengths are close to A (k = 6 gives 1.9 per year, 53 d and 133 d).
But the depressed share falls from 38% to 26% and the mania → depression share from 79% to 58% at k = 12. The ratio
therefore moves away from the clinical one (2.3 → 1.6). The episode lists show mania followed by long euthymia and
then another mania. This is not threshold flicker: with DSM-length episodes only, the share is still 60%.

**B, τ_a only.** This does not reach the target in the tested range. The rate falls only from 10.7 to 3.3 per year at
k = 12 (τ_a = 180 d), roughly as k^−0.5, although episodes lengthen to 59 d manic and 143 d depressive. Three
side-effects:

- Euthymia nearly disappears (manic 26% plus depressed 65% of days).
- The cycle becomes clock-like (mania → depression 99%, CV 0.21).
- The Hopf point moves from g = 1.47 to 1.22, so BD sits further past the bifurcation.

The noise-free period grows less than linearly (50 → 311 d for 12× τ_a). The linear period grows from 33 to 311 d.

**Fragility.**

- The target boundaries are my reading of the brief, so "meets the target" at k = 6 is threshold-dependent; k = 4
  narrowly misses on rate (2.7 per year).
- g_crit for variant B comes from a scan of g with fsolve. fsolve warned of slow convergence at some large g for
  k = 12, so treat 1.22 as approximate.

**Conclusion.** Uniformly slowing the slow layer by k ≈ 6–12 gives realistic frequency and episode lengths and keeps
the mania → depression sequence. Without its noise also slowing (variant C), the sequence weakens, and the ratio, which
was already short of 3:1, gets worse. Slowing adaptation alone lengthens episodes but cannot bring the rate below
about 3 per year without removing euthymia. Frequency and length are tied together, because one clock sets both.

## P4. Stress-linked subset of the MDD changes in the Wilson–Cowan model

**Question.** Chronic stress raises amygdala excitability and weakens hippocampal and prefrontal top-down control
(Vyas et al. 2002; McEwen; Arnsten 2009). Does the stress-plausible subset of the ten MDD changes give a persistent
state? Is that state amygdala/insula-led (anxiety-like) or ACC/mPFC-led (depression-like)? What single extra change
gives the full MDD-like state?

**Runs.**

- Subsets. S1 = {amygdala excitability, weak top-down control, weak vmPFC regulation, hippocampal output, dlPFC
  hypoactivity}. S2 = S1 + insula salience.
- Scale. Joint scale λ ∈ {0, 0.05, …, 1.5}. λ > 1 goes beyond the size of each change in the design document and
  is extrapolation.
- Trials. Per cell, 3 seeds (11, 12, 13) × 60 noisy trials of 31 s, with the standard negative event (amygdala input
  1.5 for 0.5 s at t = 1 s).
- Read-outs. Mean activity at 9.5–10.5 s, the window of `wc_mdd.persistence`, 8 s after the event ends, and at
  29.5–30.5 s. Amygdala dwell time, the time after the event until the 100-ms mean of AMY falls below 0.15. Reward
  response (60 trials, `wc_mdd.reward_response`).
- State classes. Rest means no region > 0.15. Amygdala-led means AMY or AI > 0.15 while ACC and mPFC are not.
  ACC/mPFC-led means ACC and mPFC > 0.15.
- At λ = 1 only:
  - single additions of each left-out change to S1 and S2;
  - S1 and S2 + ACC excitability + reward;
  - references (healthy, amygdala excitability alone, full MDD);
  - an attractor census (noise-free relaxation from noisy snapshots, as in `mdd/simulations/sim1_event.py`);
  - spontaneous entries in 60 s of rest;
  - noise amplitude × {0.5, 0.75, 1, 1.25}.

![P4](figures/p4_mdd_stress_subset.png)

**Noise-free.** An amygdala-only attractor (AMY ≈ 0.46, every other region < 0.15) coexists with rest from λ = 0.72
(S1) and 0.71 (S2). Amygdala excitability alone gives it at 0.73, so the other stress changes hardly move this
threshold. Without noise, the full MDD network also settles in an amygdala-led state after the event (AMY + MDT,
`sim1_event.json`).

**With the model's noise (σ = 0.012), panels a and b.**

- The amygdala-only state is short-lived. Its median dwell is 0.5 s at λ = 0.9 for S1 (0.9 s for S2), 1.6 s at
  λ = 1 for S1 and 5.8 s for S2.
- Trials that persist are almost all ACC/mPFC-led. At λ = 1, S1 gives 6% ACC/mPFC-led, 1% amygdala-led and 93% rest
  at 8.5 s. S2 gives 33%, 2% and 63%.
- Extrapolated to λ = 1.25, S1 gives 89% ACC/mPFC-led and S2 95%. The amygdala-led share never exceeds 6% at any λ.

So the stress subset alone produces the depression-like state, not an anxiety-like one, once it is strong enough to
produce persistence at all, even with ACC parameters untouched.

**Noise decides which state shows (panel f).** At λ = 1:

| Noise × | 0.5 | 0.75 | 1.0 | 1.25 |
| --- | --- | --- | --- | --- |
| amygdala excitability only: amygdala-led / ACC/mPFC-led at 8.5 s | 100% / 0% | 13% / 6% | 0% / 0% | 1% / 1% |
| S1: amygdala-led / ACC/mPFC-led | 100% / 0% | 19% / 63% | 1% / 6% | 1% / 1% |
| full MDD: amygdala-led / ACC/mPFC-led | 97% / 3% | 2% / 90% | 0% / 96% | 0% / 88% |

At half the noise, every set, including the full MDD set, holds the amygdala-only state for the whole trial (dwell
≥ 29.5 s in 99–100% of trials). At the
default noise the same networks decay to rest or are pulled into the ACC/mPFC state. Noise is needed to reach the
ACC/mPFC state from the amygdala-only state.

**Regional profile (panel c).**

- Amygdala-led state (S1, 2.5–3 s): AMY 0.43, every other region ≤ 0.14.
- ACC/mPFC-led state (full MDD): ACC 0.49, AMY 0.44, mPFC 0.39, AI 0.33, MDT 0.28, VS 0.19, with dlPFC (0.05) and
  HPC (0.04) silent.

**Reward.** The VS reward response is 100% of healthy for S1 and S2 at every λ. Only the reward change blunts it
(to 26%).

**One left-out change added at λ = 1 (panels d, e).** ACC persistence (ACC active 8.5 s after the event, the
`wc_mdd.persistence` measure), then the reward response as % of healthy:

| Added change | S1 + change | S2 + change |
| --- | --- | --- |
| none | 6%, 100% | 35%, 100% |
| ACC excitability | 68%, 100% | 85%, 100% |
| ACC–DMN coupling | 27%, 100% | 66%, 100% |
| thalamic loop | 16%, 100% | 62%, 100% |
| reward blunting | 7%, 26% | 30%, 26% |
| ACC excitability + reward | 68%, 26% | 85%, 26% |
| full MDD (all 10) | 96%, 26% | |

- ACC excitability is the single change that most raises persistence. With S2 it reaches 85%, and its attractor census
  matches full MDD: dominant state ACC+AMY+AI+mPFC+MDT+VS in 57% of snapshots, against 66% for full MDD.
- No single change gives both persistence ≥ 50% and reward ≤ 50% of healthy. ACC excitability plus reward blunting
  does, so the full MDD-like state needs two of the left-out changes.
- No condition produced a spontaneous amygdala state at rest (0/60 trials in 60 s). Spontaneous ACC entries occurred
  in 13% of full-MDD trials and 7% with ACC excitability added.

**Fragility.**

- The anxiety-like versus depression-like outcome depends on the noise amplitude, an unfitted parameter, more than on
  which changes are present.
- Persistence near λ = 1 varies by about ±8 points across seeds (S2: 27%, 43%, 35%).
- The state classes depend on the 0.15 activity threshold inherited from the model.

**Conclusion.** The Wilson–Cowan model contains two separable attractors. One is amygdala-led and anxiety-like, and
amygdala excitability alone creates it. The other is ACC/mPFC-led and depression-like. At the published noise level
the anxiety-like state lasts seconds and appears only after an event. Once the stress subset is strong enough to
persist, the persistent state is the depression-like one. The model therefore separates the two states structurally,
but which one a trial shows is set by noise. The path "amygdala-only state first, ACC/mPFC state recruited by noise"
is a seconds-scale analogue of anxiety → depression, and nothing in the model makes it slow.

## Implications for a unified model

**What the existing models already do.**

- **Target 1, chronic stress → anxiety disorder.** Only the Wilson–Cowan model has an anxiety-like state. The
  stress-linked changes create it, mainly through amygdala excitability. It lasts seconds, needs an event, and loses to
  the depression-like state when the stress changes are strong. Model B has no anxiety variable (the amygdala is only
  in its fast circuit), and in Model B stress produces depression.
- **Target 2, anxiety disorder → MDD.** The Wilson–Cowan model shows the right order on a seconds scale. The
  amygdala-only state comes first and can recruit the ACC/mPFC loop, and a stronger stress subset turns into the
  ACC/mPFC state. Healthy Model B turns stress into unipolar depression with a dose–duration trade-off and no mania.
  Under chronic stress in its bistable band it gives recurring depressions of 2–9 months. Neither model carries an
  "anxiety history" forward in time.
- **Target 3, BD periods.** Model B gives the mania → depression sequence from its oscillation. A uniform slowing of
  the slow layer (k ≈ 6–12) gives realistic frequency and episode lengths. A small sgACC bias (S ≈ 0.1–0.15) gives the
  3:1 ratio. These are two separate, hand-set changes.

**What they structurally cannot do.**

1. Model B has no memory of stress. Neither the healthy nor the BD slow layer has a depressed attractor at zero stress
   (the folds are at S = 0.77 and 0.154), so every stress effect ends 1–4 weeks after the stress. Scarring, kindling or
   "stress → lasting disorder" needs a slow variable that stress pushes and that stays pushed. Examples are the
   GR-feedback HPA bistability of the teaching model, or a slow drift of θ_s or w_s. Model B has neither.
2. Neither model has a slow anxiety variable. The Wilson–Cowan amygdala attractor lives on a 10-ms time constant, and
   Model B's slow variables are reward drive, adaptation and sgACC excitability. A unified model needs a slow
   threat/arousal variable (BNST/CRF-like, days to weeks) with its own hysteresis, coupled into the sgACC variable, so
   that anxiety can come first and raise the risk of depression.
3. The two models do not share a time scale. The Wilson–Cowan disorder scale λ is a fixed parameter. Linking the
   models needs slow variables that move λ-type parameters (amygdala excitability, top-down weights) over weeks.
4. In Model B episode frequency and length are tied to one clock. Uniform slowing moves rate as 1/k and length as k.
   Slowing adaptation alone cannot get below about 3 episodes per year without removing euthymia. The depressed:manic
   ratio is set separately by the sgACC bias and is steep around a fold (2.9 → 4.3 for S 0.10 → 0.20). Getting both
   right means placing the model near a bifurcation by hand, which is close to fitting.
5. In the Wilson–Cowan model the noise amplitude, not the disorder parameters, decides whether a trial ends
   anxiety-like or depression-like. Any claim that the model predicts "anxiety rather than depression" would depend on
   a parameter nobody has measured.

## Note on the read-only constraint

Nothing in `../../../bpd/` or `../../../mdd/` was edited. Bytecode writing was disabled in every run, and a test
import of a copy of `wc_mdd.py` confirmed that this setup writes no `__pycache__`. A file
`mdd/simulations/__pycache__/wc_mdd.cpython-314.pyc` (and its directory) appeared at 10:07 UTC today. At that time
another process outside this task was also importing `wc_mdd` from that directory (`/tmp/u1_probe_inherit.py`). I
left the file alone. It is a bytecode cache and can be deleted safely.
