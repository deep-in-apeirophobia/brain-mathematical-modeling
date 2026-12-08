# Pre-registration, Model U1 prototype

Written 2026-11-24 after calibration and before any outcome simulation. `notes/benchmarks.md` has not been opened.

## Frozen model

- Code: `model_u1.py` (equations in its docstring and in REPORT.md section 1).
- Parameters: `frozen_params.json`, made read-only after calibration.
  **SHA-256 `aab626a61bfe7d826be8e2c873b6e105249e5d6ec60c9ea5641f9d0a8e3a2a9c`.**
- Provenance of every value: `PROVENANCE.md`. Calibration script: `calibrate.py`; checks: `results/calibration_report.json`.
- Primary time-scaling rule (rodent → human): none (rodent days = human days). Sensitivity: τ_q and τ_p both ×3 and ×10.
- Numerics: slow step 0.2 d; daily inputs; fast circuit by branch-tracked fixed point (Newton accepted only on the same stable
  branch, otherwise relaxation of the fast dynamics). Seeds fixed in each script.

## Readouts (frozen)

| Readout | Definition | Threshold |
| --- | --- | --- |
| Anxiety disorder (AD) | daily threat output N > θ_N on ≥ 180 consecutive days; onset = first day of the run; "diagnosable" = onset + 180 d | θ_N = 0.2656 |
| Depressive episode (MDE) | S on its high branch (S > 0.5) on ≥ 14 consecutive days, with mean V over the run < θ_V | θ_V = 0.0397 |
| Manic episode | D > θ_D and S ≤ 0.5 on ≥ 7 consecutive days | θ_D = 0.7118 |
| MDD (population) | ≥ 1 MDE and no manic episode in the 15 years | |
| BD-like | ≥ 1 manic episode | |

θ_N and θ_D give each unstressed reference subject a 2.5 % chance of meeting the criterion within 15 years. θ_V is the 2.5th
percentile of daily V in the same population. In that population the depressive readout occurs in 6.0 % of subjects
(not controlled by a threshold; it is carried by the S branch).

## Known before running (from calibration, not from outcomes)

- Trait-mean subject: unique stable state; no readout in 15 years with everyday hassles (20/20 runs).
- The healthy-population rule H3 moved the sgACC fold away from Model B's position. At the trait-mean rest state, the S
  low branch now persists for every tonic reward drive m in [−3, 0]. **Expectation: at trait means, loss of reward
  drive alone cannot produce a depressive episode, so Simulation 3 at the frozen fold placement is expected to show mania
  without depression unless stress adds input to S.** The pre-registered fold-placement sensitivity (Model B geometry,
  and half-way) is included so that this trade-off is measured, not assumed.
- Linear Hopf point of the reward controller at trait means: g_H = 1.365 (healthy g = 0.5).

## Simulation 1: stress dose × duration map with stress removal (`sim1_stress_map.py`)

Design. Trait-mean subject, deterministic (hassles at their mean): chronic stress u_c ∈ {0.1, 0.2, 0.3, 0.5, 0.75, 1.0}
for {7, 14, 30, 60, 90, 180, 365} days, then 3 years without chronic stress. Variants: full; q frozen; p frozen;
avoidance off; HPA-GR loop on; feedback-cut null (q driven by u only, extinction rate fixed at rest: "long decay constant
only"); synthesis's literal placement of q. The same map for 150 sampled trait vectors (full and null). Quasi-steady
nullcline analysis of the threat loop at rest: number of stable states; trait multiplier at which a second (anxious)
rest state appears.

Criteria.
- **S1.1 (dose-duration threshold of persistence).** Success if some cells leave N > θ_N for ≥ 365 days after the
  stress ends. Doses ≤ 0.1 and durations ≤ 14 d must return below θ_N within 30 days, either at the trait mean or in
  ≥ 5 % of sampled trait vectors. Failure: no cell persists for 365 days in either.
- **S1.2 (feedback, not a decay constant).** Success if (a) in at least one cell the full model's return time is ≥ 2×
  that of the feedback-cut null, and (b) a second stable rest state exists for some single trait within ±2 SD
  (multiplier ≤ 1.49, or p_0 ≥ 0.67). Failure: return-time ratio < 2 in every cell and no bistability within ±2 SD.
- **S1.3 (ablations, directional predictions).** q frozen → return within 30 d in all cells; avoidance off and p frozen →
  return no later than in the full model; HPA-GR on → return no earlier. Deviations are reported.

## Simulation 2: virtual population (`sim2_population.py`)

Design. 1000 subjects × 15 years (+ 1-year burn-in), traits and stress histories sampled as declared in PROVENANCE.md.
Sensitivity configurations (500 subjects each, paired with the first 500): τ_q and τ_p ×3, ×10; τ_p ×0.1, 0.3, 3, 10, 30;
sgACC fold at Model B geometry; fold half-way. Mediation (primary configuration): every subject whose AD becomes
diagnosable without a prior MDE and with ≥ 2 years of follow-up is replayed with identical inputs from that day with
(i) N capped at its own rest value, (ii) reward exposure restored (R_e = (1 − v_0) R), (iii) both; control = replay
without intervention.

Criteria.
- **F2.1 (failure).** P(MDD | AD) ≥ 0.95: every anxious subject becomes depressed.
- **F2.2 (failure, order fixed by construction).** P(AD first | both) equals 0 or 1, no MDD without prior AD, or no AD
  without MDD.
- **F2.3 (failure, counterfactuals change nothing).** The 95 % bootstrap CIs of the paired risk differences of both
  single interventions include 0.
- **S2.1 (target direction).** P(AD first | AD and MDD) > 0.5 with 95 % bootstrap CI excluding 0.5, with ≥ 20 comorbid
  subjects. With < 20 comorbid subjects the test is inconclusive.
- **S2.2 (mediation).** At least one single intervention lowers the post-AD MDE probability by ≥ 20 % relative to
  control, with the paired-difference CI excluding 0.
- **S2.3 (incomplete progression).** 0.05 ≤ P(MDD | AD) ≤ 0.95.
- **Robustness.** Ordering called robust to time scales if P(AD first | both) stays on the same side of 0.5 for
  τ_p ×0.3 to ×3 and for both ×3 and ×10 (configurations with ≥ 10 comorbid subjects).
- Lags, AD-only and MDD-only counts are reported as they come out.

## Simulation 3: bipolar alternation (`sim3_bd.py`)

Design. Noise-free bifurcation sweep of g (0.3–3.0). Stochastic runs, 30 per g, 15 years, g ∈ {0.5, 0.8, 1.0, 1.2,
0.9 g_H, g_H, 1.1 g_H, 1.4, 1.6, 1.8, 2.0, 2.4, 3.0}, other traits at their means, without and with sampled
chronic-stress histories. Variants: frozen fast S fold; fast S fold at Model B geometry (sensitivity); Model B's slow
bistable s (ablation). No time constant is changed in any variant.

Criteria.
- **S3.1 (alternation survives).** For g ≥ 1.1 g_H without chronic stress, at the frozen fold: ≥ 80 % of runs show both
  a manic and a depressive episode, and ≥ 50 % of manic episodes are followed by a depressive episode before the next
  manic one. Failure: no depressive episodes, or one pole ≥ 95 % of episode days in ≥ 80 % of runs.
- **S3.2 (no cycling below the Hopf point).** For g ≤ 0.9 g_H, ≤ 20 % of runs show both poles.
- **S3.3.** Time depressed and manic, depressed:manic ratio, episode durations and frequency are reported as they come
  out. They are compared with held-out numbers only after the runs.
- **S3.4 (signatures).** 90 days before depressive-episode onset, bipolar (g > 1.05 g_H, subject has manic episodes)
  versus unipolar (Simulation 2 primary). Success: AUC(peak m, bipolar > unipolar) ≥ 0.7, and either AUC(q at onset)
  ≤ 0.3 or AUC(p at onset) ≥ 0.7. Failure: all three AUCs in [0.4, 0.6]. If the frozen fold yields no bipolar
  depressive episodes, S3.4 is evaluated on the Model-B-geometry variant and flagged as such.

## Global criterion (Sol proposal, section 3)

The prototype fails as a unified account if the constraint-satisfying parameter set cannot jointly produce persistent
anxiety after stress (S1.1), incomplete AD → MDD progression (S2.3) and both BD polarities (S3.1) without healthy
instability.

## Change rule

Any change to the model or a parameter after an outcome has been seen goes into `CHANGES.md` (what, why, which result
prompted it). Results of a changed model are labelled U1.1, U1.2, …; results of U1 stay in the report.
