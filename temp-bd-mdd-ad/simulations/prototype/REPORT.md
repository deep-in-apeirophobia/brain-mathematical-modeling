# Model U1: feasibility prototype of one model for stress → anxiety → depression and bipolar mood periods

TEMP study, 2026-11-24. Implementation of the specification in `../../proposals/synthesis.md` (sections 3 and 4).
Every parameter was set from non-target constraints and frozen before the outcome runs. This report gives the model
as implemented, its provenance and pre-registration, the three pre-registered simulations, one post-hoc diagnostic
variant (U1.1), the comparison with the held-out benchmarks, and an assessment of feasibility.

| File | Contents |
| --- | --- |
| `model_u1.py` | model: fast circuit, slow layer, inputs, readouts |
| `calibrate.py` | every calibration rule; writes `frozen_params.json` and `results/calibration_report.json` |
| `frozen_params.json` | frozen parameters (read-only; SHA-256 in PREREG.md) |
| `PROVENANCE.md` | each parameter, its value, constraint and reason (rendered by `write_provenance.py`) |
| `PREREG.md` | readouts, designs and success/failure criteria, written before the outcome runs |
| `CHANGES.md` | post-hoc changes (one: diagnostic variant U1.1) |
| `sim1_stress_map.py`, `sim2_population.py`, `sim3_bd.py` | the three simulations; results in `results/`, figures in `figures/` |
| `sim2_mediation_posthoc.py`, `sim2_figure.py` | post-hoc mediation (CHANGES.md #2); Simulation 2 figure from saved results |
| `u1_1_params.py`, `params_U1.1.json` | the post-hoc diagnostic variant U1.1 (run the simulation scripts with `U1_PARAMS=prototype/params_U1.1.json U1_TAG=_U1.1`) |

Run from `temp-bd-mdd-ad/simulations/`: `nix-shell --run "python prototype/calibrate.py"`, then the three simulation
scripts in order (Simulation 3 reads Simulation 2's unipolar signatures). Wall time on 16 cores: calibration about
5 min, Simulation 1 about 7 min, Simulation 2 about 18 min, Simulation 3 about 21 min.

## 1. The model as implemented

Time in days for the slow layer. Five fast effective populations with rates in [0, 1] and Model B's transfer function
F(x) = 1/(1 + e^(−4(x − 0.5))). At every slow step (0.2 d) the fast circuit is set to its fixed point, continued
from the previous step's fixed point. Newton's method is accepted only when it lands on a stable fixed point within
0.05 of the previous one. Otherwise the fast dynamics τ dr/dt = −r + F(I) are relaxed from the previous point, and
the relaxation decides the branch after a fold.

**Fast circuit**

```
I_N = (1 + η q)(w_NN N + k_u u + ι) − p w_NP P + θ_N       threat output (amygdala → BNST channel)
I_P = θ_P − w_PN N                                          regulation (vmPFC / lPFC / hippocampus)
I_S = w_SS S + w_SN N − p w_SP P − w_SD D + θ_S             sgACC / DMN negative affect (fold)
I_V = (1 + κ D) k_R R_e − w_VS S + θ_V                      ventral striatum reward response
I_D = w_DV V − w_DS S + m + θ_D                             VTA dopamine; m = tonic reward drive (w_DV = 0)
```

**Slow layer**

```
n            = [(N − N_0)/(N_std − N_0)]_+                  threat above baseline, standard-stressor units
v            = 1/(1 + exp(c_v − k_v n)),  v(0) = v_0 = 0.05  avoidance
R_e          = (1 − v) R(t),   E_e = (1 − v) E_safe          reward and safety exposure
F            : ρ_F F² + (1 + ρ_P p P) F = h_0 + H_r k_F (u + n)    quasi-steady daily-mean cortisol (stable HPA)
τ_q dq/dt    = α_q (u + n)(1 − q) − (β_q E_e p P + ε_q) q    threat sensitisation (BLA → BNST efficacy)
τ_p dp/dt    = p_0 − p − χ_p [F − F_0]_+ p                   prefrontal–hippocampal regulatory reserve
τ_m dm/dt    = −m + g (D − D_0) − a + k_e (R_e − R_e0) + ξ   tonic reward drive (Model B)
τ_a da/dt    = k_a m − a                                     adaptation (Model B)
```

Ablations: HPA-GR loop (GR level dR/dt = γ[k_R0 − k_Rd R − k_deg H(F) R] scales the cortisol feedback; MDD report
Model 4); Model B's slow bistable s in place of the fast S fold (τ_s ds/dt = σ(w_s s − θ_s − w_ms m) − s, driving
S through Model B's weight 0.8); q frozen; p frozen; avoidance off; a feedback-cut null in which q is driven by u
only and decays at its fixed rest rate.

**Inputs** (declared before any run): everyday hassles u_h (OU, mean 0.05, SD 0.05, τ 2 d, ≥ 0), chronic-stress
epochs (Poisson 0.2/yr; duration log-normal, median 90 d; amplitude log-normal, median 0.3) added to u; reward
availability R (OU around 1, SD 0.1, τ 10 d); life events ξ (Model B's OU, τ 10 d, σ 0.12). u is in units of the
rodent standard stressor (daily immobilisation or restraint).

**Traits** (sampled, log-normal, median = nominal, sdlog 0.2, independent): g, p_0, η, ι, H_r, k_v. No trait is
assigned by diagnosis.

**Readouts** (thresholds from 1000 unstressed reference subjects, 15 years):

- anxiety disorder (AD): N > θ_N = 0.266 on ≥ 180 consecutive days;
- depressive episode (MDE): S > 0.5 (high branch) on ≥ 14 consecutive days with mean V below θ_V = 0.040;
- manic episode: D > θ_D = 0.712 with S low on ≥ 7 consecutive days.

## 2. Provenance (summary of PROVENANCE.md)

| Group | Source |
| --- | --- |
| Healthy operating rates, transfer function, most weights | Model B healthy fixed point and weights. The N loop gain is the healthy MDD Wilson–Cowan amygdala's net loop gain (0.165). The top-down/bottom-up ratio onto sgACC is from the same model. |
| sgACC fold | Model B's slow-s hysteresis transplanted onto the fast S population (branch ends at m = −0.255 / −0.162). Then shifted by rule H3 (below). |
| q kinetics | Vyas et al. 2002, 2004: build-up to 90 % in 14 d of daily standard stress; 70 % retained 21 d after 10 d of stress; η·q = 0.30 after 10 d (≈ 30 % more BLA-relayed drive). |
| p kinetics | Radley et al. 2004, 2005: p = 0.80 after 21 d of stress; recovery within 21 d (τ_p = 7 d). |
| HPA | F = 1 at baseline; standard stressor doubles daily-mean cortisol; feedback strengths declared. |
| Reward controller | Model B healthy values (τ_m 3 d, τ_a 15 d, k_a 2, g 0.5, ξ). k_e = 1 declared. |
| Avoidance | v_0 = 0.05; half-maximal at standard-stressor threat. |
| Readouts | Healthy reference population; DSM durations used as measurement rules only. |

Unconstrained values with declared defaults: w_PN = 0.5, ρ_F = 1, ρ_P = 0.5, k_e = 1, the 50/50 split of q decay into
passive and experience-dependent parts, the trait spread (sdlog 0.2) and all input distributions. The 30 % and 20 %
remodelling magnitudes could not be checked against the full texts in this session: the publisher and PMC pages
were not reachable. The qualitative facts were confirmed from abstracts: BLA hypertrophy and anxiety persist 21 d after
10 d of immobilisation, while CA3 atrophy reverses; mPFC apical retraction after 3 weeks of restraint reverses within
3 weeks.

**Departures from the synthesis formulae, decided before any outcome run.** (1) q multiplies the whole BLA-relayed
input to N, not only N's self-recurrence. With the inherited loop gain, w_NN·N\* ≈ 0.01, so the literal form makes q
almost inert; it is kept as an ablation. (2) Threat output enters the q and HPA drives in standard-stressor units.
(3) The avoidance sigmoid is anchored at v_0 = 0.05, where the literal form gives 50 % at baseline. (4) Population
references for N_0, F_0; individual rest references for D_0, R_e0. (5) Quasi-steady HPA.

**Calibration iterations (before freezing).** Pass 1 failed two healthy checks. All 20 trait-mean healthy subjects met
the manic readout within 15 years, and 34 % of unstressed sampled subjects had the depressive (S high) branch at rest.
The cause was the p_0 trait acting through N and P. Three rules fixed this:

- w_DV = 0, as in Model B, which has no VS → VTA edge. Pass 1 had used an unsourced 0.25.
- Rule H3: the S low branch must be the only rest state for ≥ 97.5 % of unstressed trait draws. This lowered θ_S by
  0.098.
- Duration-aware thresholds: a 2.5 % false-positive rate per reference subject per 15 years.

After this, trait-mean subjects show no readout in 15 years (0/20 AD, MDE, manic) and spend no day on the S high
branch. The cost of H3, known before the outcome runs: **at the trait-mean rest state the S low branch now persists
for every m in [−3, 0], so loss of reward drive alone cannot produce a depressive episode.**

Calibration checks: unique fast and slow equilibria at trait means (36 starting states converge to within 1e-8); a
single 1-day standard stressor leaves 1.4 % of its threat and 1.2 % of its cortisol excursion on day +1; the rodent
protocols are reproduced exactly. Linear Hopf point of the reward controller: g_H = 1.365 (Model B 1.47).

## 3. Pre-registration (summary of PREREG.md)

Frozen file `frozen_params.json`, SHA-256 `aab626a6…a2a9c`. Criteria, in brief:

- **S1.1** threat stays above θ_N for ≥ 365 d after stress in some cells, while short or weak stress returns within 30 d.
- **S1.2** persistence carried by feedback: full-model return time ≥ 2× the feedback-cut null in some cell, and a second
  stable rest state within ±2 SD of a single trait.
- **F2.1–F2.3** (failures) P(MDD | AD) ≥ 0.95; order fixed by construction; counterfactuals change nothing.
- **S2.1** P(AD first | both) > 0.5 with CI excluding 0.5 (≥ 20 comorbid).
- **S2.2** an intervention lowers post-AD depression risk by ≥ 20 %, CI excluding 0.
- **S2.3** 0.05 ≤ P(MDD | AD) ≤ 0.95.
- **S3.1** above 1.1 g_H, ≥ 80 % of runs show both poles and ≥ 50 % of manias are followed by depression.
- **S3.2** below 0.9 g_H, ≤ 20 % of runs show both poles.
- **S3.4** pre-episode signatures: AUC(peak m) ≥ 0.7 and AUC(q) ≤ 0.3 or AUC(p) ≥ 0.7.
- **Global** the prototype fails as a unified account unless S1.1, S2.3 and S3.1 all hold without healthy instability.

## 4. Results

### 4.1 Simulation 1: stress dose × duration, stress removal, ablations

![Simulation 1](figures/sim1_stress_map.png)

*(a, b) Share of 150 sampled subjects meeting the AD and depressive readouts in each dose × duration cell. Both
readouts occur during the stress. (c) Threat output at the trait mean, u_c = 1 for 365 d, in all variants. (d) Decay
of excess sensitisation after the stress. (e) Nullcline of the threat loop at rest. (f) Number of stable rest states
over η and p_0 multipliers.*

**Threat output does not outlast the stress.** In all 42 cells and all 7 variants, the trait-mean subject's threat
output falls below θ_N on the first day after the stress ends. After a year at u_c = 1, N is 0.884 on the last stress
day, 0.155 on day +1, 0.087 on day +30 and 0.071 at rest. Among 150 sampled subjects, 3 (2 %) are above θ_N one year
after the stress in every cell. These are the same 3 who are above it with no chronic stress.

**Both readouts occur during the stress, and depression first.**

- The AD readout needs the stress itself to last ≥ 180 d. In the sampled population it is met by 41 % at
  u_c = 0.5 for 180 d, 94 % at u_c = 0.5 for 365 d and 98 % at u_c = 1 for 180 d.
- The depressive readout appears at lower doses and shorter durations: 28 % at u_c = 0.3 for 30 d, 75 % at
  u_c = 0.5 for 30 d and 96 % at u_c = 1 for 14 d.
- At the trait mean, S switches to its high branch 0–9 days after the stress starts. It switches back on the day the
  stress ends: no S-high day after offset in any variant, except 1 day with the GR loop.

**Sensitisation persists only through its calibrated decay constant.** q rises to 0.94 under u_c = 1. After offset,
its excess decays with a half-life of 31 d in the full model and 27 d in the feedback-cut null. The other variants:

| Variant | q half-life after offset |
| --- | --- |
| full model | 31 d |
| avoidance off | 31 d |
| p frozen | 29 d |
| GR loop on | 34 d |
| feedback-cut null | 27 d |

Feedback through avoidance, reserve and cortisol lengthens q's persistence by about 15 %. The rest is the 70 %
21-day retention set from Vyas et al. (2004).

**Sensitisation matters during the stress, not after it.**

- With q frozen, u_c = 1 drives N to 0.687 instead of 0.884.
- With q frozen, 180 days at u_c = 0.5 produce no S-high day (175 days in the full model).
- The literal synthesis placement of q gives N = 0.653 under u_c = 1 and no S-high day at u_c = 0.5 for 180 d.

**The threat loop has one stable rest state.** At the trait mean the quasi-steady nullcline crosses zero once, at
q = 0.19. At q = 0, the loop's gain (growth gained per unit q over the healthy decay rate) is 0.21; a second state needs
a gain above 1.

- **Single-trait scans.** A second stable rest state appears only for η × 3.36, well outside ±2 SD (× 1.49). None
  appears for ι, k_v or H_r up to × 64, or for p_0 down to 1/64.
- **Two-trait maps.** Bistable cells (0.3–4.8 %) lie at η ≥ × 3, mostly with p_0 raised. There the rest output falls
  below N_0, and the [N − N_0]_+ kink creates the second state. This is a threshold artefact of the drive, not the
  avoidance or reserve loop that the specification proposed.
- **GR loop.** At the end of a year of u_c = 1 it gives cortisol 5.0 instead of 2.4 and p = 0.56 instead of 0.79.
  It creates no lock-in at rest: the nullcline is unchanged, and threat returns on day +1.

| Criterion | Result |
| --- | --- |
| S1.1 dose-duration threshold of persistence | **Fails.** No cell persists, at the trait mean or in any sampled subject. |
| S1.2 persistence carried by feedback | **Fails.** The full model returns on day +1, as the null does. No bistability within ±2 SD. |
| S1.3 ablation directions | Hold trivially (every variant returns on day +1). q half-lives as listed above. |

Answer to the key question: neither. Threat output does not persist. Sensitisation persists for as long as its
rodent-calibrated decay constant allows. Feedback through avoidance, reserve and cortisol adds about 15 %.

### 4.2 Simulation 2: virtual population

![Simulation 2](figures/sim2_population.png)

*(a) Outcomes, counting depressive episodes of either polarity; U1.1 (section 5) for comparison. (b) Lag from AD onset
to the first depressive episode. (c) Order of onset across configurations. (d) Post-hoc mediation replays. (e) Three
example subjects. (f) Incidence by configuration.*

**Primary configuration, 1000 subjects × 15 years.**

| Outcome | Value |
| --- | --- |
| AD | 198 (19.8 %) |
| Unipolar MDD | 631 (63.1 %) |
| BD-like (≥ 1 manic readout) | 76 (7.6 %) |
| No readout | 305 (30.5 %) |
| AD and unipolar MDD | 176 |
| AD first / MDD first / same day | 51 (29 %) / 88 (50 %) / 37 (21 %) |
| P(AD first \| both) | 0.29 (Wilson 95 % CI 0.23–0.36) |
| P(MDD \| AD), pre-registered definition | 0.889 |
| AD subjects with any depressive episode | 198 / 198 (100 before AD onset, 98 within its 180-day qualifying run) |
| MDD without prior AD | 86 % of MDD subjects |
| P(AD later \| depression first) | 0.17 |
| Lag when AD comes first | median 3 d (IQR 2–7) |
| First AD / first MDE onsets within a stress epoch or 30 d after | 88 % / 92.5 % (these windows cover ≈ 7.6 % of person-days) |
| Depressive episode duration (unipolar) | median 32 d (IQR 19–70); 19 % ≥ 90 d; 1.2 % ≥ 1 y; 5.5 episodes per MDD subject |
| AD run length | median 242 d (IQR 204–319), the length of the epochs that produce it |
| AD outlasting its stress by ≥ 90 d | 17 subjects |

AD and depression are two readouts of the same stress epoch. The depressive readout (fold crossing, 14 d) is met
sooner than the anxiety readout (180 d), so depression usually comes first. "AD first" cases are those where both start
on the epoch's first days.

The pre-registered P(MDD | AD) = 0.889 is below the 0.95 failure line only because the 22 AD subjects without
unipolar MDD are BD-like. Each of them also had depressive episodes.

The **BD-like subjects** have higher reward gain (mean g 0.67 against 0.50; population maximum 0.94, below
g_H = 1.365), and 49 of 76 had a depressive episode first. Their manic readouts are rebound activations after
stress-induced depressions, not limit-cycle alternation.

Trait profiles: subjects with both disorders have lower reserve (p_0 0.92), higher tonic threat drive (ι 0.27) and
more chronic-stress days (520 against 238 in subjects with no readout).

**Time scales and fold placement** (500 subjects each, paired with the first 500):

- P(AD first | both) stays between 0.15 and 0.29 in every time-scale configuration: both ×3 0.23; both ×10 0.15;
  τ_p ×0.1, ×0.3, ×3, ×10, ×30 0.20–0.28.
- The order is therefore robust to the plasticity time scales, but in the wrong direction. Neither plasticity
  variable's persistence drives the onsets.
- Moving the sgACC fold back towards Model B's position makes the order more one-sided: half-way 0.06, Model B
  geometry 0.01. MDD incidence rises to 72 % and 82 %.

**Mediation.** The pre-registered version (intervene when AD becomes diagnosable, in subjects with no prior
depressive episode) matched no subject. Every AD subject was already depressed by then. The post-hoc version
(CHANGES.md #2) intervenes at AD onset in 50 subjects whose first depressive episode followed it:

| Arm | P(depressive episode after AD onset) | Paired difference vs control |
| --- | --- | --- |
| control (replay) | 1.00 (median latency 3 d) | – |
| cap threat output at its rest value | 0.10 (0.02–0.20) | −0.90 (−0.98 to −0.80) |
| restore reward exposure | 1.00 (latency 11 d) | 0.00 |
| both | 0.10 (0.02–0.20) | −0.90 |

In U1, depression around AD onset is carried by threat output acting on the sgACC population. The avoidance →
reward-loss route contributes nothing measurable.

| Criterion | Result |
| --- | --- |
| F2.1 every anxious subject depressed | Formally not triggered (0.889). In substance triggered: 198/198 AD subjects had a depressive episode. |
| F2.2 order fixed by construction | Not triggered: 455 MDD-only, 51 AD-first. |
| F2.3 counterfactuals change nothing | Not evaluable as pre-registered (n = 0). Post hoc, capping N changes the risk. |
| S2.1 AD first > 0.5 | **Fails** (0.29, CI 0.23–0.36). |
| S2.2 mediation ≥ 20 % | Not evaluable as pre-registered. Post hoc: −90 % for capping N, 0 for restoring reward. |
| S2.3 0.05 ≤ P(MDD \| AD) ≤ 0.95 | Formal pass (0.889); substantive fail (1.00 with any depressive episode). |
| Robustness to time scales | Robust: same side of 0.5 in all configurations, the wrong side. |

### 4.3 Simulation 3: bipolar alternation

![Simulation 3](figures/sim3_bd.png)

*(a) Noise-free extremes of m against g. (b) Example courses at g = 1.8. The shaded band is the slow-s run's
high-s periods; the fast-fold run (black) never reaches its high branch. (c) Days in each pole. (d) Median episode
durations. (e) Episodes per year. (f) Mean slow variables in the 90 days before bipolar and unipolar depressive
episodes.*

**Bifurcation.**

- The linear Hopf estimate is g_H = 1.365. Noise-free oscillation starts at g ≈ 1.35, both with the frozen fold and
  with the slow-s ablation, and at 1.25 with the fold at Model B geometry.
- The period is 31–34 d with the frozen fold. With slow s it grows from 32 to 90 d as g rises.
- Slow s stops cycling at g ≥ 2.25, and the Model-B-geometry fold at g ≥ 2.6. Both settle into a permanent depressed
  state.
- With the frozen fold, S never reaches its high branch in the noise-free cycle, even at g = 3 (m down to −1.3).

**Stochastic runs** (30 × 15 years per g; selected values):

| Variant | g | % days depressed | % days manic | dep:man | median MDE (d) | median mania (d) | episodes/yr | mania → depression |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| frozen fold, no stress | 1.6 | 0 | 24.5 | 0 | – | 10 | 8.8 | 0 % |
| frozen fold, no stress | 2.0 | 0 | 36.1 | 0 | – | 13 | 10.3 | 0 % |
| frozen fold, stress histories | 1.6 | 3.0 | 24.0 | 0.12 | 70 | 10 | 8.7 | 1 % |
| frozen fold, stress histories | 2.0 | 2.6 | 35.1 | 0.08 | 62 | 13 | 10.2 | 1 % |
| slow s (Model B), no stress | 1.6 | 34.8 | 16.9 | 2.07 | 23 | 10 | 10.7 | 75 % |
| slow s (Model B), no stress | 2.0 | 54.8 | 18.6 | 2.96 | 31 | 13 | 10.7 | 97 % |
| fold at Model B geometry, no stress | 1.6 | 32.1 | 26.7 | 1.21 | 18 | 11 | 14.9 | 62 % |
| fold at Model B geometry, no stress | 0.5 (healthy) | 1.9 | 0 | – | 16 | – | 0.4 | – |

Below the Hopf point:

- **Frozen fold, no stress.** Manic readouts at 0.41/yr (g = 1.0) and 2.0/yr (g = 1.2), with no depression.
- **Slow s.** Cycles noise-excited below the Hopf point: both poles in 60 % of runs at g = 1.0 and 100 % at g = 1.2.
- **Fold at Model B geometry.** Gives depressive episodes at the healthy gain. This is the healthy-population failure
  that rule H3 removed in calibration, now measured directly.

**Pre-episode signatures** (S3.4). Bipolar episodes: 385, from the frozen fold with stress histories, g > 1.05 g_H,
subjects with manic episodes. Unipolar episodes: 3442, from Simulation 2.

| Signature | Bipolar median | Unipolar median | AUC (bipolar > unipolar) |
| --- | --- | --- | --- |
| peak m in the 90 d before onset | 1.12 | 0.25 | 1.00 |
| p at onset | 0.92 | 0.77 | 0.81 |
| q at onset | 0.58 | 0.70 | 0.33 |
| N at onset | 0.30 | 0.36 | 0.30 |

The criterion is met. The test is weaker than it looks:

- For g above the Hopf point, m oscillates with amplitude ≈ 1, so a high m peak before any episode is nearly
  guaranteed.
- The p and q differences also reflect the samples. Bipolar runs use trait-mean subjects (except g), while unipolar
  episodes arise in subjects with lower p_0 and heavier stress.

With the fold at Model B geometry, the separation is complete: AUC 0.008 for q, 0.89 for p, 0.001 for N, 0.002 for
cortisol.

| Criterion | Result |
| --- | --- |
| S3.1 alternation survives (frozen fold) | **Fails.** No depressive episode without stress. With stress, 1–2 % of manias are followed by depression. |
| S3.2 no cycling below 0.9 g_H | Holds without stress (0 % of runs with both poles). Fails with stress histories (53–90 % at g 0.8–1.2), from stress-induced depression plus subcritical manic readouts (mania → depression 7–33 %). |
| S3.3 durations, ratio, frequency | Reported above; compared with benchmarks in section 6. |
| S3.4 signatures | Met (AUC 1.00 for peak m, 0.81 for p), with the caveats above. |
| Slow-s ablation | Passes S3.1 for g ≥ 1.5 (both poles in 100 % of runs, mania → depression 60–97 %). Fails S3.2. |

**Global criterion.** Not met. S1.1 and S3.1 fail at the frozen parameter set, and S2.3 holds only formally.

## 5. Post-hoc changes and the diagnostic variant U1.1

Two entries in CHANGES.md; U1 was not modified.

**#2 (analysis change).** The post-hoc mediation analysis reported in 4.2.

**#1 (model change, U1.1).** η × 3, logged before any Simulation 2 or 3 result of U1 was seen. The purpose was to ask
whether the rest of U1 would turn persistent anxiety into later depression if anxiety did persist. U1.1 is
target-informed for target 1 and breaks the morphology constraint (η·q(10 d) = 0.95 instead of 0.30), so its results
are a diagnostic, not a prediction.

1. **The healthy population changes.** About 30 % of unstressed reference subjects sit in the anxious state, pushed
   there by everyday hassles (reference N: mean 0.33, SD 0.31, bimodal). The frozen percentile rule then puts
   θ_N = 0.874, the anxious level itself. Rule H3 needs a sgACC shift of 0.346 (U1: 0.098). The trait-mean subject
   remains monostable and shows no readout.
2. **Simulation 1 under U1.1.**
   - Against its own threshold, threat returns on day +1 in every cell.
   - Against U1's threshold (0.266), 57 of 150 sampled subjects (38 %) are above it one year after the weakest stress
     (0.1 × 7 d). The count rises to 66 (44 %) after u_c ≥ 0.2 for 30 d and stays there for every stronger cell.
   - Chronic stress therefore adds lasting anxiety in 9 subjects (6 %). The rest is trait plus hassles.
   - At the U1.1 nominal values, raising η further gives a single anxious rest state, not bistability. The bistable
     window in η is narrow compared with a 20 % trait spread.
3. **Simulation 2 under U1.1** (1000 subjects).

   | Outcome | Value |
   | --- | --- |
   | AD / unipolar MDD / BD-like | 187 / 713 / 87 |
   | P(AD first \| both) | 0.19 (34/178) |
   | P(MDD \| AD) | 0.95 (F2.1 met); every AD subject had a depressive episode |
   | Lag when AD comes first | median 12 d (IQR 2–33) |
   | Post-hoc mediation (n = 34): cap N | 0.38 (paired difference −0.62, CI −0.76 to −0.47) |
   | Post-hoc mediation (n = 34): restore reward exposure | 0.00 (paired difference −1.00) |

   Once threat output stays high, avoidance → reward loss carries the whole effect. Capping N helps less because
   subjects whose rest state is anxious have a high cap.

A threat loop strong enough to be bistable did not produce anxiety before depression. It produced trait-determined
anxiety, reached by everyday hassles, followed by avoidance-driven depression.

## 6. Comparison with the held-out benchmarks

`notes/benchmarks.md` was opened after all U1 and U1.1 runs had finished. Rows that served as calibration
constraints are not held out: Vyas 2002/2004 and Radley 2004/2005 (benchmark rank 9). The benchmark file confirms the
−20 % apical-length value used for χ_p.

| Benchmark (source) | Held-out value | U1 | Verdict |
| --- | --- | --- | --- |
| Cortisol during and after chronic stress (Stalder 2017) | +43 % ongoing; −9 % (n.s.) after; −17 % in AD | +48 % after a year at u_c = 0.3; baseline after offset; high (not low) during U1's stress-bound AD | During/after: right direction. In AD: wrong sign |
| Cortisol under continuing stress (Miller 2007) | declines with time | rises (2.0 → 2.3 over 120 d as q builds) | Wrong |
| Persistence of AD (Bruce 2005) | chronic for years in most cases | ends with the stress; 17/198 outlast it by ≥ 90 d | Wrong |
| Stress → onset hazard (Melchior 2007; Kendler 1999) | RR ≈ 2 for MDD or GAD; OR 5.6 for MDD in the month of an event | ≈ 150 for first depressive onsets in stress windows (approximate) | Right direction; 25–75× too strong |
| Delayed amygdala change after one stressor (Mitra 2005) | rise 10 d later | immediate rise, then decay | Not reproduced (no mechanism) |
| Order of onset (Lamers 2011; Moffitt 2007) | anxiety first 57 %, depression first 18 %, together ≈ 25 % (clinical); GAD + MDD ≈ ⅓ each (prospective) | 29 % / 50 % / 21 % | Wrong against the clinical cohort; depression-first excess against the prospective one |
| Bidirectional risk (Jacobson & Newman 2017) | OR ≈ 2.7 each way | AD → depression in 100 % (unbounded); depression → later AD 0.17 against 0.20 base (≈ 1) | Wrong (asymmetric, extreme) |
| Long-lag cross-risk (Kessler 2008) | significant > 10 y after onset | AD-first lag median 3 d | Wrong |
| Avoidance mediation (Jacobson & Newman 2014) | partial | U1 none; U1.1 total | Wrong in both versions |
| Shared liability (Kessler 2011) | most comorbidity via a common factor | comorbidity carried by the shared stress input | Consistent (qualitative) |
| MDE duration (Spijker 2002) | median 3 months; 20 % not recovered at 24 months | median 32 d; 1.2 % ≥ 1 y | ≈ 3× too short; no chronicity |
| Cumulative depression incidence (Beesdo 2007) | 27 % over 10 y (ages 14–34) | 63 % over 15 y | ≈ 2× too high (input amplitudes were not calibrated to human exposure) |
| Kindling (Kendler 2000) | stress effect falls with each episode | no mechanism | Not reproduced |
| Age of onset (Kessler 2005; Solmi 2022) | anxiety 11–17 y vs mood 30 y | stationary adult model | Not testable |
| BD-I time in each pole (Judd 2002; Post 2003) | depressed ≈ 3× manic (31.9 % vs 8.9 %) | frozen fold: no depression; slow s: 2.1 at g = 1.6, 3.0 at g = 2.0 (73 % of days ill, against 47 %) | Wrong at the frozen fold |
| BD-I episode duration (Solomon 2010) | MDE 15 wk, mania 7 wk | mania 9–13 d; slow-s MDE 23–31 d | 3–5× too short |
| BD episode rate (Solomon 2010; Kupka 2003) | 0.4/y; 16 % rapid cyclers | 5–10/y above the Hopf point; essentially all rapid cyclers | 12–25× too frequent |
| Mania → depression share of cycles (Koukopoulos 2013) | 14.6 % | frozen fold 1–2 %; slow s 60–97 % | Wrong (too rare or too regular) |

U1 reproduces the direction of the stress effect on onset, the during/after cortisol pattern (which follows from
choosing a stable HPA axis) and comorbidity through a shared input. It misses every quantitative held-out target it can
be tested against. The BD time-scale failures are those already documented for Model B (`../probes/REPORT.md`, P2–P3).

## 7. What this says about feasibility

**What works**

- **The architecture is implementable and numerically sound.**
  - The fast circuit is solved at its branch-tracked fixed point: Newton is accepted only on the same stable branch,
    otherwise the fast dynamics are relaxed. It matches pure relaxation to 5·10⁻⁷.
  - A slow step of 0.2 d agrees with 0.05 d to within 1 % on the statistics used.
  - 1000 subjects × 15 years run in about 20 minutes on 16 cores.
- **The no-target protocol is workable.** Every parameter was set by a rule from rodent remodelling kinetics, acute
  physiology, inherited healthy circuits or the healthy population, before any outcome was computed. The calibration
  reproduces its constraints exactly. Healthy failures were caught and fixed before freezing, and the fixes are
  logged.
- **The reward controller keeps Model B's Hopf bifurcation** (g ≈ 1.35). With Model B's slow s as the depressive pole,
  it keeps Model B's alternation.
- **Matched counterfactual replays are cheap and decisive.** They identified which pathway carries depression in each
  version: threat output in U1, avoidance in U1.1.
- **Within-stress sensitisation has a measurable role:** it turns moderate stress into a depressive switch.

**What fails**

1. **Chronic stress → persistent anxiety.** Rodent-constrained sensitisation (≈ 30 % more BLA-relayed drive) gives a
   threat-loop gain of 0.21 at rest; bistability needs about 3.4× more.
   - The proposed maintenance loops (avoidance, reserve, cortisol) need excess threat output to act. Once the stress
     stops, that excess is close to zero, because the threat population rests near the foot of its sigmoid
     (Model B's healthy amygdala rate, 0.058).
   - The persistence that does exist is the decay constant that was put in.
2. **Anxiety → depression.** In U1 this is a same-epoch cascade lasting days, and depression usually comes first.
   - The order is set by the readout durations (14 vs 180 days) and by the distance to the sgACC fold, not by the
     plasticity time scales. Changing τ_p/τ_q from 0.1 to 30 moved P(AD first) only within 0.15–0.29.
   - The synthesis assumed the order would follow the time-scale ratio. That assumption does not hold in this
     structure.
3. **Depressive and manic periods in BD.** A single fast sgACC fold cannot serve both the healthy population and the
   bipolar pole.
   - At Model B's position, 34 % of unstressed subjects sit on the depressive branch at rest, and healthy subjects have
     depressive episodes.
   - Moving the fold far enough for 97.5 % to be healthy makes it unreachable by loss of reward drive, so bipolar
     subjects have mania only.
   - Model B's slow s restores alternation, but it cycles below the Hopf point. It also keeps Model B's episodes 3–5×
     too short and 12–25× too frequent.
4. **The converse fragility (U1.1).** Once the threat loop is bistable, everyday hassles fill the anxious state
   (30–38 % of unstressed subjects). Stress dependence disappears, and the healthy-percentile readout rule breaks.

**What is fragile or unconstrained**

- **The input scale.** Human chronic stress is expressed as a fraction (median 0.3) of rodent immobilisation. Nothing
  constrains that mapping, and it sets incidence (63 % MDD, about 2× the held-out value).
- **Other unconstrained values:** the sign and size of w_PN, k_e, the 50/50 split of q decay, the trait spread and
  independence, and the readout rules. In particular, the healthy-percentile rule is self-defeating when the anxious
  state is common.
- **The two remodelling magnitudes** (30 % BLA, 20 % mPFC) were not read from the full texts in this session. The
  benchmark file confirms the 20 %.

**What would be needed next**

1. **A threat-maintenance mechanism whose gain does not vanish at the healthy operating point.** One option is
   sensitisation of a tonic drive term, or context-generalising fear learning in place of the [N − N_0]_+ drive. It
   should be constrained by independent human data, such as sustained (BNST-type) threat responses after chronic
   stress.
2. **A stress-dose nonlinearity that separates everyday hassles from chronic stress.** For example, cortisol-gated or
   Hill-type plasticity, constrained by rodent dose–response data (mild against severe protocols). Without it,
   persistence and stress dependence are mutually exclusive in this loop (U1 against U1.1).
3. **Decouple the healthy margin of the depressive switch from the bipolar route.** Either a slow sgACC variable fed
   by threat and reserve (Model B's s plus inputs, as in the Fable proposal), or a correlated trait structure. The
   healthy population cannot carry independent 20 % spreads on every trait when the fold is close.
4. **Matched or continuous readouts.** The 180-day against 14-day asymmetry by itself decides the order of onset.
5. **Independent measurement of the reward-adaptation time constants.** Model B's 3 and 15 days give episodes that are
   too short and too frequent. Slowing them to fit clinical durations would be fitting.
6. **Developmental inputs** for the onset-age benchmarks.

The prototype answers the feasibility question in the narrow sense: a unified slow–fast model can be built, frozen
and tested without target data in about a week. In the substantive sense the answer is negative for this structure.
With non-target constraints it predicts stress-bound states, not the three target phenomena. The failures point to
specific missing mechanisms (items 1–3), not to the parameter values. Each needs its own independent data before a
second, again frozen, version is worth testing.

## 8. Notes on the run

- **Runtime on 16 cores.**
  - Calibration: about 5 min per pass (3 passes).
  - U1 Simulations 1, 2 and 3: 7, 18 and 21 min.
  - Post-hoc mediation: 2 min.
  - U1.1 re-derivation and runs: about 25 min.
- **Outside the prototype folder.** Nothing was modified there. One early exploratory script
  (`/tmp/u1_probe_inherit.py`, used to read Model B's and the MDD model's healthy values) imported `wc_mdd.py` without
  disabling bytecode, which wrote `mdd/simulations/__pycache__/` at 10:07. The probes report noted it, and the
  directory is no longer present. All later imports disabled bytecode writing.
- **Seeds.** Calibration reference population 1000–1009; Simulation 2 2026 + chunk; Simulation 3 7000 + 100·g index
  + 17·condition; Simulation 1 traits 11; H3 draws 31.
