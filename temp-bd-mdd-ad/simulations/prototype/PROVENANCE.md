# Parameter provenance, Model U1

Rendered from `frozen_params.json` (SHA-256 in PREREG.md) by `write_provenance.py`. Every value was set by `calibrate.py` from the rule in the third column before any outcome simulation was run. No value was chosen to obtain an order of onset, a lag, a DSM duration, an AD → MDD conversion rate or a bipolar episode statistic.

| Parameter | Value | Constraint / source | Why / note |
| --- | --- | --- | --- |
| **Fast circuit** |  |  |  |
| β, θ (all populations) | 4, 0.5 | Model B transfer function F(x) = 1/(1+e^(−4(x−0.5))) | inherited; same units as Model B |
| N\*, P\*, S\*, V\*, D\* (baseline rates) | 0.0576, 0.295, 0.12, 0.2, 0.247 | Model B healthy fixed point: Amy, HR, SG, VS, VTA (computed from model_b.py) | healthy operating point; biases solved so the stress-free baseline sits here |
| w_NP | 1.5 | Model B w_reg (HR ⊣ Amy) | regulation of threat output |
| w_PN | 0.5 | sign: acute stress impairs prefrontal function (Arnsten 2009); magnitude: declared default | unconstrained; Model B and the MDD WC model have the opposite (excitatory) sign at healthy levels |
| θ_N | 0 | declared rule: all tonic excitation of N is BLA-relayed (carried by ι) | removes one free bias |
| w_NN | 0.1366 | total static loop gain of N at baseline = net amygdala loop gain of the healthy MDD WC model (0.165) | N–P loop already supplies most of it, so w_NN is small |
| ι (trait nominal) | 0.2361 | solves N = N\* at baseline | with θ_N = 0 |
| k_u | 0.4167 | standard stressor (u = 1) drives N to N_std = 0.5 at baseline | declared: half-maximal, non-saturating threat response to the rodent standard stressor |
| θ_P | 0.3112 | solves P = P\* |  |
| w_SN | 0.35 | Model B Amy → SG weight |  |
| w_SP | 0.315 | w_SN × (dlPFC⊣ACC / AMY→ACC) of the MDD WC model = w_SN × 0.90 | relative strength of top-down inhibition of sgACC |
| w_SS, w_SD | 0.9917, 0.6271 | with θ_S = 0.1112: S = S\* at m = 0 and the S low/high branches end at Model B's slow-s fold positions in m (-0.2546 / -0.1621; reproduced -0.2546 / -0.1621) | transplants Model B's sgACC hysteresis onto the fast S fold. Risk: Model B's s was designed with BD alternation in view |
| θ_S | 0.01345 (= Model B geometry − 0.09774) | H3: the S low branch is the only rest state for ≥ 97.5 % of unstressed trait draws (smallest shift that achieves it) | calibration pass 2. Consequence: at the trait-mean rest state the S low branch persists for every m in [−3, 0] (no fold reachable by loss of reward drive alone; a fold at m = −0.255 under Model B's geometry) |
| w_VS, κ, w_DS | 0.5, 1.5, 0.6 | Model B w_SV, κ, w_SD |  |
| k_R | 0.5 | sum of Model B's dopamine-gated inputs to VS (0.25 + 0.25) |  |
| w_DV | 0 | Model B has no VS → VTA edge | calibration pass 2 (pass 1 used an unsourced 0.25, which raised dD*/dm to 1.09 and put the Hopf point at g = 1.11) |
| θ_V, θ_D | -0.4366, 0.2936 | solve V = V\*, D = D\* at baseline |  |
| **Avoidance** |  |  |  |
| v_0 | 0.05 | healthy avoidance small (task constraint) | declared 5 % |
| k_v (trait nominal) | 2.944 | v = 0.5 when threat is at the standard-stressor level (n = 1) | declared anchor |
| E_safe | 1 | normalisation |  |
| **HPA (stable)** |  |  |  |
| h_0 | 2.148 | daily-mean cortisol F = 1 at baseline | normalisation |
| ρ_F, ρ_P | 1, 0.5 | declared defaults: cortisol feedback halves drive at baseline; regulatory (hippocampal/PFC) inhibition of PVN | unconstrained magnitudes |
| k_F | 2 | standard stressor (u = 1, n = 1) doubles daily-mean cortisol (F = 2) | rodent restraint raises corticosterone several-fold for hours; daily mean ≈ 2× (declared estimate); u and n weighted equally |
| H_r (trait nominal) | 1 | normalisation of HPA reactivity |  |
| GR ablation: γ, k_R0, k_Rd, k_deg, K_F | 6/d, 0.06, 0.02, 0.2, 0.5 | MDD report Model 4 (γ = 0.25/h) | cortisol scale: F = 1 ↔ Model 4 daily mean 0.15; R_ref = 2.777 |
| **Plasticity (rodent kinetics, no time scaling in the primary run)** |  |  |  |
| τ_q | 1 | time-scale multiplier; primary 1 (rodent days = human days), sensitivity 3 and 10 | declared scaling rule |
| α_q | 0.0624 | under daily standard stress q reaches 90 % of its stressed level in 14 d | Vyas et al. 2002/2004: BLA hypertrophy builds within 10 d of immobilisation; 14 d = middle of the 10–21 d window |
| η (trait nominal) | 0.4031 | η·q(10 d of u = 1) = 0.3: BLA-relayed drive +30 % after 10 d CIS | order of magnitude of the reported BLA dendritic/spine increase (Vyas 2002; Mitra et al. 2005); see note 1 |
| λ_q = β_q E p P + ε_q at rest | 0.02209 | retention of q 0.7 21 d after 10 d stress (full model, with its own feedback) | Vyas et al. 2004: hypertrophy persists 21 d. 70 % = the fastest decay still called 'persistent' (conservative for the feedback hypothesis) |
| ε_q, β_q | 0.01105, 0.03938 | healthy decay split 0.5/0.5 between passive decay and experience-dependent extinction | declared neutral prior |
| τ_p | 7 | reserve recovers within ~21 d of rest (3τ) | Radley et al. 2005 |
| χ_p | 0.1974 | p = 0.8 p_0 after 21 d of daily standard stress | Radley et al. 2004/2005: ~20 % apical dendritic retraction in mPFC after 3 weeks restraint; see note 1 |
| **Reward controller (Model B healthy values)** |  |  |  |
| τ_m, τ_a, k_a | 3 d, 15 d, 2 | Model B | allowed constraint |
| g (trait nominal) | 0.5 | Model B healthy g (below the Hopf point) | U1 linear Hopf point g_H = 1.365 |
| ξ: τ, σ | 10 d, 0.12 | Model B life-event OU process |  |
| k_e | 1 | declared unit weight (same scale as Model B's life-event input ξ) | unconstrained |
| **Slow-s ablation (Model B's s)** |  |  |  |
| τ_s, w_s, θ_s, w_ms | 4, 5.5, 4, 6 | Model B healthy |  |
| S self-weight, s → S weight | 0.35, 0.8 | Model B SG self-weight and s → SG weight | θ_S re-solved for S\* |
| **Traits and inputs (declared distributions)** |  |  |  |
| trait spread | sdlog 0.2 | all six traits log-normal, median = nominal, independent | generic prior (CV ≈ 20 %); not chosen for any outcome |
| hassles | OU mean 0.05, SD 0.05, τ 2 d, clipped ≥ 0 | everyday hassles ≈ 5 % of the rodent standard stressor | declared |
| chronic-stress epochs | Poisson 0.2/yr; duration log-normal median 90 d (sdlog 0.7); amplitude median 0.3 (sdlog 0.5) | declared prior: one chronic stressor per 5 years, lasting 1–12 months, at a fraction of the rodent standard stressor | declared before any run |
| reward availability R | OU mean 1, SD 0.1, τ 10 d | declared |  |
| **Readouts** |  |  |  |
| θ_N, θ_D | 0.2656, 0.7118 | in 1000 unstressed (hassles only) reference subjects over 15 years: 97.5th percentile across subjects of the highest level held for the episode duration (N: 180 d; D: 7 d with S low), i.e. a 2.5 % false-positive rate per subject per 15 years | calibration passes 2–3. Daily 97.5th percentiles (pass-1 rule) would be 0.2993, 0.5251; with the daily rule every trait-mean subject met the manic readout |
| θ_V | 0.03969 | 2.5th percentile of daily V in the same reference population | level qualifier of the depressive readout |
| S branch | S > 0.5 | midpoint between the two S branches | branch membership, not a tuned level |
| durations | AD 180 d, MDE 14 d, manic 7 d | DSM measurement rules | readout definitions only; no time constant was set from them |

## Calibration checks (results/calibration_report.json)

- Rodent protocols reproduced: q after 10 d = 0.744 (η·q = 0.300); q retention 21 d after = 0.700; p after 21 d stress = 0.800, after 21 d recovery = 0.981; q under continuous stress (120 d) = 0.940.
- Single 1-day standard stressor (trait mean, from rest): fraction of the peak excursion left on days +1..+3: N 0.014, 0.013, 0.012; cortisol 0.012, 0.011, 0.010.
- Unique stable state at trait means: spread of final states from 36 starts, u = 0: {"N": 0.0, "S": 0.0, "q": 0.0, "p": 0.0, "m": 0.0}; u = hassle mean: {"N": 0.0, "S": 0.0, "q": 0.0, "p": 0.0, "m": 0.0}.
- Fast fixed point unique at baseline (spread from 200 random starts): 3.47e-16 (u = 0), 6.66e-16 (u = 1).
- Healthy trait-mean subjects with everyday hassles, 15 years: {"n_subjects": 20, "any_AD": 0, "any_MDE": 0, "any_MAN": 0, "S_high_days_frac": 0.0, "N_above_thr_frac": 0.0, "m_sd": 0.11861157417297363, "m_min": -0.4230737090110779}.
- Reference population readout rates (by construction of the percentiles some subject-days exceed the thresholds): {"AD": 0.025, "MDE": 0.06, "MAN": 0.025, "S_high_frac": 0.025522374429223744}.
- Linear Hopf point of the reward controller at trait means: dD\*/dm = 0.879, g_H = 1.365 (Model B: dVTA\*/dm = 0.747, Hopf 1.47).

## Departures from the synthesis formulae, decided before any outcome run

1. **Placement of q.** The synthesis's reduced equation puts q only on N's self-recurrence, I_N = w_NN(1 + ηq)N + .... With the inherited loop gain, w_NN·N\* ≈ 0.01, so q would have almost no effect. Sol's full-model equation puts q on the BLA → BNST channel, which carries the threat inputs. The reduced form used here is I_N = (1 + ηq)(w_NN N + k_u u + ι) − p w_NP P + θ_N. The literal form is kept as an ablation in Simulation 1.
2. **Units of n.** u is in standard-stressor units. Threat output is converted to the same units, n = [(N − N_0)/(N_std − N_0)]_+, so that u + n (q drive) and the HPA drive add commensurable quantities.
3. **Avoidance anchor.** σ(k_v(N̄ − N_0)) would give 50 % avoidance at baseline. The implemented form is v = 1/(1 + exp(c_v − k_v n)) with v(0) = v_0 = 0.05.
4. **References.** N_0, N_std and F_0 are population values at the stress-free baseline (trait means). D_0 and R_e0 are each subject's own values at rest (hassles at their mean, m = a = 0), so m = 0 is each subject's equilibrium.
5. **HPA** is a quasi-steady algebraic daily mean, because CRH, ACTH and cortisol time constants are far below one day. In the GR ablation the GR level is dynamic and scales the cortisol feedback.
6. **Numerics.** The slow step is 0.2 d (calibration 0.1 d). The fast solver is Newton from the previous fixed point, accepted only when the result is a stable fixed point within 0.05 of the previous one; otherwise the fast dynamics are relaxed from the previous point (branch tracking). Checked against pure relaxation: identical to 5e-7. Statistics at dt = 0.2 agree with dt = 0.05 to within 1 % (days on the S high branch, days with D above 0.35).

## Calibration iterations (before freezing; no outcome simulation had been run)

- Pass 1 (w_DV = 0.25, daily-percentile thresholds, theta_S from Model B fold geometry) failed two healthy checks: 20/20 trait-mean subjects met the manic readout in 15 years, and 38 % of unstressed sampled subjects had the S high branch at rest (p0 trait, via N and P). No outcome simulation had been run.
- Pass 2: w_DV = 0 (Model B has no VS -> VTA edge); H3 rule shifts theta_S; duration-aware thresholds over a 5-year reference window. Check: 1/20 trait-mean healthy subjects met the manic readout in 15 years.
- Pass 3: reference window lengthened to 15 years (the analysis horizon), so the 2.5 % false-positive rate per subject applies to the 15-year runs.
- Correction to the pass-1 note: 38 % came from a 120-subject diagnostic; the 2000-draw H3 check gives 34 %.
- H3 result: fraction of 2000 unstressed trait draws with a unique low S state at rest: 0.657 before, 0.975 after (θ_S lowered by 0.0977).

Note 1. The 30 % (BLA) and 20 % (mPFC) remodelling magnitudes are taken as round values; see REPORT.md for the check against the papers.
