# One model for BD, MDD and anxiety disorder: a design proposal

Fable design sub-agent, 2026-11-24. Sources: `notes/model-inventory.md`, the five design documents in `notes/sources/`, `../mdd/simulations/wc_mdd.py`, `../bpd/simulations/model_b.py`. A scratch check of the slow core (not kept) is described in section 8.

## 0. Position

The three existing models answer three different questions on three different time scales: the MDD Wilson–Cowan network explains why a negative state persists for seconds, Model B explains why mood alternates over days, the panic circuit explains why an attack ignites in a minute. None has a variable that lives for months. The three target phenomena (stress → anxiety disorder, anxiety disorder → MDD, mania ↔ depression) are all slow, so the unifying model has to be a **slow model of physiology and plasticity in which the circuit is a readout and a coupling element, not the object being simulated**. Stitching the three circuits into one 30-node network would add nodes, units and parameters without adding a single slow variable, and would still produce episodes lasting seconds. The proposal below keeps one merged fast circuit, but moves all the explanatory dynamics into a slow layer of eight variables.

## 1. Architecture

Three layers, separated by time scale and coupled in both directions.

**Layer 1, fast circuit (milliseconds–seconds).** Twelve Wilson–Cowan E/I regions: AMY (BLA+CeA), BNST, AI, dACC, sgACC, vmPFC, lPFC (regulatory and valuation pools sharing one inhibitory pool, as in Model B's hub), HPC, MDT, VS, VTA, and a lumped arousal output ARO (PVN + LC + brainstem). Reused: the WC unit, sigmoid, time constants and 36 edges of `wc_mdd.py`; Model B's hub split, VTA, dopamine gain λ = 1 + κ·VTA, and HIP×TH gating of VTA; the anxiety document's CeA→BNST, BNST→PVN, vmPFC ⊣ AMY, dACC ↔ AMY edges (interactions 3, 4, 9, 12). New: BNST and ARO nodes; the WC inhibitory-target convention is used for every top-down edge so that prefrontal regions can actually suppress AMY and sgACC (the main failure of the BD report's Hopf model). The fast circuit is **never co-simulated with the slow layer**; it supplies three functions of the slow state, tabulated or solved online:

- VTA*(x): steady VTA rate (reward drive, as in Model B);
- Θ(x): steady CeA/BNST → ARO output (threat tone to the HPA axis);
- P_neg(x): probability that a standard 0.5 s amygdala event leaves the ACC–AMY–AI–vmPFC loop in its self-sustaining state within the next 8 s, estimated by the MDD model's persistence protocol with noise.

**Layer 2, slow physiology (hours–weeks).** Reused from the MDD report's Model 4: cortisol F and glucocorticoid receptor level R (CRH and ACTH collapsed to quasi-steady state). Reused from Model B: reward drive m, adaptation a, sgACC excitability s. The stress input to the HPA axis is no longer a free parameter but the sum of external stress σ(t) and the circuit's own threat output Θ.

**Layer 3, slow structure (weeks–months).** Two new variables: b, BLA dendritic excitability (gain on AMY recurrent excitation c_EE and on AMY→BNST), and h, prefrontal–hippocampal reserve (gain on every V edge from lPFC and vmPFC and on HPC output). Both are driven by cortisol above a threshold (Vyas et al. 2002, 2004; McEwen 2007), with b faster to build and slower to recover than h, the asymmetry Vyas et al. 2004 report (BLA hypertrophy persisted 21 days after stress ended, CA3 atrophy did not).

Slow state x = (F, R, m, a, s, b, h) plus an Ornstein–Uhlenbeck life-event process ξ. Sketch of the equations (time in days; φ is a logistic function; all gains dimensionless):

```
HPA:        F  = F_ss(R, σ(t) + w_T Θ(x))                 quasi-steady cortisol, Model 4 form
            dR/dt = γ [ k_R0 (1+u) − k_Rd R − k_deg F⁴/(K_F⁴+F⁴) R ]
Structure:  τ_b db/dt = φ(β_b (F − F_0)) − b              τ_b ≈ 15–20 d build, τ_b⁻ ≈ 60 d decay
            τ_h dh/dt = 1 − φ(β_h (F − F_0)) − h          τ_h ≈ 90 d
Reward:     τ_m dm/dt = −m + g (VTA*(x) − VTA_0) − a + ξ   Model B
            τ_a da/dt = k_a m − a
Cingulate:  τ_s ds/dt = φ(w_s s − θ_s − w_ms m + w_bs b − w_hs h + w_Fs (F − F_0)) − s
Circuit:    c_EE,AMY = c⁰(1 + κ_b b);  V_lPFC→·, V_vmPFC→· ∝ h;  W_HPC→· ∝ h;
            P_AMY ∝ −κ_s s on sgACC/AMY (Model B's s acting on the WC loop)
```

Three loops close across layers: (i) threat loop, Θ → F → b, h → Θ; (ii) reward loop, m → VTA* → m (Model B); (iii) cingulate switch, s is pushed on by low m (BD route) and by high b, low h, high F (stress route), and once on suppresses VTA*, pulling m down further. Nothing in the equations names "anxiety disorder", "MDD" or "mania"; those are readouts: anxious if Θ > Θ_c at rest, depressed if s > 0.5 and P_neg > 0.5, manic if s ≤ 0.5 and m > m_c.

Time scales: circuit 10 ms–10 s; F hours (resolved at the daily mean plus a circadian factor if dexamethasone tests are wanted); R, m, s days; a, b weeks; h months; a simulated life 10–20 years at Δt = 0.05 d, which is ~10⁵ slow steps, each needing a fixed-point solve of the fast circuit (~10 ms), so about 20 minutes per virtual subject, or seconds with tabulation over (b, h, s, m).

## 2. How each target emerges

**Chronic stress → anxiety disorder.** Loop (i) is a slow positive feedback: stress raises F, F above F_0 raises b and lowers h, both raise the circuit's resting threat output Θ, and Θ feeds the PVN. Combined with the GR loop of Model 4 (high F degrades R, weakening negative feedback) this gives a second stable slow state with high F, low R, high b, low h and high Θ. Persistence after stress stops is carried by **b and R**: the external drive σ returns to baseline but the circuit's own Θ now supplies the drive that keeps F high. The slow variables, not the fast circuit, are the memory. The threshold is a dose × duration surface: brief intense stress cannot move b far enough because τ_b limits its rise (the scratch check in section 8 reproduced this: 2.0× stress for 90 days switched the loop, 2.5× for 21 days did not). Anxiety, not depression, appears first because the anxious attractor needs only b high; P_neg and the s switch additionally need h low, and h is the slowest variable.

**Anxiety disorder → MDD.** Inside the anxious state three things happen on the months scale without any new input. h keeps falling (cortisol remains high), so top-down inhibition on AMY and sgACC weakens; the MDD model's necessary conditions, high AMY excitability and weak control, are met once b is high and h has dropped, and P_neg rises from near 0 towards the MDD model's 0.98. Chronic AMY → sgACC drive and cortisol push s across its threshold (w_bs, w_hs, w_Fs terms); s on suppresses VTA*, m falls below baseline, reward response blunts (the MDD model's separate reward axis now has a cause). The order of onset and the lag are set by τ_h versus τ_b and by the distance of s from threshold, so a virtual population should show anxiety preceding depression in most comorbid cases with a lag of months to years. This matches the epidemiological order (anxiety disorders precede MDD in roughly two thirds of comorbid cases; Kessler et al. 2003, Lamers et al. 2011) but **that ordering is not a fitted quantity**; it is a consequence of the rodent-derived kinetics and would fail if τ_h had to be shorter than τ_b to fit anything else.

**Mania and depression in BD.** Unchanged from Model B: when the reward loop gain g exceeds ~1.5 the euthymic point of (m, a) loses stability (Hopf), m runs up into mania, adaptation overshoots, m crashes below baseline, s switches on, depression follows. What the unified model adds is that the depressive pole of BD and unipolar MDD use the **same** s switch and the same circuit readout, but reach it by different paths: BD via low m with b low and h normal, MDD via high b and low h with m falling second. This gives a testable difference in the slow signatures (cortisol and amygdala excitability high before unipolar episodes, reward drive high before bipolar depressive episodes) and lets stress interact with cycling (Θ raises F, F raises s drive, so stressed BD subjects spend longer depressed, as Model B's stress parameter already shows). Model B's known defect (episodes too short, ratio too small) is a τ_a and w_ms problem, and the unified model inherits it unless a slower structural process (h) also enters the s equation, which it does; whether that lengthens depressive episodes to months without breaking the MDD route is one of the three first simulations.

## 3. What "not trained on them" means

Parameters are partitioned into three groups with different provenance; only the first two are tuned.

| Group | Parameters | Fixed from | Never touched after |
| --- | --- | --- | --- |
| A. Healthy fast circuit | WC weights, Model B hub and VTA weights, new BNST/ARO edges | Healthy resting activity and FC targets already used in the two design documents; the acute ignition order NTS → insula → amygdala → brainstem (anxiety Model 2) | yes |
| B. Slow kinetics | HPA constants (K_1, K_2, k_deg, γ; Model 4), τ_b, τ_h, β_b, β_h (rodent chronic-stress morphology scaled to human months; Vyas 2002, 2004; McEwen 2007), τ_m, τ_a, τ_s (Model B) | Acute physiology and recovery curves in their own domain: cortisol response to a single stressor, dexamethasone suppression in health, GR down-regulation kinetics; dendritic change after 10 and 21 days of stress and 21 days of recovery | yes |
| C. Trait vector | g (reward gain), k_R0 (GR synthesis), κ_b (BLA plasticity), h_0 (baseline reserve), interoceptive gain | Sampled from log-normal distributions; **not** chosen per diagnosis | n/a |

Operationally: no number from an anxiety-disorder, MDD or BD cohort enters groups A or B. The MDD document's ten literature changes are used only as a **check** that the end state of the stress route reproduces their direction (AMY/ACC excitability up, top-down down, HPC output down, reward down), not to set them. Held-out tests, in order of strictness:

1. Existence: a stress dose × duration surface beyond which Θ stays high after stress offset, with a region of the trait space in which the healthy state is also stable (bistability, not permanent anxiety). Falsified if no group-B parameter set in the rodent-plausible range gives both.
2. Order and lag: in a virtual population, P(anxiety first | both) > 0.5 and median lag of months to years. Falsified if the order is 50/50 or reversed, or if it flips under ±30% changes in τ_h.
3. BD statistics: with g raised and everything else at population values, depressed:manic time ratio and episode durations move toward Judd et al. 2002 (≈3:1, episodes of weeks to months) rather than away. Falsified if the s-equation terms needed for the MDD route destroy cycling.
4. Treatment direction (no fitting): raising GR synthesis u for 8 weeks (antidepressant-like, Pariante) should end a stress-route depression and also lower Θ; it should do little to a BD cycle, and lowering g (lithium-like) should do the reverse.
5. Imaging direction: resting insula–amygdala FC raised in the anxious state, sgACC–DMN FC raised in the depressed state, VTA/VS high in mania, from the same Balloon–Windkessel readout.

## 4. Individual differences, comorbidity, order of onset

Health, AD, MDD and BD are not parameter sets but **regions of the trait space crossed with stress history**: a BD subject has g above the Hopf value and may have an ordinary HPA axis; an MDD-prone subject has low k_R0 (weak GR resynthesis) or low h_0; an AD-prone subject has high κ_b or high interoceptive gain. Because the trait vector is sampled, comorbidity is an output: subjects with both high κ_b and low k_R0 should show AD then MDD; subjects with high g and high κ_b should show BD with anxiety (three quarters of BD cases have a comorbid anxiety disorder, Merikangas et al. 2011, which would be a genuine held-out check); subjects with high g alone should show BD without anxiety, and the stress route should be able to trigger the first BD episode (Post 1992 kindling is not in the model and would need an extra sensitisation rule on g or θ_s). Whether the virtual population's comorbidity rates land near the surveys is the strongest emergent test available, and also the one most sensitive to the diagnostic thresholds Θ_c and m_c (section 7).

## 5. Panic attacks

Panic is a minute-scale transient of an excitable system, which the architecture above deliberately avoids by using fixed points. Adding it costs: four more fast nodes (NTS, PAG, raphe, explicit LC) and a body variable B with its own τ_B ≈ 10 s, a CO₂/interoceptive input, a homeostatic terminator with τ ≈ minutes (Robinaugh et al. 2024's H), and one more slow variable, the arousal schema S or equivalently the insula→amygdala gain, learned from attacks and escape. The slow–fast separation then has three levels (ms, minutes, days), and the fast-circuit readout Θ can no longer be a fixed point in the panic-prone region; it becomes an attack rate λ_panic(x, S) estimated by Monte Carlo and fed into S and the HPA drive. Rough cost: 2–3 person-weeks on top of the prototype for a working version, and the validation data (graded CO₂ challenges) exist only for panic disorder, so the panic module would be the least constrained part. The payoff is specific: the model would predict that the anxious slow state lowers the panic threshold (b raises AMY excitability) without predicting that every anxious subject panics (needs high interoceptive gain too), and that panic attacks accelerate the AD → MDD route by adding cortisol pulses. Recommendation: defer; design the ARO node so NTS/PAG/LC can later be split out of it.

## 6. Difficulty

Easy (days): merging the two fast circuits under the WC unit, since both already share AMY, AI, cingulate, lPFC, HPC, MDT, VS; adding b and h as gain multipliers; wiring Θ into Model 4's stress input; fixed-point tabulation on a 4-D slow grid.

Hard (weeks): making loop (i) bistable in a window that contains both a stable healthy state and a stable anxious state, with kinetics inside the rodent-plausible range (the scratch check found a narrow gain window: at w_T = 2.0 the loop switched under long stress, at 3.0 the healthy state no longer existed); handling the fast circuit's own bistability so that P_neg is a well-defined function of x (noise-averaged persistence over many trials per grid point, or a Kramers-type escape estimate); keeping Model B's cycling intact once s gains three new input terms; scaling rodent dendritic time constants to human months, which is a scaling argument, not a measurement.

Possibly infeasible: quantitative onset ages and lags; validating b and h in humans (hippocampal volume change is the only proxy, and it is small and slow); distinguishing the model's prediction from the many alternatives that also produce "anxiety then depression" (any two cascaded slow variables do).

Effort: first working prototype with the three simulations in section 8, 1 person-week with the slow layer alone, 3–4 person-weeks with the merged fast circuit and tabulated readouts. A data-validated model, meaning groups A and B fitted to the sources listed in section 3 and the five held-out tests run with uncertainty, is 6–12 person-months and depends on getting access to longitudinal cohort data (NESDA-type) for test 2.

## 7. Three biggest risks

1. **Bistability by construction.** Every component (GR loop, s switch, fast loop, threat loop) has a sigmoid and can be made bistable by choice of slope and threshold. The model then "predicts" persistence because persistence was built in four times. Mitigation: fix slopes from group-B data, report the bistability window for each loop separately, and show that the healthy state survives in a population, not just at the mean.
2. **Time-scale freedom.** The order-of-onset result rests on τ_h > τ_b and on τ_a. These are rodent numbers scaled by an unknown factor; a builder can get any ordering by moving them. Mitigation: pre-register the scaling rule before running the population, and report the ordering as a function of τ_h/τ_b rather than at one value.
3. **Readout labelling.** Comorbidity rates, episode counts and the 3:1 ratio all depend on Θ_c, m_c and the s > 0.5 rule, which the builder sets. The model can be made to match any survey by moving thresholds. Mitigation: fix thresholds from the healthy population (for example the 95th percentile of Θ in unstressed virtual subjects) before looking at the disorder outcomes; treat the comorbidity comparison as directional, not quantitative.

A fourth, smaller risk: the fixed-point readout silently assumes the circuit equilibrates within a slow step, which fails exactly in the bistable region where P_neg matters; this should be checked once with a co-simulated run.

## 8. Minimal one-week prototype

Build the slow layer only, with the fast circuit replaced by two algebraic surrogates: Model B's tabulated VTA*(m, s) extended with a multiplicative −κ_s s and a term in h, and Θ(b, h) = φ(w_b b − w_h h + θ_0). Equations as in section 1, Model 4 HPA with daily-mean cortisol, Model B's m, a, s. About 300 lines of numpy; a 10-year run takes under a second.

A scratch check of this reduced core was done during drafting (b and h relaxing to saturating functions of cortisol, Θ feeding the HPA drive, no GR variable): the loop was monostable below a threat-to-HPA gain of about 1.5, bistable with dose × duration dependence at 2.0 (1.6× stress for 120 days and 2.0× for 90 days switched it; 2.5× for 21 days did not), and anxious by default at 3.0. With the GR loop re-added using a crude steady-state approximation, no switching occurred at the gains tried, so the interplay of the two loops must be analysed with nullclines, not guessed.

The three simulations:

1. **Stress map.** Sweep stress amplitude × duration at the population-mean trait vector; record whether Θ stays high 2 years after offset, and R, b, h at that time. Success: a threshold surface exists with a healthy basin below it; the switched state has high F, low R, high b, and Θ high while σ = 0. Compare the shape with Model 4's 42 d at 2× surface.
2. **Virtual population.** 500 subjects, log-normal trait vector, random life-event histories (OU plus Poisson chronic-stress epochs of 1–12 months) for 15 years. Record first crossing times of the anxious and depressed readouts. Success: AD precedes MDD in most comorbid subjects with a lag distribution of months to years; a sizeable fraction gets AD without MDD; few get MDD without a prior rise in Θ unless k_R0 is very low. Report the result against τ_h/τ_b in {1, 2, 4.5, 9}.
3. **BD under the unified s equation.** Sweep g from 0.5 to 2.0 with the new w_bs, w_hs, w_Fs terms active and stress histories from simulation 2. Success: cycling persists above the Hopf value, depressive share and duration increase relative to Model B, and the slow signatures before bipolar and unipolar depressive episodes differ (m high then crashing versus b high and h low). Failure: either the s terms needed in simulation 2 abolish cycling, or cycling appears in subjects with g below the healthy value once b is high.

If simulations 1 and 2 succeed in the reduced core, the merged fast circuit is worth building; if simulation 1 fails for all rodent-plausible kinetics, the unifying claim is wrong at its root and the fast circuit would not rescue it.

## References relied on

Judd et al. 2002 (BD-I weekly symptomatic status); Kessler et al. 2003 and Lamers et al. 2011 (order of onset of anxiety and depression, NCS-R and NESDA); McEwen 2007 (allostatic load, stress and plasticity); Merikangas et al. 2011 (BD prevalence and anxiety comorbidity); Pariante & Lightman 2008 (GR and antidepressants); Post 1992 (kindling); Robinaugh et al. 2024 (panic network model); Vyas et al. 2002, 2004 (BLA hypertrophy and hippocampal atrophy after chronic stress, and their recovery). Figures for comorbidity order and the Vyas recovery asymmetry are quoted from memory and should be checked against the papers before use.
