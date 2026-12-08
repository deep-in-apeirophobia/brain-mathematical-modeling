# Inventory of the existing models (BD, MDD, anxiety/panic)

Facts only, taken from the code in `../../mdd/simulations/`, `../../bpd/simulations/` and the design
documents in `sources/`. Written 2026-11-24 as the shared brief for the TEMP study.

## Source documents (claude.ai, owner Atrin)

| File in `sources/` | claude.ai doc | Status |
| --- | --- | --- |
| `anxiety-panic-doc.md` | Anxiety & Panic: Neurocircuitry, Treatment, and Mathematical Models (F8PkAxbNehbtQJzmbqUkxh, 21 Nov 2026) | Read in full. Python code it mentions is NOT on disk. |
| `bd-hub-model-doc.md` | Hub Reallocation in Bipolar Disorder (K7fJgcRtXe6g8TPF7CFzzH, rev 25) | Read. Re-implemented as `bpd/simulations/model_b.py`. |
| `bd-report-doc.md` | Bipolar Disorder Through Neuroscience and Dynamical Systems (WheomxgEbz5HLC9SBLmse9) | Read. |
| `mdd-wc-design-doc.md` | A Wilson–Cowan Network Model of MDD: Design Document (V5zJ5tEMtwmvT9nmZWQuwG, 9 Nov 2026) | Read. Re-implemented as `mdd/simulations/wc_mdd.py`. |
| `mdd-report-doc.md` | Major Depressive Disorder: Neuroscience, Circuits, Treatment and Dynamical-Systems Models (6V5KyndGoJEbB1t8a2y5Q8) | Read. Its six teaching models have no code on disk. |
| (none) | QVxACDRcaaKRqbCakDyCLR, 6zaUziiVdP7KVaTzp1d8nQ, share 90371973-… | Not readable from this session (access refused / empty app shell). |

## 1. MDD model: eight-region Wilson–Cowan network (`mdd/simulations/wc_mdd.py`)

- **Unit:** each region is an excitatory–inhibitory pair, `tau_E dE/dt = -E + (1-E) S_E(h_E) + noise`,
  `tau_I dI/dt = -I + (1-I) S_I(h_I)`, `tau_E = 10 ms`, `tau_I = 20 ms`, `dt = 0.5 ms`. Time scale: seconds.
- **Regions (8):** ACC (sgACC/pgACC, BA25/32), AMY, AI (anterior insula), dlPFC, mPFC (DMN), HPC, MDT (mediodorsal
  thalamus), VS. 36 projections; long-range edges either excite target E cells (W) or drive target I cells (V =
  top-down inhibition: dlPFC ⊣ ACC, mPFC, AMY, HPC; mPFC ⊣ AMY; AI ⊣ mPFC).
- **Disorder:** ten literature-based parameter changes, applied together at scale λ ∈ [0, 1]: amygdala and ACC
  excitability (c_EE +4, P −0.45), insula salience, dlPFC hypoactivity, weak top-down control, weak vmPFC
  regulation, ACC–DMN coupling ×1.5, hippocampal output ×0.7, reward blunting (VS drive −0.2, dopamine gain ×0.5),
  thalamic loop ×1.3.
- **Main behaviour:** past λ = 0.74 the ACC–AMY–AI–mPFC loop becomes bistable. A 0.5 s amygdala "negative event"
  leaves a self-sustaining negative-affect state in 97–98% of noisy trials (0% healthy). Removing amygdala or ACC
  excitability alone lowers persistence to 74% / 73%; removing both gives 0%. No single change is sufficient (ACC
  excitability alone 10%); reward blunting (VS response −73%) is a separate axis.
- **Outputs:** regional activity, Balloon–Windkessel BOLD, functional connectivity, treatment perturbations
  (SSRI/CBT/ketamine/TMS/psilocybin-like).
- **Known limits (from the report):** negative state lasts seconds; **no mechanism for weeks-long episodes**; no
  stress input; no HPA axis; resting FC differs from healthy only if an episode happens during the scan.

## 2. BD model: "Model B" slow–fast hub-reallocation circuit (`bpd/simulations/model_b.py`)

- **Fast circuit (seconds, tau_r = 20 ms):** ten rate populations `tau_r dr/dt = -r + F(I)`,
  `F(x) = 1/(1+exp(-4(x-0.5)))`: Amy, vlPFC/OFC hub split into HR (regulatory, brakes Amy), HV (valuation, loops with
  VS) and HI (shared inhibitory pool), VS, AI, SG (sgACC), HIP, TH (thalamus), VTA. Dopamine gain
  λ = 1 + κ·VTA multiplies VS→hub and hub/HIP→VS. VTA input needs HIP × TH (square root of product).
  Shared inhibition makes reward drive take hub capacity from emotion regulation ("hub reallocation").
- **Slow layer (days):**
  `tau_m dm/dt = -m + g (VTA*(m,s) - VTA_0) - a + xi` (m = tonic reward drive, tau_m = 3 d),
  `tau_a da/dt = k_a m - a` (adaptation, tau_a = 15 d),
  `tau_s ds/dt = sigmoid(w_s s - theta_s - w_ms m + stress) - s` (s = sgACC excitability, bistable, tau_s = 4 d),
  `xi` = Ornstein–Uhlenbeck life events (tau 10 d, sigma 0.12). VTA* is the fast circuit's fixed point (tabulated).
- **States:** depressed if s > 0.5; manic if s ≤ 0.5 and m > 0.35; euthymic otherwise.
- **Disorder:** five changes: b_VTA 0.10→0.16, insula gain 1.0→1.3, HIP volume −2.3%, TH volume −1.5%, reward-loop
  gain g 0.5→1.6 (only g acts on the slow layer).
- **Main behaviour:** Hopf bifurcation of the euthymic point at g = 1.47; mania → adaptation pulls m below baseline →
  sgACC switches on → depression → adaptation unwinds. Reference course: 22% manic / 35% depressed days,
  12 episodes/yr, mean manic episode 11 d, depressive 26 d; 69% of manic episodes are followed by depression.
  A `stress` parameter exists (raising it: 6% manic / 77% depressed, depressive episodes 114 d).
- **Known limits:** episodes too short and too frequent vs patients (real BD-I: well under 1–2 episodes/yr, episodes
  of months); depressed:manic ratio smaller than observed (Judd et al.: ~3:1); euthymia sits sub-baseline; misses
  reduced vlPFC response to faces and reduced sgACC PET activity.

## 3. Anxiety and panic models (`sources/anxiety-panic-doc.md`, section 7; no code on disk)

- **Model 1 (port of Robinaugh et al., 2024, simPanic):** fast variables arousal A, perceived threat T,
  homeostatic feedback H, escape E (minutes); slow daily variables arousal schema S, escape schema X, avoidance V.
  Saddle-node: a panic attractor exists only for S > ≈0.21. Escape strengthens S (escalation 2.3 → 15.5 attacks/wk);
  CBT lowers S from 0.80 to 0.15.
- **Model 2 (12-region firing-rate circuit with adaptation + body loop):** NTS, insula, amygdala (BLA+CeA lumped),
  BNST, dACC/MCC, vmPFC, lateral PFC, hippocampus, hypothalamus (PVN/DMH), PAG, LC, dorsal raphe; 47 signed edges;
  bodily arousal B feeds back to NTS; CO2/lactate input c(t). PD = interoceptive gain ×1.35/1.15, insula→amygdala
  ×1.3, CO2 sensitivity ×1.5, vmPFC⊣amygdala ×0.6, raphe⊣PAG ×0.6. Predicts ED50 0.16 vs 0.50, insula–amygdala FC
  0.29 vs 0.07, all-or-none amygdala response.
- **Model 3:** Markov chain (calm/anxious/panic/…) and 4-state brain-state HMM. **Model 4:** early warnings
  (variance rises before attacks; autocorrelation weak).
- **Anxiety (non-panic) mode:** same parts, slower, BNST is the hub, problem is weak braking not runaway gain;
  14 interactions tabulated, including CeA→BNST (CRF turns fear into sustained anxiety), BNST→PVN (HPA),
  cortisol ⊣ hippocampus/PFC with chronic stress shrinking HPC/PFC dendrites and growing BLA dendrites (Vyas 2002).
- **Known limits:** Model 2 unfitted; Models 1 and 2 not joined; no thalamus; time compressed.

## 4. Teaching models in the MDD research doc (`sources/mdd-report-doc.md`, section 6; no code on disk)

1. Cingulo-frontal attractor (vACC vs dlPFC + glutamate clearance k; bistable for k < 0.16).
2. Symptom network with hysteresis (Cramer 2016): onset at stress 0.95, recovery only at −0.11.
3. Fold tipping point + FitzHugh–Nagumo kindling (each episode lowers threshold; episodes become spontaneous).
4. **HPA axis with GR feedback (hours):** CRH, ACTH, cortisol F, GR level R. High cortisol degrades GR → bistable;
   2× stress for 42 d (or 2.5× for 21 d) locks a 3.4× cortisol state that persists after stress ends; ≤1.75× never
   switches; raising GR synthesis 50% for 8 weeks restores it.
5. Reward learning (Huys 2013): low reward sensitivity, not learning rate, caps response bias.
6. Linear stochastic network (OU) FC: weak dlPFC⊣sgACC raises sgACC–PCC FC 0.08 → 0.36.

## 5. Region overlap across the three disorders

| Region | MDD WC | BD Model B | Anxiety Model 2 | Role that recurs |
| --- | --- | --- | --- | --- |
| Amygdala | AMY | Amy | Amygdala (BLA+CeA) | threat/negative valuation; over-reactive in all three |
| Anterior insula | AI | AI | Insula (+NTS input) | salience, interoception; gain raised in BD and PD |
| Cingulate | ACC (subgenual/pregenual) | SG (sgACC) | dACC/MCC | sgACC = depression brake; dACC = threat appraisal |
| Medial PFC | mPFC (DMN) | — | vmPFC | brakes amygdala (safety, extinction) |
| Lateral PFC | dlPFC | vlPFC/OFC hub (HR/HV/HI) | lateral PFC | top-down control / regulation budget |
| Hippocampus | HPC | HIP | Hippocampus | context; target of cortisol damage |
| Thalamus | MDT | TH | — | loop closure |
| Ventral striatum | VS | VS | — | reward |
| VTA (dopamine) | g_DA only | VTA (explicit) | — | reward drive |
| BNST | — | — | BNST | sustained anxiety hub |
| Hypothalamus / PVN | — | — | hypothalamus | HPA and sympathetic output |
| PAG, LC, raphe, NTS | — | — | yes | panic effectors and brakes; arousal |

Time scales covered: MDD WC = milliseconds–seconds; BD = seconds (fast) + days (slow); anxiety Model 1 = minutes +
days; HPA teaching model = hours–weeks. No existing model spans months–years (the scale of stress → anxiety disorder
→ MDD). No model contains HPA + circuit + slow mood variables together.
