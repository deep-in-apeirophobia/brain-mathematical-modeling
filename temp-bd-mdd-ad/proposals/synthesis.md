# Synthesis of the two proposals and the prototype specification (Model U1)

Written 2026-11-24 after reading `sol-proposal.md` (GPT-6.1 Sol) and `fable-proposal.md` (Claude Fable 5.1).

## 1. Where the two proposals agree

1. **Do not merge the circuits into one large network.** Every existing circuit runs on milliseconds to seconds; a
   30-node merge adds parameters but no variable that lives for months. All three targets are slow.
2. **Put the explanatory dynamics in a slow layer** of plasticity, endocrine state and reward regulation. The circuit
   becomes a readout and a coupling element, solved at its fixed point (or tracked branch) for the current slow state.
3. **Two slow plasticity variables** carry stress history:
   threat sensitisation (Sol `q`, Fable `b`: basolateral amygdala → BNST efficacy, grows under cortisol/threat) and
   regulatory reserve (Sol `p`, Fable `h`: prefrontal–hippocampal top-down efficacy, eroded by cortisol).
   Direction of both from chronic-stress morphology (Vyas et al. 2002, 2004; Radley et al. 2005; McEwen 2007).
4. **Anxiety persists through slow positive feedback**, not through the fast circuit: threat output feeds the
   plasticity (and HPA) that raises threat output.
5. **Anxiety → MDD through slower erosion of regulation plus loss of reward.** Depression needs both a persistent
   negative-affect state and reduced reward drive; high threat alone is not depression.
6. **BD alternation keeps Model B's reward controller** (m, a: fast positive reward feedback, delayed adaptation,
   Hopf bifurcation) with the depressive pole held by sgACC.
7. **Labels are readouts, not parameters.** Healthy, AD, MDD and BD are regions of a sampled trait space crossed with
   a sampled stress history. Thresholds come from an unstressed healthy population.
8. **"Not trained on them" needs a provenance ledger**: every parameter is set from non-target constraints and frozen
   before outcome simulations.
9. **Panic: defer.** Cost 1–3 person-weeks; design the threat/arousal output so body–brainstem nodes can be split out.
10. **Effort:** reduced prototype about 1 person-week; full implementation 3–8 person-weeks; data-validated model
    6–24 person-months plus longitudinal data access.
11. **Risks:** bistability built in by construction; free time-scale ratios (order of onset depends on them);
    builder-chosen readout thresholds.

## 2. Where they differ, and the choice for the prototype

| Issue | Sol | Fable | Prototype choice and reason |
| --- | --- | --- | --- |
| HPA axis | Stable negative feedback; no endocrine bistability; hypercortisolism not required in every patient | MDD report Model 4: cortisol degrades GR, bistable high-cortisol state | **Stable HPA by default; GR-loss loop as an ablation.** Gupta et al. (2007) report a second state with high GR and *low* cortisol, so the high-cortisol lock-in attributed to them in the MDD report is a different mechanism. |
| sgACC depressive switch | Fold in a fast sgACC/DMN recurrent circuit, released by loss of regulation | Model B's slow bistable `s` with new inputs from b, h, cortisol | **Fast sgACC population with self-recurrence (fold), regulated by reserve p.** One mechanism for unipolar and bipolar depression; Model B's slow `s` kept as an ablation. |
| Behavioural pathway | Threat-driven avoidance cuts both reward exposure and safety (extinction) learning | Not included | **Include avoidance.** It gives anxiety a maintenance mechanism and gives AD → MDD a behavioural route that can be tested by counterfactual. |
| Hub reallocation (BD) | Omit initially | Keep Model B's hub split | **Omit in the prototype**; cycling must not depend on it. |
| Circuit size | 6 effective populations in week 1 | 12-region WC circuit as tabulated readout | **Reduced 5-population circuit** (threat N, regulation P, sgACC S, ventral striatum V, VTA D). |
| Tests beyond the three targets | Mediation counterfactuals | Treatment direction, BD–anxiety comorbidity, imaging direction | Mediation counterfactuals in the prototype; the rest listed as later tests. |

## 3. Model U1 specification

Time in days for the slow layer. Fast populations are rates in [0, 1] with logistic F(x) = 1/(1+exp(−β(x−θ))),
solved to their fixed point each slow step by relaxation **starting from the previous step's fixed point** (branch
tracking; never a single lookup table, since the fast system can be multistable).

**Fast circuit (effective populations):**

```
I_N = w_NN (1 + η q) N + k_u u(t) + ι − p·w_NP P + θ_N          threat output (amygdala + BNST channel)
I_P = θ_P − w_PN N                                               regulation (vmPFC/lPFC/hippocampus); threat impairs it
I_S = w_SS S + w_SN N − p·w_SP P − w_SD D + θ_S                  sgACC/DMN negative-affect population (fold)
I_V = (1 + κ D) k_R R_e − w_VS S + θ_V                           ventral striatum reward response
I_D = w_DV V − w_DS S + m + θ_D                                  VTA dopamine; m = tonic reward drive
```

**Slow layer:**

```
avoidance        v   = σ(k_v (N̄ − N_0))                         algebraic in daily mean threat N̄
exposure         R_e = (1 − v) R(t),  E_e = (1 − v) E_safe       rewards and safe (extinction) experiences reached
sensitisation    τ_q dq/dt = α_q (u + [N̄ − N_0]_+)(1 − q) − (β_q E_e p P̄ + ε_q) q
reserve          τ_p dp/dt = p_0 − p − χ_p [F̄ − F_0]_+ p
HPA (stable)     F̄ = quasi-steady daily mean of a CRH→ACTH→cortisol loop driven by u and [N̄ − N_0]_+ with
                 negative feedback from F and from regulation p·P̄
reward control   τ_m dm/dt = −m + g (D̄ − D_0) − a + k_e (R_e − R_e0) + ξ(t)
                 τ_a da/dt = k_a m − a                           (Model B: τ_m = 3 d, τ_a = 15 d, k_a = 2)
ablation HPA-GR  adds GR level R with cortisol-driven degradation (MDD report Model 4)
ablation slow-s  replaces the fast S fold by Model B's slow bistable s
```

**Traits (sampled, log-normal, never assigned by diagnosis):** reward-loop gain g, regulatory reserve p_0, threat
plasticity η (or α_q), interoceptive/threat gain ι, HPA reactivity, avoidance slope k_v.

**Inputs:** adversity u(t) = daily hassles (OU) + chronic stress epochs (Poisson onsets, durations months, sampled
amplitudes); reward availability R(t) (OU around 1); safe opportunities E_safe. Distributions declared before runs.

**Readouts (thresholds fixed from an unstressed healthy population before outcome runs):**
- anxiety disorder: N̄ above threshold for ≥ 180 consecutive days (GAD duration rule);
- depressive episode: S on its high branch for ≥ 14 days with reduced reward response;
- manic episode: D̄ (or m) above threshold for ≥ 7 days with S low.

## 4. Simulations (pre-registered success and failure criteria)

1. **Stress dose × duration map with stress removal.** Does threat stay high after stress ends? Is persistence carried
   by q (and avoidance), or just by a long decay constant? Ablations: q frozen, p frozen, avoidance off, HPA-GR on.
2. **Virtual population (≥ 500 subjects, 15 years).** Order of onset of AD and MDD, lag distribution, AD without MDD,
   MDD without prior AD. Mediation counterfactuals on matched subjects after AD onset: clamp excess threat output;
   restore reward exposure. Failure: every anxious subject becomes depressed, or the order is fixed by construction,
   or counterfactuals change nothing.
3. **BD.** Sweep g across the Hopf point with the unified S fold and with stress histories. Does alternation survive?
   Depressed:manic time ratio and episode durations **as they come out, without tuning τ to clinical durations.**
   Signatures before bipolar vs unipolar depressive episodes (m high then crashing vs q high and p low).
