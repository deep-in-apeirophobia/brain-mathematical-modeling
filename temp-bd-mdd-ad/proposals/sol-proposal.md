# A shared circuit with separate mechanisms for threat persistence and mood cycling

## 1. Architecture

A unified mechanistic prototype is feasible. Predicting all three longitudinal phenomena from independently constrained parameters is substantially harder and remains an open research claim. The recommended model shares circuits across disorders but gives sustained threat and reward activation distinct dynamics. Anxiety is not an intermediate position on a depression-to-mania axis. Initially, AD denotes generalized, sustained anxiety with avoidance; coverage of every anxiety diagnosis would require additional mechanisms.

The existing models provide useful circuit hypotheses, not calibrated modules that can be connected without revision. Reuse the MDD model's affective recurrence and control routes, Model B's delayed reward adaptation, and the anxiety document's sustained-threat and interoceptive pathways. Replace the MDD severity slider and Model B's explicit bistable sgACC state with activity-dependent plasticity. Omit hub reallocation initially: shared vlPFC/OFC inhibition is an interesting, unestablished anatomical hypothesis, and mood cycling should not depend on it.

| Layer | States | Intended time scale |
| --- | --- | --- |
| Circuit | Amygdala A, BNST N, anterior insula I, dACC C, vmPFC P, dlPFC L, sgACC S, DMN population U represented by PCC, hippocampus H, ventral striatum V, VTA D | Effective population relaxation 20–100 ms; task responses seconds |
| Endocrine | Hypothalamic CRH h, pituitary ACTH b, cortisol F | Minutes–hours |
| Plasticity | Threat sensitization q; regulatory/contextual efficacy p | q: provisional 7–30 days; p: 30–180 days |
| Reward regulation | Tonic drive m; compensatory adaptation a | Provisional 1–7 and 10–60 days, respectively |

These are 18 states. The slow ranges are design priors, not measured constants. Months arise through plasticity and attractor residence; years are observation horizons, not an imposed illness clock. Separate vmPFC from DMN and dACC from sgACC. Amygdala and BNST populations denote effective output channels, not homogeneous nuclei. Thalamic and OFC relays are initially absorbed into effective connections; direct regional predictions for them are unavailable.

Use bounded rates rather than transplanting cortical E–I equations into every subcortical structure:

\[
\tau_i\dot r_i=-r_i+\sigma\!\left(\sum_jW_{ij}(q,p,D)r_j+B_i u+J_iR_e+M_i m+\theta_i\right).
\]

Here u is measured external adversity, R is available reward, and sigma is logistic. Negative weights denote net circuit effects, including polysynaptic inhibition. Effective weights must not be interpreted as neurotransmitter identities. Add local E–I pairs only where electrophysiology demands them.

Specify sparse pathways before calibration: A/I/C excite N; N drives I through tonic autonomic output; I excites A and C; P and contextual H suppress threat output; A excites S; S and U recur; L suppresses S/U; S suppresses reward output; dopamine increases V reward gain; V feeds back to D through an effective disinhibitory route. Representative currents are

\[
\begin{aligned}
I_N&=w_{NA}(1+\eta q)A+w_{NI}I+w_{NC}C-p(w_{NP}P+w_{NH}H)+k_u u+\theta_N,\\
I_S&=w_{SA}A+w_{SU}U-pw_{SL}L+\theta_S,\qquad
I_U=w_{US}S-pw_{UL}L+\theta_U,\\
I_V&=(1+\kappa D)k_RR_e-w_{VS}S+\theta_V,\qquad
I_D=w_{DV}V-w_{DS}S+m+\theta_D.
\end{aligned}
\]

Threat-dependent avoidance v reduces both reward encounters and corrective safety experiences:

\[
v=\sigma(k_v n-\theta_v),\quad R_e=(1-v)R,\quad E_e=(1-v)E_{\rm safe},
\qquad n=[\bar N-N_0]_+.
\]

Normalize this policy's baseline using healthy avoidance tasks. E_safe denotes externally available, genuinely safe opportunities. Bars denote averaging over the receiving layer's update interval, daily for plasticity. Proposed bounded plasticity is

\[
\tau_q\dot q=\alpha_q(u+n)(1-q)-[\beta_qE_ep\bar P\bar H+\epsilon_q]q,
\qquad
\tau_p\dot p=p_0-p-\chi_p[\bar F-F_0]_+p.
\]

Thus q represents sensitization rather than a fully specified associative learner. The mapping from structural remodeling to effective efficacy p is uncertain. Regional stress-induced remodeling in rats supports the direction of these hypotheses, not a universal human cortisol-to-connectivity law, [Vyas et al., 2002](https://pubmed.ncbi.nlm.nih.gov/12151561/).

Start with a stable HPA feedback system:

\[
\tau_h\dot h=\frac{h_0+k_u u+k_n n}{1+\rho_FF+\rho_Pp\bar P\bar H}-h,
\quad \tau_b\dot b=k_hh-b,\quad \tau_F\dot F=k_bb-F.
\]

Retain only parameter sets with independently supported acute recovery. This avoids assuming endocrine bistability. The teaching document's high-cortisol GR-loss mechanism is not equivalent to [Gupta et al., 2007](https://stacks.cdc.gov/view/cdc/3604), whose receptor mechanism produces a persistent low-cortisol state. Hypercortisolism should not be required in every virtual patient.

Finally, retain a testable version of Model B's reward controller:

\[
\tau_m\dot m=-m+g(\bar D-D_0)-a+k_e(R_e-R_{e0}),
\qquad \tau_a\dot a=k_am-a.
\]

References with subscript zero denote each individual's unstressed equilibrium. The physiological identity of a is unresolved; dopamine adaptation, sleep debt and synaptic homeostasis are competing interpretations requiring separate measurements. No clinical label enters these equations. The plasticity rules and their coupling to reward opportunity are the principal new hypotheses.

## 2. How the targets could emerge

**Chronic stress to AD.** Repeated adversity increases q and endocrine load; p recovers slowly. Increased A-to-N efficacy raises sustained threat, which sustains sensitization and avoidance after adversity ends. Avoidance removes corrective safety encounters. A persistent anxious state requires positive feedback to overcome extinction and passive decay. Its existence must be demonstrated by continuation and stress withdrawal, not inferred from slow recovery alone. Persistence is carried by q and, secondarily, p. It need not require permanently elevated cortisol.

**AD to MDD.** Persistent threat reduces reward encounters and maintains endocrine burden. Falling p weakens regulatory control of the S–U recurrent circuit, while reduced R_e lowers m and V. These changes may move the circuit through a fold into persistent negative affect with reduced reward responsiveness. Depression requires both components, not simply high threat. The transition is carried by p and m, with S/U marking the resulting state. Some anxious subjects should retain sufficient regulation and reward access to avoid depression. Longitudinal avoidance findings motivate this candidate pathway but do not establish causation, [Jacobson and Newman, 2014](https://pmc.ncbi.nlm.nih.gov/articles/PMC4957550/).

Test mediation using paired counterfactuals with identical traits and adversity: suppress excess N output after anxiety begins, or restore reward opportunities while preserving threat. A lower subsequent depression risk supports an anxiety-mediated component. Depression that persists unchanged would indicate common-cause stress vulnerability rather than the claimed AD-to-MDD mechanism.

**BD alternation.** Strong reward feedback can destabilize equilibrium; a follows m with a delay and reverses excessive activation. The resulting low-drive interval recruits S/U; negative a later permits recovery. Freeze q and p and follow a stable fast branch. Let Gamma be the local derivative with respect to m of the complete positive-drive term g(D*−D_0) + k_e(R_e*−R_e0), including avoidance feedback. The controller's Jacobian is

\[
J=\begin{pmatrix}(\Gamma-1)/\tau_m&-1/\tau_m\\ k_a/\tau_a&-1/\tau_a\end{pmatrix}.
\]

A candidate Hopf occurs at Gamma = 1 + tau_m/tau_a, provided k_a > tau_m/tau_a. This condition does not establish a stable limit cycle; nonlinear continuation must do so. Recovery also requires adaptation to reach the S/U release fold. Permanent depression, permanent activation, or unrealistically frequent cycles are failures, not reasons to add scheduled switches. The existing BD model already cycles too frequently. Slowing its clock until episodes look plausible would fit the held-out target.

Circuit nonlinearities and feedback encode possible transitions. Their occurrence, stress threshold, ordering, residence times and population frequency are the predictions. This is target-informed theory construction, not a claim that knowledge of these phenomena played no role in model design.

## 3. Operational meaning of no target fitting

Maintain a parameter-provenance ledger and freeze equations, priors, observation mappings, exclusion rules and analysis before confirmatory simulation. Any revision after target inspection creates a new model requiring new validation data.

| Parameters | Permitted calibration evidence | Excluded target evidence |
| --- | --- | --- |
| Circuit weights, gains, biases | Anatomy, healthy threat/safety/reward tasks, acute perturbations; explicitly identified single-disorder cross-sectional findings | Longitudinal onset or episode sequences |
| HPA parameters | Acute stress recovery and suppression tests | Chronic stress-to-AD conversion |
| q and p kinetics | Nonclinical acquisition/extinction, physiological adaptation, independent animal remodeling measurements | Persistence of clinical anxiety or its progression to MDD |
| g, tau_m, tau_a, k_a | Repeated reward challenges and nonclinical recovery/adaptation measurements | Manic/depressive duration, recurrence or polarity ordering |

Imaging group differences constrain distributions; they do not determine signed synaptic weights. Clinical diagnostic duration criteria may define readouts because they are measurement rules, but must not set dynamical time constants.

Hold out stress dose-duration versus persistent anxiety, AD-associated incident MDD and its latency, and BD polarity/dwell-time distributions. Compare frozen predictions with uncertainty against independent longitudinal cohorts and simpler shared-liability models. Predefine rejection if credible parameter draws cannot jointly produce persistent anxiety, incomplete AD-to-MDD progression, and both BD polarities without unacceptable healthy instability. Also reject quantitative claims when observed distributions fall outside preregistered predictive intervals. An isolated successful trace is insufficient.

Healthy physiology may not identify slow disease mechanisms. If reward adaptation or human plasticity kinetics remain unconstrained, the defensible result is a feasibility model with broad predictions. Strictly unfitted quantitative episode timing may be infeasible with available data.

## 4. Individuals, comorbidity and observation

Use continuous trait distributions rather than diagnosis-specific equations.

| Tendency | Candidate traits |
| --- | --- |
| Healthy resilience | Effective safety learning, sufficient p_0, subcritical reward feedback |
| Predominantly AD | Greater threat gain or sensitization, weaker extinction; adequate remaining reward and regulation |
| Predominantly MDD | Lower regulatory reserve, stronger S–U recurrence or poorer reward access; subcritical reward feedback |
| BD susceptibility | Larger independently measured reward feedback and delayed compensation; variable threat vulnerability |

Draw correlated traits from independent measurements; expose all subjects to the same distribution of adversity and reward opportunities. Diagnose trajectories afterwards. Combined vulnerabilities can generate comorbidity. Depression-first and simultaneous onset must remain possible: prospective GAD/MDD data include both directions and concurrent onset, [Moffitt et al., 2007](https://pubmed.ncbi.nlm.nih.gov/17548747/). Reproducing age-specific onset would require developmental inputs beyond this stationary adult model.

Readouts combine persistent threat/avoidance, S/U persistence, standardized reward-probe responses, activity and functional impairment. Prespecify thresholds independently and retain continuous outcomes. High dopamine alone is not mania; without independent behavioral and sleep validation, the prototype produces manic-like activation and depressive-like states, not validated clinical diagnoses. Keep activation and depression scores independent so mixed presentations remain possible.

## 5. Panic extension

Add an autonomic/body variable B, a brainstem/PAG effector G and a slower terminating feedback z:

\[
\tau_B\dot B=-B+k_GG,\quad
\tau_G\dot G=-G+\sigma(w_{GB}B+w_{GI}I+w_{GA}A+k_cc-k_zz),\quad
\tau_z\dot z=G-z.
\]

Feed B into I and let N alter excitability. c is a chemosensory challenge reaching G independently of A, consistent with CO2-induced panic after bilateral amygdala damage, [Feinstein et al., 2013](https://www.nature.com/articles/nn.3323). Seconds-to-minutes excitation plus slower feedback can generate self-terminating attacks. Calibrate onset and recovery against physiological challenges, not the anxiety document's simulated ED50 values. This costs three states and roughly 1–2 person-weeks for qualitative attacks; credible respiratory physiology and recurrent panic-disorder learning require more work. Attacks and panic disorder are separate validation targets.

## 6. Difficulty and effort

Implementing the ODEs is easy. Establishing compatible bifurcations, preserving distinct anxiety and depression states, and identifying the slow feedback from independent measurements are hard. Literal millisecond integration over years is unnecessary: follow stable fast branches with continuation, integrate HPA dynamics at their own resolution, and use short explicit circuit simulations near transitions and for task probes. Never replace a multistable fast system with one initialization-dependent lookup table.

| Deliverable | Rough effort, assuming data access |
| --- | --- |
| Reduced feasibility prototype | 1 person-week |
| Robust 18-state implementation, continuation and uncertainty analysis | 4–8 person-weeks total |
| Jointly data-constrained model with external longitudinal validation | 40–100 person-weeks, excluding recruitment and follow-up |

The final estimate depends mainly on parameter identifiability and compatible datasets. Prospective clinical validation adds calendar years. A clinically useful individual predictor is not assured by either estimate.

## 7. Three major risks

1. **Circular success.** Selecting gains, noise or time constants after seeing target trajectories covertly fits the targets. Require provenance, frozen predictive runs, failures retained and a simpler-model comparison.
2. **Unidentifiable biological stories.** q, p, endocrine feedback and avoidance can substitute for each other; remodeling, BOLD and inhibition are not interchangeable measurements. Require parameter-recovery studies, perturbational measurements and competing mechanistic ablations.
3. **Plausible curves with invalid mechanisms.** Averaging can erase fast attractor branches, classification can manufacture episodes, and animal timescales may not transfer to humans. Verify numerical convergence and branch tracking; compare independent behavioral readouts and report uncertainty in cross-species translation.

## 8. First week and three decisive simulations

Implement six effective populations N, P, S, U, V and D, retaining q, p, m, a and three HPA states. Absorb A/I/C into N's effective recurrence, use N as threat input to S, and combine contextual and lateral control through P. Document this reduction rather than claiming anatomical predictions for omitted regions. Use days as the common time unit with documented conversions. Establish equilibria and branch tracking before stochastic trajectories. This week tests internal feasibility; it cannot establish out-of-sample biological prediction.

1. Apply short intense and prolonged moderate adversity, then remove it and restore safe opportunities. Compare free dynamics with q fixed and p fixed. Test whether threat persists through feedback, whether controls recover, and whether the persistence is merely an assigned long decay constant.
2. Follow initially anxious trajectories under continued versus removed adversity. Replay matched trajectories with excess N suppressed or R_e restored. Measure depression onset and latency. Reject the proposed mediation if intervention leaves progression unchanged or every anxious subject inevitably becomes depressed.
3. Continue equilibria and periodic branches across independently plausible reward-feedback/adaptation ranges, then run short matched courses below and near instability. Test for alternating reward activation and S/U-dominant low reward without external periodic forcing. Reject the controller if only permanent states, implausibly fast cycles or a narrowly tuned parameter point work. Do not tune duration to clinical episode statistics.
