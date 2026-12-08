# Writing brief for the anxiety report (shared by all section writers)

Project: /home/atrin/Documents/University/Research/anxiety/. Main files (already written, do not edit):
atrin-hojjat-anxiety-en.tex (English) and atrin-hojjat-anxiety.tex (Persian, xepersian). They \input
sections-en/NN-name.tex and sections-fa/NN-name.tex:
00-abstract, 01-intro, 02-history, 03-brain, 04-model, 05-sims, 06-conclusion,
07-appendix-temp, 08-appendix-dmn, 09-appendix-limbic (the appendices come after \appendix).

## Format to imitate exactly
- English: ../mdd/sections-en/*.tex and ../bpd/sections-en/*.tex. Persian: ../mdd/sections-fa/*.tex,
  ../bpd/sections-fa/*.tex. Persian conventions and fixed terms: notes/bpd-SPEC.md (adapt to anxiety).
- Register: formal, compact, about half the natural length. One sentence per source line. One cited fact
  per sentence, with exact numbers from the source. No second person, no rhetorical questions, no hype.
  No em-dashes as punctuation in prose.
- Cite only keys that exist in references.bib (grep it). Use \cite{key}. Check facts against
  notes/abstracts.txt (PubMed abstracts, by key) where possible; the research basis is notes/anxiety-doc.md.
- Every simulation number must be a \Sim... macro from simulations/results/macros.tex (never type the
  number). Macros with minus signs already contain \ensuremath{-}.
- Labels: sec:intro, sec:history, sec:brain, sec:model, sec:sims, sec:conclusion, sec:app-temp,
  sec:app-dmn, sec:app-limbic; figures fig:circuit (artifact/01_anxiety_circuit.png, in 03-brain),
  fig:connectivity (sim/model_connectivity.pdf, in 04-model), fig:sim1 ... fig:sim6
  (sim/sim1_threat.pdf, sim/sim2_lesions.pdf, sim/sim3_safety.pdf, sim/sim4_connectivity.pdf,
  sim/sim5_treatments.pdf, sim/sim6_stress.pdf, in 05-sims), tables tab:params-base, tab:params-edges,
  tab:params-anx, tab:params-treat, tab:params-slow (in 04-model). Figures use [H] and
  \includegraphics[width=\linewidth]{...}; graphicspath is figures/.
- Persian: same content and labels, translated. Use \en{...} for English terms/region abbreviations,
  \num{...} for numbers with a decimal point or sign and for \Sim macros that may be decimal or signed
  (never put \num inside $...$), Latin digits, dot decimal separator. Section titles Persian, region
  names stay English (\en{BNST}). After writing each Persian file run:
  python3 tools/linebreak.py sections-fa/FILE.tex   (check its usage with --help or read it first).
- Abbreviations used: BLA (basolateral amygdala), CeA (central amygdala), BNST (bed nucleus of the stria
  terminalis), AI (anterior insula), dACC (dorsal anterior cingulate cortex), vmPFC (ventromedial
  prefrontal cortex), HPC (ventral hippocampus), LC (locus coeruleus), GAD, PD (panic disorder), SAD.

## The model (for 04-model and 05-sims). Code: simulations/wc_anx.py, sim1..sim6 scripts.
- Eight Wilson–Cowan E–I pairs: BLA, CeA, BNST, AI, dACC, vmPFC, HPC, LC. dlPFC/CEN is left out on
  purpose (minor role in anxiety in the research doc). 16 state variables.
- Equations as in MDD: tau_E dE = -E + (1-E) S_E(h_E) + noise; tau_I dI = -I + (1-I) S_I(h_I);
  h_E = c_EE E - c_EI I + P + g (sum_Y w_YX E_Y + u_X), h_I = c_IE E - c_II I + g sum_Y v_YX E_Y.
  g is a per-region input gain (1 in health; drugs lower it). W edges reach E cells (excite), V edges reach
  I cells (inhibit). CeA has an adaptation current a: tau_a da = -a + E_CeA, subtracted as gamma*a from
  h_E of CeA (tau_a = 1.5 s, gamma = 1.5), which makes CeA phasic. BNST has tau_E = 0.3 s (slow
  integrator), others 10 ms; tau_I 20 ms. a_E 1.3, theta_E 4, a_I 2, theta_I 3.7. c_EE: BLA 12, CeA 8,
  BNST 10, AI 10, dACC 10, vmPFC 10, HPC 10, LC 6. c_EI 10, c_IE 8, c_II 3. P: BLA 0.50, CeA 1.30,
  BNST 1.00, AI 1.00, dACC 1.00, vmPFC 1.65, HPC 1.00, LC 1.60. Noise sigma 0.012 on E cells,
  Euler–Maruyama dt 1 ms, E and I clipped to [0,1]. BOLD: Balloon–Windkessel (friston2000nonlinear),
  FC = Fisher-averaged correlation of BOLD sampled at 1 s.
- 26 directed edges (macro \SimEdgeRows gives a ready table body with 10 columns:
  src & tgt & w/v & healthy & anxiety, two edges per row; \SimEdgeCount = 26).
  vmPFC inhibits CeA (v 0.9), BLA (0.4), BNST (0.4): the safety/extinction brake (milad2002neurons,
  adhikari2010synchronized? check). AI inhibits vmPFC (v 1.0). BLA→CeA 1.0 (fear output). CeA→BNST,
  AI→BNST 0.8 (uncertainty to BNST), BNST→LC, CeA→LC (arousal), LC→BLA/AI/dACC (noradrenergic
  feedback, mccall2017locus), HPC→vmPFC 0.8 (context, adhikari2010synchronized), HPC→BLA, HPC→BNST.
- Probes: cue = BLA input 1.5 for 1 s (phasic fear, predictable threat). Uncertain threat = AI input
  0.8 plus HPC input 0.6 for 20 s (sustained, unpredictable threat). A trial is "in the anxious state"
  when BNST E > 0.15 (UP); "persistent" = BNST > 0.15 averaged over 36–40 s, i.e. 18 s after a 20 s
  threat that started at 2 s.
- Seven anxiety changes (each tied to a finding; switch keys in code):
  bla: BLA drive P +0.2 (etkin2007functional amygdala hyperactivity);
  bnst: BNST c_EE +2, P −0.35, CeA→BNST ×1.5 (somerville2010human, davis2010phasic, grupe2013uncertainty);
  insula: AI P +0.15, AI→BLA and AI→BNST ×1.3 (paulus2006insular, etkin2007functional);
  dacc: BLA↔dACC ×1.3 (robinson2012role/robinson2014neural, aversive amplification);
  vmpfc: vmPFC→CeA/BLA/BNST inhibition ×0.6, vmPFC P −0.15 (milad2009neurobiological, kim2009structural,
  etkin2009disrupted);
  hpc: HPC→vmPFC ×0.7 (lissek2010overgeneralization, adhikari2010synchronized);
  lc: LC drive +0.3 (charney1984noradrenergic).
  Groups: limbic = bla, bnst, insula, dacc, lc; regulatory = vmpfc, hpc.
  A scale lambda moves all seven from healthy (0) to anxiety (1). Each can be switched off (lesions).
  The lower BNST drive keeps BNST quiet at rest so that a state needs a trigger (BNST rest change
  \SimRestBnst%).
- Treatments (sim5): SSRI-like = input gain of BLA and CeA ×0.75, AI ×0.85 (harmer2006antidepressant,
  marcinkiewcz2016serotonin); benzodiazepine-like = input gain ×0.7 in BLA, CeA, BNST, AI
  (paulus2005dose); CBT/exposure-like = vmPFC→CeA/BLA/BNST inhibition ×1.8, AI→BLA ×0.65, vmPFC drive
  +0.15 (the research doc's CBT term also strengthens dlPFC→vmPFC; dlPFC is absent, so vmPFC drive is
  restored instead) (kircher2013effect); SSRI+CBT combined.
- Slow layer (sim6_stress.py, BD-style, days): threat sensitisation x scales the five limbic changes,
  regulatory loss y scales vmpfc and hpc changes:
  dx/dt = k_x [L(x,y,a) − L0]_+ − x/tau_x,  dy/dt = k_y S(t) − y/tau_y, x,y in [0,1].
  L = daily BNST load = mean BNST activity from threat onset to 18 s after a 20 s threat of strength a,
  read from a table of the fast circuit (sim6_table.py: x 0–1 step 0.05, y 0–1 step 0.25, a in
  {0.3,0.4,0.5,0.6,0.8,1.0}, \SimTableTrials trials per cell). One threat per day: everyday hassle
  a ~ U(0.3,0.5), or on stress days (S=1) the stressor a = s. L0 0.15, k_x 1.25/day, tau_x 90 d,
  k_y 0.1/day, tau_y 21 d (radley2005reversibility, prefrontal dendritic recovery), log k_x jitter
  SD 0.25 across \SimSubjects virtual subjects, step 0.25 d, follow-up 84 d; anxiety-prone = x >= 0.7.
  Stress literature: vyas2002chronic (amygdala hypertrophy that persists, vyas2004recovery),
  radley2005reversibility (mPFC recovers), mcewen2007physiology, moffitt2007depression, jacobson2017.

## Key results (macros in simulations/results/macros.tex; json in simulations/results/)
Sim1 threat: healthy and anxious networks give phasic CeA cue responses (\SimCueCeaH vs \SimCueCeaA);
cues rarely leave a state (\SimCuePersistH% vs \SimCuePersistA%). Uncertain threat leaves a persistent
BNST state in \SimPersistA% of anxiety trials vs \SimPersistH% healthy; during threat BNST rises
\SimThreatBnstH vs \SimThreatBnstA, BLA \SimThreatBlaH vs \SimThreatBlaA, dACC \SimThreatDaccH vs
\SimThreatDaccA. State composition (activity above rest): BNST \SimStateBnst, LC \SimStateLc,
vmPFC \SimStateVmpfc (?? check sign/meaning in sim1_threat.py), AI \SimStateAi, BLA \SimStateBla.
Noise-free: BNST \SimNfBnst, LC \SimNfLc, AI \SimNfAi (state exists without noise). lambda path:
state first persists at lambda = \SimLambdaCrit, half the trials at \SimLambdaHalf. Rest 120 s: LC
\SimRestLc%, AI \SimRestAi%, BLA \SimRestBla%, vmPFC \SimRestVmpfc%, BNST \SimRestBnst%; spontaneous
entry \SimSpontH%/\SimSpontA%; noise scan: entry \SimNoiseEnterLow/\SimNoiseEnterMid/\SimNoiseEnterHigh%
for low/standard/high noise (steep), persistence \SimNoisePersistLow–\SimNoisePersistHigh%.
Sim2 lesions (\SimLesionTrials trials; sets \SimLesionSetTrials): full \SimLesionFull%; removing bnst
\SimLesionNoBnst%, insula \SimLesionNoInsula%, vmpfc \SimLesionNoVmpfc%, lc \SimLesionNoLc%,
hpc \SimLesionNoHpc%, bla \SimLesionNoBla%, dacc \SimLesionNoDacc%. Any single change alone max
\SimLesionAloneMax%, best pair \SimLesionPairMax%, best triple (bnst+insula+vmpfc) \SimLesionTripleMax%,
second \SimLesionTripleSecond%. Cue response barely changes (\SimLesionCueHealthy vs \SimLesionCueFull).
Sim3: cue scan weak cue CeA \SimGenCueWeakH vs \SimGenCueWeakA; threat scan: anxiety persists at
\SimGenThreatMinPersist% already at threat \SimGenThreatMin, \SimGenThreatRangeLo–\SimGenThreatRangeHi%
over the mid range, healthy max \SimGenThreatHealthyMax% (generalisation to weak threats). Safety signal
to vmPFC (0–\SimSafeMaxInput for 2 s) ends only \SimSafeNone→\SimSafeMax% of states (barely better than
none), vs \SimSafeIntactNone→\SimSafeIntactMax% when the vmPFC brake is intact: the deficit sits in the
vmPFC projections, not in vmPFC activity. Median state lifetime \SimLifeA s vs \SimLifeIntact s with
intact brake (\SimLifeStates states).
Sim4 FC: rest scans \SimFcRestQuiet of \SimFcRestTotal quiet (<5% in state; state share \SimFcRestShare%);
state scans \SimFcStateKept of \SimFcStateTotal stayed. AI–BLA \SimFcAiBlaH/R/S, AI–dACC, BLA–dACC
(largest: \SimFcBlaDaccH → \SimFcBlaDaccR → \SimFcBlaDaccS), BLA–vmPFC barely changes
(\SimFcBlaVmpfcH/R/S) despite the weaker brake, BNST–vmPFC turns negative in the state
(\SimFcBnstVmpfcS), AI–BNST, BNST–LC rise. Compare: sylvester2012functional, etkin2009disrupted,
xu2019anxious, kim2009structural.
Sim5 treatments: persistence none \SimTxNone%, SSRI \SimTxSsri%, benzo \SimTxBenzo%, CBT \SimTxCbt%,
combo \SimTxCombo%; ending formed states (\SimTxStates states) \SimTxNoneEnd, \SimTxSsriEnd,
\SimTxBenzoEnd, \SimTxCbtEnd, \SimTxComboEnd%; cue CeA \SimTxNoneCue, \SimTxSsriCue, \SimTxBenzoCue,
\SimTxCbtCue, \SimTxComboCue, healthy \SimTxHealthyCue. Compare bandelow2015efficacy,
bandelow2017treatment, harmer2006antidepressant, kircher2013effect, reinecke2018early.
Sim6 slow layer: at a = 0.8, 7 days → \SimStressSeven%, 14 days → \SimStressTwoWeeks%, 21 days →
\SimStressThreeWeeks% anxiety-prone 12 weeks after the stress; weak stressor (0.6) 21 d \SimStressWeakThree%,
28 d \SimStressWeakFour%, 42 d \SimStressWeakSix%; strong (1.0) 7 d \SimStressStrongSeven%, 14 d
\SimStressStrongTwo%; without regulatory loss (k_y = 0) 14 d \SimStressNoYTwo%, 21 d \SimStressNoYThree%.
Hassles alone for two years: \SimHassleShare%. Onset under continuous stress: median \SimOnsetWeak,
\SimOnsetMid, \SimOnsetStrong days for a = 0.6, 0.8, 1.0. y = \SimYEndStress at end of 56-day stress,
\SimYEight eight weeks later (regulatory loss recovers, sensitisation persists, cf vyas2004recovery,
radley2005reversibility). In the 14-day course \SimCourseTwoShare% are anxiety-prone at day 365; late
persistence after hassles in them \SimLatePersistAnx%, load \SimLateLoadAnx. Table loads: healthy
\SimTableLoadHealthy, full anxiety \SimTableLoadFull.

## Honest limitations to state
All parameters hand-set, nothing fitted. BNST is less active at rest in the anxiety network because its
drive was lowered. Spontaneous entry depends steeply on noise. Safety signals to vmPFC barely work.
Anxious states last ~1.5 min, not hours. Slow-layer thresholds come from hand-set L0 and k_x. Once
sensitised (x high), subjects do not recover without treatment within the follow-up. Amygdala–vmPFC FC
barely changes although the brake is weaker.
