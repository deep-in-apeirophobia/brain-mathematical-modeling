# A Wilson–Cowan Network Model of Major Depressive Disorder: Design Document

Nov 9, 2026 · @Atrin

## Summary

This document specifies an eight-region Wilson–Cowan network model of major depressive disorder (MDD). Each region is an excitatory–inhibitory population pair. Regions are linked by excitatory long-range projections, and top-down control works through each target's local inhibitory cells.

The regions are anterior cingulate cortex (ACC), amygdala, anterior insula, dorsolateral prefrontal cortex (dlPFC, central executive network), medial prefrontal cortex (mPFC, default mode network), hippocampus, mediodorsal thalamus and ventral striatum. MDD is represented as ten separate parameter changes, each tied to a published finding. Each can be switched off alone to test which one produces which symptom-like behaviour.

The central prediction is dynamical. In the healthy network, a negative event drives a brief limbic response that dies away. In the MDD network, the amygdala–ACC–thalamic loop becomes bistable, so the same event leaves a self-sustaining negative-affect state. Treatments are modelled as perturbations that either reset that state or remove the bistability. Section 6 explains how each treatment works, including how the dlPFC controls the hippocampus and how psilocybin and ketamine act on the default mode network. Section 7 compares the healthy and MDD networks across five simulation protocols. The model runs in Python.

## 1. Design goals and scope

The model should answer four questions:

1. Can a small set of literature-based changes reproduce the main MDD circuit findings at once? These are an over-reactive and slow-to-recover amygdala, an over-active ACC coupled to the default mode network, an under-active dlPFC, an over-engaged salience network and a blunted reward response.
2. Which change is necessary or sufficient for each finding? Every MDD change is a separate switch, so each can be removed in a "virtual lesion" test.
3. Why do negative states persist, and what moves the system out of them? This is a question about bistability and its bifurcations.
4. Does the model produce resting-state functional connectivity that can be compared with real fMRI?

### Why Wilson–Cowan

The Wilson–Cowan formalism describes each region as the mean firing of an excitatory and an inhibitory population (Wilson & Cowan, 1972, 1973). It has three features this question needs. Explicit inhibitory populations let top-down control act through local interneurons, which is also where ketamine acts. The model has well-understood bifurcations, including bistability (up and down states) and oscillations. It is cheap enough for parameter sweeps, and it is the standard local unit in whole-brain models (Breakspear, 2017; Deco et al., 2014; Abeysuriya et al., 2018).

### The eight regions

| Region | What the node represents | Network | Role in the model | Main MDD finding it must reproduce |
| --- | --- | --- | --- | --- |
| ACC | Subgenual and pregenual ACC (Brodmann areas 25 and 32) | Affective hub; bridges salience and default mode | Turns limbic salience into sustained negative affect; drives mPFC | Over-active; over-coupled to the default mode network (Greicius et al., 2007) |
| AMY | Basolateral and central amygdala | Salience / affective | Detects and tags emotionally salient input | Over-reacts to negative stimuli and stays active longer (Sheline et al., 2001; Siegle et al., 2002) |
| AI | Anterior insula | Salience network hub | Interoception; switches the brain between default mode and executive networks (Sridharan et al., 2008) | Over-responds to negative input; salience network expanded (Lynch et al., 2024) |
| dlPFC | Dorsolateral PFC, left-weighted | Central executive | Cognitive control; top-down inhibition of ACC, mPFC and amygdala | Under-active; frontoparietal network under-connected (Kaiser et al., 2015) |
| mPFC | Ventromedial and medial PFC | Default mode network | Self-referential thought; regulates amygdala through inhibitory interneurons | Fails to regulate amygdala during reappraisal (Johnstone et al., 2007) |
| HPC | Hippocampus, anterior/ventral | Default mode / memory | Context and memory input to mPFC, ventral striatum and amygdala | Smaller volume (Schmaal et al., 2016); weaker prefrontal pathway (Godsil et al., 2013) |
| MDT | Mediodorsal thalamus | Thalamic relay | Closes limbic–cortical and striatal loops back to PFC (Mitchell, 2015) | Larger contribution to the sgACC–default mode network (Greicius et al., 2007) |
| VS | Nucleus accumbens / ventral striatum | Reward | Converts dopamine reward signals into motivation (Haber & Knutson, 2010) | Blunted response to reward (Pizzagalli et al., 2009) |

**One design choice to check.** The ACC node here is the ventral (subgenual/pregenual) ACC, where depression findings converge. The dorsal ACC's salience role is folded into the anterior insula node. Splitting ACC into dorsal and ventral nodes is the first extension in Section 9 if you want the salience network modelled as three regions.

**Out of scope for version 1.** The hypothalamus and HPA axis, brainstem monoamine nuclei, lateral habenula, orbitofrontal and posterior cingulate cortex are not explicit nodes. Monoamines enter as gain and drive parameters, and hemispheres are averaged.

## 2. Model equations

The model has 16 state variables: an excitatory activity E\_X and an inhibitory activity I\_X for each of the eight regions X. Each region has its own pair of equations, and its inputs are listed explicitly below. The equations are grouped into four systems.

### Common form

Every region obeys the Wilson–Cowan rate equations. Only its inputs h differ:

```latex
\tau_E \frac{dE_X}{dt} = -E_X + (1 - E_X)\, S_E\!\left(h^{E}_{X}\right) + \sigma\,\xi_X(t), \qquad \tau_I \frac{dI_X}{dt} = -I_X + (1 - I_X)\, S_I\!\left(h^{I}_{X}\right)
```

```latex
S_E(x) = \frac{1}{1 + e^{-a_E (x - \theta_E)}}, \qquad S_I(x) = \frac{1}{1 + e^{-a_I (x - \theta_I)}}
```

The (1 − E) factor is the refractory term of the original model. ξ is white noise, applied to excitatory populations only. Two kinds of long-range weight appear below. A weight w\_{Y→X} is an excitatory projection onto X's excitatory cells. A weight v\_{Y→X} is an excitatory projection onto X's inhibitory cells, which inhibits X overall (feed-forward inhibition). This is how top-down control is built. Inputs u\_X(t) are experimental stimuli: emotional events, task demands, TMS or DBS.

### System 1 · Salience and affective: ACC, amygdala, anterior insula

The ACC integrates limbic, insular, default-mode, hippocampal and thalamic input. The dlPFC restrains it through its interneurons.

```latex
\begin{aligned} h^{E}_{ACC} &= c^{ACC}_{EE} E_{ACC} - c^{ACC}_{EI} I_{ACC} + P_{ACC} + w_{AMY\to ACC}E_{AMY} + w_{AI\to ACC}E_{AI} + w_{mPFC\to ACC}E_{mPFC} + w_{HPC\to ACC}E_{HPC} + w_{MDT\to ACC}E_{MDT} + u_{ACC}(t) \\ h^{I}_{ACC} &= c_{IE}E_{ACC} - c_{II}I_{ACC} + v_{dlPFC\to ACC}E_{dlPFC} + u^{I}_{ACC}(t) \end{aligned}
```

The amygdala is excited by ACC, insula and hippocampus. It is regulated by mPFC (ventromedial) and dlPFC through its interneurons.

```latex
\begin{aligned} h^{E}_{AMY} &= c^{AMY}_{EE} E_{AMY} - c^{AMY}_{EI} I_{AMY} + P_{AMY} + w_{ACC\to AMY}E_{ACC} + w_{AI\to AMY}E_{AI} + w_{HPC\to AMY}E_{HPC} + u_{AMY}(t) \\ h^{I}_{AMY} &= c_{IE}E_{AMY} - c_{II}I_{AMY} + v_{mPFC\to AMY}E_{mPFC} + v_{dlPFC\to AMY}E_{dlPFC} \end{aligned}
```

The anterior insula receives limbic and thalamic input and sends the switching signals in Systems 2 and 3.

```latex
\begin{aligned} h^{E}_{AI} &= c^{AI}_{EE} E_{AI} - c^{AI}_{EI} I_{AI} + P_{AI} + w_{AMY\to AI}E_{AMY} + w_{ACC\to AI}E_{ACC} + w_{MDT\to AI}E_{MDT} + u_{AI}(t) \\ h^{I}_{AI} &= c_{IE}E_{AI} - c_{II}I_{AI} \end{aligned}
```

### System 2 · Central executive: dlPFC

The dlPFC is driven by the insula's switch signal and by thalamic relay. Task demands and TMS enter through u\_dlPFC.

```latex
\begin{aligned} h^{E}_{dlPFC} &= c^{dlPFC}_{EE} E_{dlPFC} - c^{dlPFC}_{EI} I_{dlPFC} + P_{dlPFC} + w_{AI\to dlPFC}E_{AI} + w_{MDT\to dlPFC}E_{MDT} + u_{dlPFC}(t) \\ h^{I}_{dlPFC} &= c_{IE}E_{dlPFC} - c_{II}I_{dlPFC} \end{aligned}
```

### System 3 · Default mode and memory: mPFC, hippocampus

The mPFC is excited by amygdala, ACC, hippocampus and thalamus. The insula and the dlPFC suppress it through its interneurons, which produces task-induced default-mode deactivation.

```latex
\begin{aligned} h^{E}_{mPFC} &= c^{mPFC}_{EE} E_{mPFC} - c^{mPFC}_{EI} I_{mPFC} + P_{mPFC} + w_{AMY\to mPFC}E_{AMY} + w_{ACC\to mPFC}E_{ACC} + w_{HPC\to mPFC}E_{HPC} + w_{MDT\to mPFC}E_{MDT} \\ h^{I}_{mPFC} &= c_{IE}E_{mPFC} - c_{II}I_{mPFC} + v_{AI\to mPFC}E_{AI} + v_{dlPFC\to mPFC}E_{dlPFC} \end{aligned}
```

The hippocampus receives amygdala, mPFC and dlPFC input. The dlPFC reaches it twice: an excitatory component (w), which Li et al. (2021) found weakened in MDD, and a projection onto its interneurons (v), which carries memory suppression (Section 6).

```latex
\begin{aligned} h^{E}_{HPC} &= c^{HPC}_{EE} E_{HPC} - c^{HPC}_{EI} I_{HPC} + P_{HPC} + w_{AMY\to HPC}E_{AMY} + w_{mPFC\to HPC}E_{mPFC} + w_{dlPFC\to HPC}E_{dlPFC} \\ h^{I}_{HPC} &= c_{IE}E_{HPC} - c_{II}I_{HPC} + v_{dlPFC\to HPC}E_{dlPFC} \end{aligned}
```

### System 4 · Subcortical relay and reward: mediodorsal thalamus, ventral striatum

Both nodes have weak local recurrence (c\_EE = 6), because thalamic relay cells and striatal projection neurons have little recurrent excitation. The thalamus collects limbic, prefrontal and striatal input and returns it to cortex. The striatum → thalamus weight is a net disinhibition through the ventral pallidum, which is not modelled explicitly.

```latex
\begin{aligned} h^{E}_{MDT} &= c^{MDT}_{EE} E_{MDT} - c^{MDT}_{EI} I_{MDT} + P_{MDT} + w_{AMY\to MDT}E_{AMY} + w_{ACC\to MDT}E_{ACC} + w_{dlPFC\to MDT}E_{dlPFC} + w_{mPFC\to MDT}E_{mPFC} + w_{VS\to MDT}E_{VS} \\ h^{I}_{MDT} &= c_{IE}E_{MDT} - c_{II}I_{MDT} \end{aligned}
```

The ventral striatum receives limbic, prefrontal and hippocampal input. Reward arrives as a dopamine-scaled input g\_DA · r(t).

```latex
\begin{aligned} h^{E}_{VS} &= c^{VS}_{EE} E_{VS} - c^{VS}_{EI} I_{VS} + P_{VS} + w_{AMY\to VS}E_{AMY} + w_{ACC\to VS}E_{ACC} + w_{mPFC\to VS}E_{mPFC} + w_{HPC\to VS}E_{HPC} + w_{dlPFC\to VS}E_{dlPFC} + g_{DA}\, r(t) \\ h^{I}_{VS} &= c_{IE}E_{VS} - c_{II}I_{VS} \end{aligned}
```

### Readout: simulated BOLD and connectivity

To compare with fMRI, each region's excitatory activity drives a Balloon–Windkessel hemodynamic model (Friston et al., 2000), with standard constants (κ = 0.65, γ = 0.41, τ = 0.98 s, α = 0.32, ρ = 0.34, V₀ = 0.02). The BOLD signal is sampled at TR = 1 s after a 20 s burn-in. Functional connectivity is the Pearson correlation between regions' BOLD series.

## 3. Connectivity

The circuit has 36 directed projections; dlPFC → hippocampus has both an excitatory and an inhibitory component. At its core is a limbic–thalamic loop (amygdala → mediodorsal thalamus → ACC ↔ amygdala) that can sustain itself, held in check by inhibition from dlPFC and mPFC. The diagram shows the main connections; the table lists every weight.

&#91;embedded content: Main connections of the eight-node model · 4 systems; weaker edges are in the table below\]

Dashed lines are projections onto the target's interneurons, so they inhibit it. Solid lines excite. The insula both drives dlPFC and suppresses mPFC, the "switch" between executive and default-mode states (Sridharan et al., 2008).

The matrix view below shows every interaction at once: which region drives which, with what sign and strength, and how MDD shifts each one.

&#91;image: Signed connectivity matrices of the eight-region model, healthy and MDD change\]

*Figure 1. Signed connectivity of the model. Left: healthy weights (red excites the target, blue inhibits it through its interneurons). Right: change in MDD.*

### All projections

Weights are healthy baseline values, before global coupling G = 1. "Onto" says which target population the projection reaches.

| Source → target | Onto | Weight | Basis |
| --- | --- | --- | --- |
| AMY → ACC | E | 1.0 | Dense amygdala–ACC connections (Ghashghaei et al., 2007) |
| AMY → AI | E | 0.6 | Salience network coupling (Menon & Uddin, 2010) |
| AMY → MDT | E | 0.6 | Amygdala input to magnocellular MD (Ray & Price, 1993) |
| AMY → VS | E | 0.6 | Basolateral amygdala input to accumbens (Haber & Knutson, 2010) |
| AMY → mPFC | E | 0.4 | Amygdala–prefrontal dialogue (Ghashghaei et al., 2007) |
| AMY → HPC | E | 0.4 | Amygdala tags hippocampal memories † |
| ACC → AMY | E | 0.6 | ACC sends more to amygdala than it receives (Ghashghaei et al., 2007) |
| ACC → mPFC | E | 0.6 | sgACC–default mode coupling (Greicius et al., 2007) |
| ACC → MDT | E | 0.5 | Corticothalamic feedback (Mitchell, 2015) |
| ACC → VS | E | 0.4 | Cortico-striatal reward loop (Haber & Knutson, 2010) |
| ACC → AI | E | 0.4 | Salience network coupling (Seeley et al., 2007) |
| AI → ACC | E | 0.5 | Salience network coupling (Seeley et al., 2007) |
| AI → AMY | E | 0.5 | Interoceptive salience to amygdala (Craig, 2009) |
| AI → dlPFC | E | 0.6 | Insula engages the executive network (Sridharan et al., 2008) |
| AI → mPFC | I | 0.6 | Insula disengages the default mode network (Sridharan et al., 2008) |
| dlPFC → ACC | I | 0.9 | Top-down control; TMS target logic (Fox et al., 2012) |
| dlPFC → mPFC | I | 1.2 | Task-induced default-mode deactivation (Fox et al., 2005) |
| dlPFC → AMY | I | 0.3 | Reappraisal reduces amygdala activity (Buhle et al., 2014) |
| dlPFC → MDT | E | 0.4 | Corticothalamic feedback (Mitchell, 2015) |
| dlPFC → VS | E | 0.2 | Weak dlPFC–ventral striatal link (Haber & Knutson, 2010) |
| dlPFC → HPC | E | 0.3 | Supports encoding; reduced in MDD (Li et al., 2021). A second projection onto hippocampal interneurons (onto I, weight 0.8) carries memory suppression (Anderson et al., 2004) |
| mPFC → AMY | I | 0.7 | Ventromedial regulation of amygdala (Etkin et al., 2011) |
| mPFC → ACC | E | 0.6 | Default mode–sgACC coupling (Greicius et al., 2007) |
| mPFC → VS | E | 0.5 | Medial PFC input to accumbens (Haber & Knutson, 2010) |
| mPFC → MDT | E | 0.4 | Corticothalamic feedback (Ray & Price, 1993) |
| mPFC → HPC | E | 0.2 | Indirect, through nucleus reuniens † |
| HPC → mPFC | E | 0.8 | Direct hippocampal–prefrontal projection (Barbas & Blatt, 1995; Godsil et al., 2013) |
| HPC → VS | E | 0.6 | Ventral hippocampus to accumbens (Lisman & Grace, 2005) |
| HPC → AMY | E | 0.3 | Contextual input to amygdala † |
| HPC → ACC | E | 0.4 | Hippocampal–subgenual projection (Barbas & Blatt, 1995) |
| MDT → ACC | E | 0.6 | MD projections to medial PFC (Ray & Price, 1993) |
| MDT → mPFC | E | 0.6 | MD projections to medial PFC (Ray & Price, 1993) |
| MDT → dlPFC | E | 0.6 | MD as higher-order relay for PFC (Mitchell, 2015) |
| MDT → AI | E | 0.3 | Thalamo-insular relay † |
| VS → MDT | E | 0.3 | Net disinhibition through ventral pallidum (Haber & Knutson, 2010) |

Weights marked † are plausible placeholders without a specific quantitative source. All weights are relative strengths to be refined by fitting (Section 8), not tract-tracing densities.

### Evidence review: the dlPFC control route, and where the amygdala fits

The dlPFC does reach the subgenual ACC, the default mode network, the hippocampus and the amygdala. None of these links is a direct inhibitory wire, though. Each passes through intermediate regions and local interneurons, and its sign can change with brain state. The table grades each link; the paragraphs after it answer the four questions in turn.

| Link | What the evidence shows | Strength | What it means for the model |
| --- | --- | --- | --- |
| dlPFC → sgACC, anatomy | Direct dlPFC–area 25 connections are weak to sparse. The main route is serial: dlPFC (area 46) → pregenual area 32 → area 25. About 20% of area 32 synapses in area 25 land on inhibitory interneurons (Joyce et al., 2020) | Strong (primate tracing) | Disynaptic route through pregenual ACC; can inhibit or excite |
| dlPFC → sgACC, causal | Single dlPFC pulses activated sgACC in 4 of 9 people (Vink et al., 2018). sgACC fell during a working-memory task but not at rest (Grosshagauer et al., 2024; n = 20, d = 0.61). Intracranial recordings show polysynaptic responses at 25–500 ms, with high-frequency suppression in one of two patients (Trapp et al., 2025; Solomon et al., 2026) | Moderate that it reaches sgACC; weak that it inhibits directly | State-dependent; inhibition appears when dlPFC is engaged |
| Anticorrelation predicts TMS response | r ≈ −0.55 in samples of about 25 (Weigand et al., 2018). In 295 patients, r = −0.16 (3% of variance), driven by a subgroup with burst breathing (Elbau et al., 2023) | Weak to moderate | Part of the anticorrelation is physiological or global-signal artefact (Murphy & Fox, 2017) |
| sgACC → dlPFC (reverse) | In MDD, ventral ACC activity predicted later falls in dorsal cortex (Hamilton et al., 2011). Depressed adolescents had stronger inhibitory rostral ACC → dlPFC effective connectivity (Jamieson et al., 2022; 94 vs 91) | Moderate | Make the switch mutual: add ACC → dlPFC interneurons |
| dlPFC → default mode network | Stimulating an executive node made the DMN couple negatively with it, mainly at mPFC, not PCC (Chen et al., 2013; n = 22). TMS in MDD induced dlPFC–mPFC anticorrelation (Liston et al., 2014). The insula, not the dlPFC, sits atop the switching hierarchy (Sridharan et al., 2008; Zhou et al., 2018) | Moderate (causal, in healthy people) | Keep direct dlPFC ⊣ mPFC; insula as the switch |
| sgACC → default mode network | sgACC–DMN hyperconnectivity tracks rumination (Greicius et al., 2007, d = 1.01; Berman et al., 2011, r = 0.68), but it is undirected. Ventral ACC and mPFC are mutually reinforcing (Hamilton et al., 2011). sgACC is best seen as an affective node coupled to the anterior DMN (Andrews-Hanna et al., 2010; Hamilton et al., 2015) | Weak for direction | Keep ACC ↔ mPFC symmetric; integration, not take-over |
| Quieting sgACC → DMN | DBS lowered area 25 and frontopolar area 10 but raised PCC and dlPFC (Mayberg et al., 2005). A single rTMS session lowered DMN–sgACC connectivity (Singh et al., 2019; n = 23 healthy). Ketamine lowered PCC–pregenual ACC and mPFC connectivity (Scheidegger et al., 2012) | Moderate, mixed | Reduces anterior DMN coupling, not the whole DMN |
| dlPFC ⊣ hippocampus | Suppressing a memory raises right dlPFC and lowers hippocampal activity (Anderson et al., 2004; Benoit & Anderson, 2012, N = 36). Causal models favour top-down control (exceedance probability 0.75–0.95), though coupling estimates are weak (Benoit et al., 2015; Gagnepain et al., 2014). Hippocampal GABA predicts the negative coupling, r = −0.57 (Schmitz et al., 2017) | Moderate | dlPFC → hippocampal interneurons, with gain set by local GABA |
| Memory control in MDD | Suppression-induced forgetting: g = 0.05 in depression vs 0.28 in healthy groups (Stramaccia et al., 2021). Depressed people forget negative material only with a substitute thought (Joormann et al., 2009). Suppression training lowered depression scores (Mamat & Anderson, 2023; N = 120, non-clinical) | Moderate behavioural, weak neural | Weakened dlPFC → hippocampus control is defensible |
| dlPFC ⊣ amygdala | Suppressing intrusions lowers memory and emotion in parallel: frontal → amygdala coupling turned negative for negative intrusions (Gagnepain et al., 2017; N = 22). Lateral PFC supplies only \~6% of prefrontal neurons projecting to the amygdala (Ghashghaei et al., 2007) | Weak to moderate | Keep weak; most control goes through mPFC |
| mPFC ⊣ amygdala | Infralimbic cortex → intercalated cells inhibits amygdala output in extinction (Quirk & Mueller, 2008). vmPFC–amygdala coupling r = −0.63 in controls but +0.57 in MDD (Johnstone et al., 2007) | Strong in rodents, moderate in humans | In MDD, this regulator weakens or flips sign |
| Amygdala → hippocampus (memory) | Basolateral amygdala strengthens consolidation of arousing memories (McGaugh, 2004). Amygdala and hippocampus are recruited when emotional memories are recalled a year later (Dolcos et al., 2005). In MDD, amygdala activity at encoding predicts later memory for negative pictures and correlates with symptoms, r = 0.63 (Hamilton & Gotlib, 2008) | Strong for encoding, moderate for retrieval | Amygdala boosts hippocampal storage of negative events |
| Amygdala in autobiographical recall | In MDD the amygdala is over-active when recalling negative memories (trait-like) and under-active when recalling positive ones (Young et al., 2016; N = 160). Amygdala neurofeedback to positive memories improved symptoms (Young et al., 2017; 12 of 19 responded vs 2 of 17) | Moderate | Retrieval loop: hippocampus → amygdala → ACC |

**How does the dlPFC affect the ACC?** Mostly indirectly. In monkeys, the dlPFC barely projects to area 25. Its signal reaches it through pregenual area 32, which contacts both excitatory and inhibitory cells in area 25 (Joyce et al., 2020). So the net effect is not fixed. In humans, stimulating the dlPFC does change sgACC activity, but it lowers it reliably only while the dlPFC is engaged in a task (Grosshagauer et al., 2024). The influence also runs the other way: in depression, the ventral ACC inhibits the dlPFC more strongly (Jamieson et al., 2022). The dlPFC–sgACC relationship is a two-way tug of war, which is the mutual inhibition in Ramirez-Mahaluf et al. (2017).

**Does it inhibit the sgACC, which then releases the DMN?** Each link has some support, but no study has tested the full chain. Executive stimulation does suppress the default mode network, mainly at mPFC (Chen et al., 2013). sgACC–DMN coupling tracks rumination, but there is no evidence that sgACC "drives" the DMN; the two reinforce each other (Hamilton et al., 2011). Quieting sgACC with DBS lowers anterior DMN activity while raising PCC (Mayberg et al., 2005), so the DMN is not released as a whole. The model gives a sharper answer (Figure 7). With MDD coupling, engaging dlPFC lowered mPFC by 0.11 but ACC by only 0.01, and cutting the direct dlPFC → mPFC link abolished the DMN effect. Once dlPFC → ACC coupling was strengthened to 2.5× healthy, as after TMS-like plasticity, engaging dlPFC lowered ACC by 0.44, mPFC by 0.33 and amygdala by 0.37. With the direct route cut, mPFC still fell by 0.25, so about three-quarters of the DMN effect then ran through the ACC. The route you describe exists in the model, but only after plasticity has strengthened it.

&#91;image: Bar chart: change in ACC, mPFC, hippocampus and amygdala while dlPFC is engaged, under four conditions\]

*Figure 7. Change in ACC, mPFC, hippocampus and amygdala while dlPFC is engaged, MDD network in its negative state, with and without the direct dlPFC → mPFC route, before and after strengthening dlPFC → ACC.*

**How does the dlPFC affect the hippocampus?** It suppresses it when told to stop a memory. There is no direct projection, so the signal is thought to travel through the ACC to entorhinal interneurons, or through the thalamic nucleus reuniens to hippocampal interneurons (Anderson & Floresco, 2022). Local GABA does the inhibiting (Schmitz et al., 2017). Depression weakens this kind of forgetting (Stramaccia et al., 2021). In the model, the hippocampus barely moved when dlPFC was engaged without a memory cue (changes of 0.01 or less). This route matters only when a memory is being retrieved, as in Protocol 5.

**Where does the amygdala fit, and how do bad memories come back?** The amygdala acts at both ends of a memory's life. At encoding, it strengthens hippocampal storage of arousing events, and in depression this boost is biased toward negative material (Hamilton & Gotlib, 2008). At retrieval, a cue reactivates the hippocampal trace, which re-engages the amygdala. In depression the amygdala over-responds to negative memories and under-responds to positive ones (Young et al., 2016). From there it drives the ACC, which is how a memory can tip the model into its negative state. The amygdala can be inhibited by three routes. The main one is ventromedial PFC acting through intercalated inhibitory cells (Quirk & Mueller, 2008). Lateral PFC acts during reappraisal, mostly through ventrolateral and medial relays (Buhle et al., 2014). dlPFC acts in parallel with hippocampal suppression when intrusions are pushed away (Gagnepain et al., 2017). In depression, the ventromedial brake weakens or even reverses sign (Johnstone et al., 2007).

**Changes this suggests for version 2.**

1. Replace the direct dlPFC ⊣ ACC link with a serial dlPFC → pregenual ACC → subgenual ACC route that reaches both excitatory and inhibitory cells. This fits naturally with splitting the ACC node.
2. Add the reverse projection, ACC → dlPFC interneurons, so the switch is mutual.
3. Keep the direct dlPFC ⊣ mPFC link. Add a posterior cingulate node so anterior and posterior DMN can move in opposite directions, as they do under DBS.
4. Make the dlPFC → hippocampus inhibitory gain depend on a hippocampal GABA parameter, and gate it by retrieval.
5. Route most amygdala control through mPFC, and let the MDD set weaken or flip that weight.
6. Add amygdala → hippocampus encoding gain, so negative events are stored more strongly in MDD.

## 4. Baseline parameters

The healthy parameter set puts every region in a single low-activity resting state, with a bistable range close by. Local constants were chosen with a fixed-point scan of a single node. With c\_EE = 12, a node is bistable only for drives of about 1.0–1.25. With c\_EE = 16, it is bistable over a wide range, which is what the MDD changes exploit.

| Parameter | Symbol | Value | Note |
| --- | --- | --- | --- |
| Excitatory time constant | τ\_E | 10 ms | Population membrane and synaptic time scale |
| Inhibitory time constant | τ\_I | 20 ms | Slower inhibition gives stable fixed points, not oscillations |
| Excitatory sigmoid slope, threshold | a\_E, θ\_E | 1.3, 4.0 | From Wilson & Cowan's (1972) example set † |
| Inhibitory sigmoid slope, threshold | a\_I, θ\_I | 2.0, 3.7 | From Wilson & Cowan's (1972) example set † |
| Local E → E (cortex, amygdala, hippocampus) | c\_EE | 12 | Monostable at rest, bistable range nearby |
| Local E → E (thalamus, striatum) | c\_EE | 6 | Little recurrent excitation in relay and striatal cells |
| Local I → E | c\_EI | 10 | Same in every region |
| Local E → I | c\_IE | 8 | Same in every region |
| Local I → I | c\_II | 3 | Same in every region |
| Tonic drive | P\_X | ACC 0.4, AMY 0.4, AI 0.5, dlPFC 0.8, mPFC 0.7, HPC 0.6, MDT 1.6, VS 1.6 | mPFC and dlPFC higher: default-mode activity at rest, executive readiness |
| Global coupling | G | 1.0 | Scales every long-range weight |
| Noise | σ | 0.012 | On excitatory populations only |
| Dopamine reward gain | g\_DA | 1.0 | Scales reward input to ventral striatum |
| Integration | dt | 0.5 ms | Euler–Maruyama; E clipped to \[0, 1\] |

The coupling constants (c\_EE to c\_II) differ from Wilson and Cowan's original 16/12/15/3, which produce oscillations. Here the aim is clean up and down states rather than rhythms. Oscillatory markers, such as the theta and beta/gamma changes Fang and Yang (2023) targeted, are an extension (Section 9).

## 5. Modelling MDD

MDD is ten parameter changes, each a separate switch tied to a finding. A single scale λ moves all of them together from healthy (λ = 0) to full MDD (λ = 1), which gives a one-dimensional "illness severity" axis for bifurcation analysis.

| # | Switch | Change from healthy | Finding it represents | Evidence |
| --- | --- | --- | --- | --- |
| 1 | Amygdala excitability | c\_EE 12 → 16; tonic drive −0.45 | Over-reactive, slow-to-recover amygdala | Sheline et al., 2001; Siegle et al., 2002; Li et al., 2021 |
| 2 | ACC excitability | c\_EE 12 → 16; tonic drive −0.45 | Over-active subgenual cingulate | Drevets et al., 1997; Mayberg et al., 1999 |
| 3 | Insula salience | Drive +0.15; insula → amygdala and → ACC ×1.3 | Salience network over-engaged and expanded | Hamilton et al., 2012; Lynch et al., 2024 |
| 4 | dlPFC hypoactivity | Drive −0.25 | Under-active dlPFC | Mayberg et al., 1999; Kaiser et al., 2015 |
| 5 | Weak top-down control | dlPFC → ACC ×0.5, → mPFC ×0.6, → amygdala ×0.5, → hippocampus ×0.5 | Lost dlPFC–sgACC anticorrelation; weaker dlPFC → hippocampus drive | Fox et al., 2012; Li et al., 2021 |
| 6 | Weak ventromedial regulation | mPFC → amygdala ×0.5 | Failed mPFC–amygdala inverse coupling during reappraisal | Johnstone et al., 2007 |
| 7 | ACC–default mode coupling | ACC ↔ mPFC ×1.5 | sgACC joins the default mode network | Greicius et al., 2007; Sheline et al., 2010 |
| 8 | Hippocampal output | All hippocampal outputs ×0.7 | Smaller hippocampus; weak hippocampal–prefrontal pathway | Schmaal et al., 2016; Godsil et al., 2013 |
| 9 | Reward blunting | Striatal drive −0.2; dopamine gain ×0.5 | Blunted striatal reward response; lower reward sensitivity | Pizzagalli et al., 2009; Huys et al., 2013 |
| 10 | Thalamic loop | Amygdala → MDT and MDT → ACC ×1.3 | Larger thalamic contribution to the sgACC network | Greicius et al., 2007 |

One design choice needs flagging. Switches 1 and 2 raise local recurrence and lower tonic drive together. Recurrence alone makes the amygdala and ACC switch on spontaneously from noise. Lowering the drive keeps the resting state low, so negative states need a trigger, and it deepens both basins. Li et al. (2021) instead fitted MDD as weaker recurrent inhibition in the amygdala. Both routes make the node bistable, and fitting should decide between them.

### From model readouts to symptoms

| Readout | How it is measured | Symptom or finding it stands for |
| --- | --- | --- |
| Persistence | Time the ACC stays above 0.15 after a 0.5 s amygdala input | Sustained negative affect; rumination |
| Reward response | Ventral striatum response to a 0.5 s reward input | Anhedonia |
| Control response | dlPFC response to a 2 s task input | Poor concentration; weak cognitive control |
| Resting activity | Mean E per region over 30 s with no input | Tonic over- or under-activity |
| Functional connectivity | BOLD correlations at rest and inside the negative state | Network findings in Sections 1–3 |

## 6. Treatments as perturbations

The model distinguishes two kinds of treatment. State-resetting treatments push the system out of the negative attractor but leave the bistability in place, so a later event can re-trap it. Parameter-changing treatments alter the circuit itself, which can shrink or remove the negative attractor.

| Treatment | Implementation in the model | Kind | Mechanistic basis |
| --- | --- | --- | --- |
| SSRI-like | Tonic inhibitory input to amygdala (−0.3) and ACC (−0.2) | Resets state; damps reactivity | 5-HT1A activation in ventral ACC (Ramirez-Mahaluf et al., 2017); early amygdala normalisation (Godlewska et al., 2012) |
| DBS-like | Continuous drive (+1.5) to ACC interneurons while on | Resets state; protective while on | Subcallosal cingulate DBS (Mayberg et al., 2005); interneuron stimulation (Ramirez-Mahaluf et al., 2017) |
| TMS-like, acute | Ten 300 ms bursts (+2.0) to dlPFC, once a second | Attempts a reset through dlPFC → ACC inhibition | Left dlPFC rTMS; effect depends on dlPFC–sgACC coupling (Fox et al., 2012) |
| TMS-like with plasticity | The same bursts, plus dlPFC drive restored and dlPFC → ACC inhibition strengthened to 2.5× healthy | Resets and changes parameters | Accelerated iTBS normalises sgACC connectivity (Liston et al., 2014; Cole et al., 2022) |
| Ketamine-like | For 20 s: amygdala and ACC recurrence ×0.7 (NMDA block) and dlPFC disinhibition. Then hippocampal outputs, dlPFC drive and top-down weights restored | Transient surge, then parameter change | NMDA block on interneurons and synaptogenesis (Li et al., 2010); ventral hippocampus → mPFC pathway needed (Carreno et al., 2016) |
| CBT-like | dlPFC drive, dlPFC top-down and mPFC → amygdala regulation restored | Changes parameters | Reappraisal recruits dlPFC to regulate the amygdala (Ochsner & Gross, 2005; Buhle et al., 2014) |
| CBT-like + SSRI-like | Both together | Both | Combined treatment beats either alone (Cuijpers et al., 2023) |

All scenarios use the same protocol. A negative event (0.5 s amygdala input) at t = 1 s puts the MDD network into its negative state. Treatment starts at 10 s, and a second identical event arrives at 40 s. The readouts are: whether and how fast the ACC leaves the negative state; whether the second event re-traps it; and how large the response to the second event is (emotional blunting).

### How each treatment works on MDD

Each treatment acts on a different part of the circuit. In dynamical terms, the question is whether it moves the system's state, its parameters, or both.

- **SSRIs.** They block serotonin reuptake, so serotonin rises within hours, while mood improves over weeks. Early on, they reduce amygdala responses to negative faces and shift emotional bias within a week (Godlewska et al., 2012). Over weeks, they raise BDNF and plasticity (Harmer et al., 2017). In the model, the early effect is tonic inhibition of amygdala and ACC through 5-HT1A receptors. This pushes the system out of the negative state but also damps normal emotional responses, the "blunting" many patients report (Ramirez-Mahaluf et al., 2017).
- **Psychotherapy (CBT).** CBT trains people to notice, reappraise and disengage from negative thoughts. Reappraisal recruits dlPFC and lateral PFC and reliably lowers amygdala activity (Buhle et al., 2014). In the model, CBT strengthens top-down weights: dlPFC → ACC, dlPFC → amygdala, mPFC → amygdala and dlPFC → hippocampus. It changes parameters rather than resetting a state, so it works slowly but reduces vulnerability to the next event.
- **TMS.** Repeated magnetic pulses excite left dlPFC. Their benefit depends on how strongly that site is anticorrelated with the subgenual ACC (Fox et al., 2012). Accelerated protocols normalise sgACC connectivity (Liston et al., 2014). In the model, a burst only resets the negative state if dlPFC → ACC inhibition is strong enough. That makes plasticity in that pathway, not acute excitation, the key ingredient.
- **DBS.** High-frequency stimulation next to subgenual ACC acts like a functional inhibition of the region and its white-matter hub (Mayberg et al., 2005; Riva-Posse et al., 2014). In the model, DBS drives ACC interneurons. It resets the state fast and protects against new events while switched on, but it does not change the underlying parameters.
- **Ketamine.** It blocks NMDA receptors. Persistent attractor activity in cortex depends on slow NMDA-mediated recurrent excitation (Wang, 2001), so blocking it can collapse a sustained state within minutes. Ketamine also disinhibits prefrontal pyramidal cells, causing a glutamate surge that triggers BDNF and mTOR-dependent synapse growth (Li et al., 2010). It stops NMDA-dependent bursting in the lateral habenula (Yang et al., 2018). In the model, ketamine acutely weakens amygdala and ACC recurrence and disinhibits dlPFC; afterwards, hippocampal and dlPFC pathways are restored (Carreno et al., 2016).
- **Psilocybin.** See the default-mode subsection below.
- **ECT** (not modelled). It acts brain-wide, increases hippocampal volume (Oltedal et al., 2018) and is the strongest acute treatment. It would correspond to a large global reset plus plasticity.

### How the dlPFC can inhibit the hippocampus, and why it matters for CBT

When people are told to keep an unwanted memory out of mind, lateral PFC activity rises and hippocampal activity falls. Stronger prefrontal engagement and lower hippocampal activity predict more forgetting of the suppressed memory (Anderson et al., 2004). The PFC can therefore down-regulate the hippocampus on demand.

The route is indirect. Primate dlPFC sends few direct projections to the hippocampus. Its influence is thought to pass through intermediate regions, such as entorhinal and parahippocampal cortex, the cingulate, or the thalamic nucleus reuniens †. The hippocampus's own GABAergic interneurons then do the inhibiting: people with more hippocampal GABA suppress unwanted thoughts better (Schmitz et al., 2017). The model captures this as a projection from dlPFC onto hippocampal interneurons (v\_dlPFC→HPC = 0.8), active only when dlPFC is engaged. The same pathway also has a weaker excitatory component (w = 0.3) that supports encoding, the component Li et al. (2021) found reduced in MDD.

This matters for depression because intrusive negative memories and rumination are retrieval that keeps happening. If dlPFC control is weak, each retrieval re-activates amygdala and ACC through hippocampal outputs and can tip the system into the negative state. CBT does not train memory suppression directly. It does train the broader skill of disengaging from and reframing negative content, which uses the same prefrontal control systems. Training retrieval suppression itself has been reported to reduce intrusive thoughts and improve mood †. One caution: CBT has also been reported to raise hippocampal activity (Goldapple et al., 2004). Better control means using the hippocampus more selectively, not simply silencing it. Section 7 simulates intrusive memories with and without dlPFC suppression in healthy, MDD and post-CBT networks.

### Psilocybin, ketamine and the default mode network

Both drugs loosen the default mode network, by different mechanisms.

**Psilocybin.** Its metabolite psilocin activates serotonin 5-HT2A receptors, which are densest on deep-layer pyramidal neurons of association cortex, including default-mode regions. Acutely it desynchronises the DMN: regions that normally rise and fall together stop doing so. It changes connectivity more than three times as much as a stimulant control (Siegel et al., 2024). After therapy, brain modularity falls: networks become less segregated and talk to each other more, and the fall tracks clinical improvement (Daws et al., 2022). One account is that psychedelics relax the brain's strongest high-level beliefs, including the rigid self-focused thinking of depression (Carhart-Harris & Friston, 2019). In dynamical terms, they flatten the energy landscape so the system can leave deep attractors. A plasticity window follows. In the model, psilocybin adds independent fluctuations (×3 noise) to 5-HT2A-rich cortical nodes (ACC, mPFC, insula, dlPFC), which desynchronises them and lets the system escape.

**Ketamine.** Blocking NMDA receptors weakens the slow recurrent excitation that holds the ACC–default mode coupling in place. In healthy volunteers, ketamine reduces resting connectivity, including of the DMN (Scheidegger et al., 2012). In the model, this is the acute drop in amygdala and ACC recurrence. That collapses the negative state directly rather than shaking it loose.

The contrast is the model's main prediction about these drugs. Ketamine should end ruminative states quickly and reliably. Psilocybin should make them less stable and more variable, with the lasting benefit depending on what changes during the plasticity window afterwards.

## 7. Simulation protocols and first results

The MDD network reproduces the findings it was built for. It also produces three results that were not built in:

1. No single change creates persistent negative states; they need several changes together.
2. Acute TMS cannot reset the negative state unless dlPFC → ACC coupling is pushed well above healthy levels.
3. Resting connectivity barely differs between networks; the large connectivity changes appear only inside the negative state.

All results are means over noisy trials in model units. Figure numbers continue from Section 3.

### Protocol 1 · Negative event, reward and task probes

&#91;image: Healthy and MDD responses to negative event, reward and task; bifurcation along the MDD scale; resting activity\]

*Figure 2. Responses of the healthy and MDD networks to a negative event, reward and task input; the bifurcation along the healthy → MDD path; resting activity.*

A 0.5 s amygdala input produces a brief limbic response in the healthy network. ACC activity is back at baseline within 10 ms of stimulus offset. In the MDD network the same input switches amygdala, ACC, insula and mPFC into a sustained state that lasts for the rest of the 10 s trial (ACC 0.47 vs 0.03 at 10 s).

The ventral striatum's response to reward fell by 73% (0.21 → 0.06), and the dlPFC response to task input fell by 17% (0.40 → 0.33). Along the healthy → MDD path, the negative attractor first appears at λ ≈ 0.76. Up to that point the network is monostable and recovers from any event.

At rest with no events, the MDD network's anterior insula is 12% more active and its dlPFC 22% and ventral striatum 30% less active. The amygdala and ACC are about 11% *less* active, because of the compensating drive in switches 1 and 2. Their over-activity in this version is event-locked: it appears after a negative event, not at baseline.

### Protocol 2 · Virtual lesions

&#91;image: Virtual lesion results for persistence and reward response\]

*Figure 3. Persistence and reward response when each MDD change is removed alone, or added alone to the healthy network.*

No single change, added alone to the healthy network, produced persistence (0 for all ten). Removing amygdala or ACC excitability from the full MDD set cut persistence from 100% to 67%. Removing the insula, thalamic-loop or reward changes cut it to 83%. The remaining changes did not affect persistence at this event strength. The reward response depended only on the reward-blunting switch: 0.05 with it, 0.21 without. In this model, anhedonia and persistent negative affect are separable dimensions, which matches prediction 5 in Section 8.

### Protocol 3 · Functional connectivity

&#91;image: Simulated BOLD functional connectivity, healthy vs MDD vs MDD negative state\]

*Figure 4. Simulated BOLD connectivity at rest in both networks, and in the MDD network inside the negative state.*

| Connection | Healthy, rest | MDD, rest | MDD, negative state |
| --- | --- | --- | --- |
| ACC–mPFC (ACC–default mode) | 0.03 | 0.05 | 0.57 |
| dlPFC–ACC (executive control) | 0.06 | 0.05 | 0.56 |
| HPC–mPFC (memory–default mode) | −0.05 | −0.05 | 0.33 |
| AMY–ACC | 0.09 | 0.07 | 0.94 |
| AI–ACC (salience) | 0.16 | 0.13 | 0.94 |
| VS–mPFC | −0.03 | −0.03 | 0.56 |

At rest, connectivity barely differs between the networks. Inside the negative state, the limbic, salience and default-mode nodes lock together, and dlPFC follows them rather than opposing ACC. This is a testable prediction: patients' connectivity abnormalities should depend on whether they are in a negative or ruminative state during the scan.

### Protocol 4 · Treatments

&#91;image: Eight treatment scenarios applied to the MDD network\]

*Figure 5. Eight treatment scenarios applied to the MDD network in its negative state, followed by a second negative event.*

| Scenario | Left the negative state | Re-trapped by the second event | ACC peak after second event |
| --- | --- | --- | --- |
| No treatment | No | (still in it) | 0.51 |
| SSRI-like | After 10.7 s | 0 of 8 trials | 0.28 (blunted) |
| DBS-like | After 0.5 s | 0 of 8 | 0.09 (blunted while on) |
| TMS-like, coupling unchanged | No | (still in it) | 0.51 |
| TMS-like with plasticity (dlPFC → ACC 2.5× healthy) | After 0.5 s | 0 of 8 | 0.45 |
| Ketamine-like | After 0.5 s | 5 of 8 | 0.51 |
| CBT-like | After 15.3 s | 1 of 8 | 0.51 |
| CBT-like + SSRI-like | After 0.9 s | 0 of 8 | 0.22 |

State-resetting treatments act fast but leave vulnerability in place. The ketamine-like drug ended the negative state within a second, yet a second event re-trapped 5 of 8 trials. That fits ketamine's short-lived clinical effect and the need for repeated dosing. CBT-like changes acted slowly but left only 1 of 8 trials vulnerable, and combining them with an SSRI-like effect gave both speed and protection, in line with combined treatment beating either alone (Cuijpers et al., 2023).

Acute TMS bursts failed while dlPFC → ACC coupling stayed at its MDD value. In a separate sweep, bursts reset the state in 0 of 4 trials at healthy coupling, 3 of 4 at twice healthy coupling, and 4 of 4 at three times. The model therefore predicts that TMS works through plasticity in that pathway, consistent with efficacy tracking dlPFC–sgACC anticorrelation (Fox et al., 2012).

### Protocol 5 · Memory control and drug effects on the default mode network

&#91;image: Memory suppression, default-mode coupling under drugs, and escape from the negative state\]

*Figure 6. Intrusive-memory suppression in healthy, MDD and post-CBT networks; default-mode coupling after a negative event under psilocybin-like and ketamine-like drugs; escape from the negative state.*

A negative memory cue was modelled as hippocampal input plus a weak amygdala input; on suppression trials the dlPFC was engaged at the same time. The cue never triggered the negative state in the healthy network (0 of 30 trials, with or without suppression). In the MDD network it did so in half of trials, and engaging dlPFC suppression did not help (0.50 vs 0.50), because the dlPFC → hippocampus pathway is weakened. After CBT-like training, suppression lowered the rate from 0.43 to 0.37. That benefit is modest because the hippocampal route is a minor driver of the primed limbic loop. In this model, CBT's larger benefit comes from its direct top-down effect on ACC and amygdala (Protocol 4).

| Condition, after a negative event | mPFC–ACC | mPFC–HPC | mPFC–AI | Mean ACC |
| --- | --- | --- | --- | --- |
| Healthy | −0.15 | 0.22 | −0.04 | 0.03 |
| Healthy + psilocybin-like | 0.12 | 0.29 | −0.13 | 0.12 |
| MDD | 0.73 | 0.36 | 0.63 | 0.49 |
| MDD + psilocybin-like | 0.93 | 0.79 | 0.90 | 0.36 |
| MDD + ketamine-like | −0.17 | 0.21 | −0.04 | 0.02 |

(The MDD row uses a different noise realisation from Protocol 3, hence 0.73 rather than 0.57 for mPFC–ACC.) The ketamine-like drug ended the negative state in every trial and returned ACC–default mode coupling to the healthy value (−0.17 vs −0.15). The psilocybin-like perturbation behaved differently. Its extra cortical noise made the MDD network switch in and out of the negative state, which raised coupling between networks: lower segregation, the direction Daws et al. (2022) reported. But it ended the state in only 25% of trials, against 17% with no drug.

The noise implementation also did not reproduce the within-DMN desynchronisation Siegel et al. (2024) found. Modelling psilocybin as receptor-weighted gain modulation (Deco et al., 2018; Kringelbach et al., 2020) is the better next step. Its lasting benefit should then be modelled as parameter change during the plasticity window, not as an acute effect.

## 8. Validation and fitting plan

The hand-set parameters are a starting point. The plan is to fit the ten MDD changes as continuous per-person parameters, then test predictions the fitted model makes and the data have not yet shown.

### Data

| Data | What it constrains | Possible source |
| --- | --- | --- |
| Resting-state fMRI, MDD and controls | Functional connectivity and its dynamics | REST-meta-MDD consortium (Yan et al., 2019) |
| Diffusion MRI tractography | Priors on which weights exist and their relative size | Human Connectome Project; patient cohorts |
| Emotional face or word tasks | Amygdala and ACC response amplitude and decay | Siegle et al. (2002) design |
| Reward tasks (probabilistic reward, monetary incentive delay) | Ventral striatum response and dopamine gain | Pizzagalli et al. (2009) design |
| Reappraisal tasks | dlPFC and mPFC → amygdala regulation | Johnstone et al. (2007) design |
| Pre- and post-treatment scans (TMS, ketamine, SSRI, CBT) | Which parameters each treatment moves | Trial data sets |

### Fitting

1. **Map nodes to regions of interest.** The Seitzman et al. (2020) atlas has functionally defined cortical, thalamic, striatal, amygdala and hippocampal regions.
2. **Fix structure, fit strength.** Use tractography to decide which edges exist, then fit edge weights and the ten MDD parameters.
3. **Objective.** Match the empirical connectivity matrix, the distribution of time-varying connectivity, and task-evoked responses where available.
4. **Method.** Use simulation-based Bayesian inference or approximate Bayesian computation to get posteriors, not just best fits. Li et al. (2021) used a genetic algorithm for a similar model. A differentiable re-implementation (e.g. in JAX) would allow gradient-based fitting.
5. **Hierarchical structure.** Fit group-level and person-level parameters together, so person-level estimates borrow strength from the group.
6. **Identifiability and sensitivity.** Profile likelihoods show which parameters the data actually determine. Global (Sobol) sensitivity analysis ranks which parameters drive each readout. Numerical continuation (e.g. BifurcationKit or PyDSTool) maps the bistable region exactly rather than by simulation.

### Predictions to test

1. **Decay time.** Amygdala and ACC responses to negative stimuli should decay more slowly in MDD. Decay time should track rumination more closely than response peak does.
2. **State dependence.** Connectivity abnormalities should be larger after a negative mood induction than at neutral rest (Section 7, Figure 3).
3. **Coupling sets TMS efficacy.** Acute dlPFC stimulation should suppress ACC only where dlPFC → ACC coupling is preserved. Without that coupling, benefit should depend on plasticity across sessions.
4. **Relapse depends on the kind of treatment.** After state-resetting treatment, a new stressor should re-trigger symptoms more often than after parameter-changing treatment.
5. **Separable dimensions.** Anhedonia should track reward parameters and not limbic excitability; persistence of negative affect should show the reverse.

## 9. Limitations and extensions

Version 1 is a mechanistic sketch, not a fitted model.

### Limitations

- **Hand-set parameters in arbitrary units.** Weights and drives were chosen to reproduce qualitative findings, so numbers should be read as directions and ratios.
- **Seconds, not weeks.** Negative states persist for as long as the simulation runs, but the model has no slow variables, so it cannot produce episodes that last weeks and then end on their own.
- **Event-locked over-activity.** At rest without events, the MDD amygdala and ACC are slightly less active than healthy (Section 7). Tonic over-activity would need spontaneous entries into the negative state, which depend on the noise level and barrier height. Fitting to data should set these.
- **Uniform local circuits.** The thalamus and striatum use the same E–I form as cortex, with weaker recurrence. Striatal projection neurons are in fact inhibitory, and the ventral pallidum is folded into one weight.
- **One node per region.** Hemispheres are averaged, and the frontoparietal network is a single dlPFC node, so within-network connectivity cannot be measured.
- **Sensitivity.** Spontaneous switching depends steeply on the excitability and drive values. That sharpness is itself a prediction, but it means small parameter errors matter.

### Extensions, in suggested order

1. **Split the ACC** into dorsal (salience) and subgenual (affective) nodes, so the salience network has three nodes: dACC, insula and amygdala.
2. **Add slow variables.** Glutamate clearance or synaptic plasticity in ACC (Model 1 of the earlier report) and an HPA feedback loop acting on amygdala and hippocampus (Model 4) would give episodes that start, last and resolve.
3. **Add neuromodulatory nodes.** VTA, dorsal raphe and lateral habenula would let ketamine act on habenular bursting and SSRIs act through the raphe.
4. **Tune for rhythms.** Restoring Wilson–Cowan oscillations would allow comparison with EEG markers (Ramirez-Mahaluf et al., 2017; Fang & Yang, 2023).
5. **Embed in a whole-brain model.** Place these eight regions in a full-brain connectome, as Li et al. (2021) and Socoró-Garrigosa et al. (2025) did with whole-brain models.
6. **Per-patient fitting.** Fit a model to each patient and simulate candidate treatments before choosing one.

## 10. Code

Three Python files implement and run the model; the third, wc\_connectivity\_fig.py, draws the connectivity matrices in Figure 1. They need numpy, scipy and matplotlib.

A fourth file, wc\_route\_analysis.py, runs the route experiment in Figure 7: it engages dlPFC in the MDD network's negative state and cuts individual projections to see which route carries the effect.

| File | Contents |
| --- | --- |
| wc\_mdd.py | The model: region list, every projection (EDGES), healthy parameters, the ten MDD switches (CHANGES, mdd\_params with the scale λ), the integrator, the Balloon–Windkessel BOLD model and resting-state connectivity |
| wc\_experiments.py | The five protocols in Section 7; saves the figures and prints every number quoted there |

Run `python wc_experiments.py` for all figures (several minutes) or `python wc_experiments.py 4` for one. To change the model, edit EDGES for wiring, HEALTHY for baseline values, or mdd\_params for the MDD changes. A single switch can be removed with, for example, `mdd_params(weak_topdown=False)`. Treatments are input functions or parameter sets passed to `simulate`, so new ones take a few lines.

## 11. References

Citations were checked against publisher, index or repository records in November 2026. † marks details recalled but not re-checked.

- Abeysuriya RG, Hadida J, Sotiropoulos SN, et al. (2018). A biophysical model of dynamic balancing of excitation and inhibition in fast oscillatory large-scale networks. *PLoS Comput Biol*, 14(2), e1006007. [doi:10.1371/journal.pcbi.1006007](https://doi.org/10.1371/journal.pcbi.1006007)
- Anderson MC, Ochsner KN, Kuhl B, et al. (2004). Neural systems underlying the suppression of unwanted memories. *Science*, 303(5655), 232–235. [doi:10.1126/science.1089504](https://doi.org/10.1126/science.1089504)
- Barbas H, Blatt GJ (1995). Topographically specific hippocampal projections target functionally distinct prefrontal areas in the rhesus monkey. *Hippocampus*, 5(6), 511–533. [doi:10.1002/hipo.450050604](https://doi.org/10.1002/hipo.450050604)
- Breakspear M (2017). Dynamic models of large-scale brain activity. *Nat Neurosci*, 20(3), 340–352. [doi:10.1038/nn.4497](https://doi.org/10.1038/nn.4497)
- Buhle JT, Silvers JA, Wager TD, et al. (2014). Cognitive reappraisal of emotion: a meta-analysis of human neuroimaging studies. *Cereb Cortex*, 24(11), 2981–2990. [doi:10.1093/cercor/bht154](https://doi.org/10.1093/cercor/bht154)
- Carhart-Harris RL, Friston KJ (2019). REBUS and the anarchic brain: toward a unified model of the brain action of psychedelics. *Pharmacol Rev*, 71(3), 316–344. †
- Carreno FR, Donegan JJ, Boley AM, et al. (2016). Activation of a ventral hippocampus–medial prefrontal cortex pathway is both necessary and sufficient for an antidepressant response to ketamine. *Mol Psychiatry*, 21(9), 1298–1308. [doi:10.1038/mp.2015.176](https://doi.org/10.1038/mp.2015.176)
- Cole EJ, Phillips AL, Bentzley BS, et al. (2022). Stanford Neuromodulation Therapy (SNT): a double-blind randomized controlled trial. *Am J Psychiatry*, 179, 132–141. [doi:10.1176/appi.ajp.2021.20101429](https://doi.org/10.1176/appi.ajp.2021.20101429)
- Craig AD (2009). How do you feel — now? The anterior insula and human awareness. *Nat Rev Neurosci*, 10(1), 59–70. [doi:10.1038/nrn2555](https://doi.org/10.1038/nrn2555)
- Cuijpers P, Miguel C, Harrer M, et al. (2023). Cognitive behavior therapy vs. control conditions, other psychotherapies, pharmacotherapies and combined treatment for depression: a comprehensive meta-analysis including 409 trials with 52,702 patients. *World Psychiatry*, 22(1), 105–115. [doi:10.1002/wps.21069](https://doi.org/10.1002/wps.21069)
- Daws RE, Timmermann C, Giribaldi B, et al. (2022). Increased global integration in the brain after psilocybin therapy for depression. *Nat Med*, 28, 844–851. [doi:10.1038/s41591-022-01744-z](https://doi.org/10.1038/s41591-022-01744-z)
- Deco G, Ponce-Alvarez A, Hagmann P, Romani GL, Mantini D, Corbetta M (2014). How local excitation–inhibition ratio impacts the whole brain dynamics. *J Neurosci*, 34(23), 7886–7898. [doi:10.1523/JNEUROSCI.5068-13.2014](https://doi.org/10.1523/JNEUROSCI.5068-13.2014)
- Deco G, Cruzat J, Cabral J, et al. (2018). Whole-brain multimodal neuroimaging model using serotonin receptor maps explains non-linear functional effects of LSD. *Curr Biol*, 28(19), 3065–3074. [doi:10.1016/j.cub.2018.07.083](https://doi.org/10.1016/j.cub.2018.07.083)
- Drevets WC, Price JL, Simpson JR, et al. (1997). Subgenual prefrontal cortex abnormalities in mood disorders. *Nature*, 386(6627), 824–827. [doi:10.1038/386824a0](https://doi.org/10.1038/386824a0)
- Etkin A, Egner T, Kalisch R (2011). Emotional processing in anterior cingulate and medial prefrontal cortex. *Trends Cogn Sci*, 15(2), 85–93. [doi:10.1016/j.tics.2010.11.004](https://doi.org/10.1016/j.tics.2010.11.004)
- Fang H, Yang Y (2023). Predictive neuromodulation of cingulo-frontal neural dynamics in major depressive disorder using a brain-computer interface system: a simulation study. *Front Comput Neurosci*, 17, 1119685. [doi:10.3389/fncom.2023.1119685](https://doi.org/10.3389/fncom.2023.1119685)
- Fox MD, Snyder AZ, Vincent JL, et al. (2005). The human brain is intrinsically organized into dynamic, anticorrelated functional networks. *PNAS*, 102(27), 9673–9678. [doi:10.1073/pnas.0504136102](https://doi.org/10.1073/pnas.0504136102)
- Fox MD, Buckner RL, White MP, et al. (2012). Efficacy of transcranial magnetic stimulation targets for depression is related to intrinsic functional connectivity with the subgenual cingulate. *Biol Psychiatry*, 72(7), 595–603. [doi:10.1016/j.biopsych.2012.04.028](https://doi.org/10.1016/j.biopsych.2012.04.028)
- Friston KJ, Mechelli A, Turner R, Price CJ (2000). Nonlinear responses in fMRI: the Balloon model, Volterra kernels, and other hemodynamics. *NeuroImage*, 12(4), 466–477. [doi:10.1006/nimg.2000.0630](https://doi.org/10.1006/nimg.2000.0630)
- Ghashghaei HT, Hilgetag CC, Barbas H (2007). Sequence of information processing for emotions based on the anatomic dialogue between prefrontal cortex and amygdala. *NeuroImage*, 34(3), 905–923. [doi:10.1016/j.neuroimage.2006.09.046](https://doi.org/10.1016/j.neuroimage.2006.09.046)
- Godlewska BR, Norbury R, Selvaraj S, et al. (2012). Short-term SSRI treatment normalises amygdala hyperactivity in depressed patients. *Psychol Med*, 42(12), 2609–2617. [doi:10.1017/S0033291712000591](https://doi.org/10.1017/S0033291712000591)
- Godsil BP, Kiss JP, Spedding M, Jay TM (2013). The hippocampal–prefrontal pathway: the weak link in psychiatric disorders? *Eur Neuropsychopharmacol*, 23(10), 1165–1181. [doi:10.1016/j.euroneuro.2012.10.018](https://doi.org/10.1016/j.euroneuro.2012.10.018)
- Goldapple K, Segal Z, Garson C, et al. (2004). Modulation of cortical-limbic pathways in major depression: treatment-specific effects of cognitive behavior therapy. *Arch Gen Psychiatry*, 61(1), 34–41. [doi:10.1001/archpsyc.61.1.34](https://doi.org/10.1001/archpsyc.61.1.34)
- Greicius MD, Flores BH, Menon V, et al. (2007). Resting-state functional connectivity in major depression: abnormally increased contributions from subgenual cingulate cortex and thalamus. *Biol Psychiatry*, 62(5), 429–437. [doi:10.1016/j.biopsych.2006.09.020](https://doi.org/10.1016/j.biopsych.2006.09.020)
- Haber SN, Knutson B (2010). The reward circuit: linking primate anatomy and human imaging. *Neuropsychopharmacology*, 35(1), 4–26. [doi:10.1038/npp.2009.129](https://doi.org/10.1038/npp.2009.129)
- Hamilton JP, Etkin A, Furman DJ, et al. (2012). Functional neuroimaging of major depressive disorder: a meta-analysis and new integration of baseline activation and neural response data. *Am J Psychiatry*, 169(7), 693–703. [doi:10.1176/appi.ajp.2012.11071105](https://doi.org/10.1176/appi.ajp.2012.11071105)
- Harmer CJ, Duman RS, Cowen PJ (2017). How do antidepressants work? New perspectives for refining future treatment approaches. *Lancet Psychiatry*, 4(5), 409–418. [doi:10.1016/S2215-0366(17)30015-9](<https://doi.org/10.1016/S2215-0366(17)30015-9>)
- Huys QJM, Pizzagalli DA, Bogdan R, Dayan P (2013). Mapping anhedonia onto reinforcement learning: a behavioural meta-analysis. *Biol Mood Anxiety Disord*, 3, 12. [doi:10.1186/2045-5380-3-12](https://doi.org/10.1186/2045-5380-3-12)
- Johnstone T, van Reekum CM, Urry HL, Kalin NH, Davidson RJ (2007). Failure to regulate: counterproductive recruitment of top-down prefrontal-subcortical circuitry in major depression. *J Neurosci*, 27(33), 8877–8884. [doi:10.1523/JNEUROSCI.2063-07.2007](https://doi.org/10.1523/JNEUROSCI.2063-07.2007)
- Kaiser RH, Andrews-Hanna JR, Wager TD, Pizzagalli DA (2015). Large-scale network dysfunction in major depressive disorder: a meta-analysis of resting-state functional connectivity. *JAMA Psychiatry*, 72(6), 603–611. [doi:10.1001/jamapsychiatry.2015.0071](https://doi.org/10.1001/jamapsychiatry.2015.0071)
- Kringelbach ML, Cruzat J, Cabral J, et al. (2020). Dynamic coupling of whole-brain neuronal and neurotransmitter systems. *PNAS*, 117(17), 9566–9576. [doi:10.1073/pnas.1921475117](https://doi.org/10.1073/pnas.1921475117)
- Li G, Liu Y, Zheng Y, et al. (2021). Multiscale neural modeling of resting-state fMRI reveals executive-limbic malfunction as a core mechanism in major depressive disorder. *NeuroImage Clin*, 31, 102758. [doi:10.1016/j.nicl.2021.102758](https://doi.org/10.1016/j.nicl.2021.102758)
- Li N, Lee B, Liu RJ, et al. (2010). mTOR-dependent synapse formation underlies the rapid antidepressant effects of NMDA antagonists. *Science*, 329, 959–964. [doi:10.1126/science.1190287](https://doi.org/10.1126/science.1190287)
- Lisman JE, Grace AA (2005). The hippocampal-VTA loop: controlling the entry of information into long-term memory. *Neuron*, 46(5), 703–713. [doi:10.1016/j.neuron.2005.05.002](https://doi.org/10.1016/j.neuron.2005.05.002)
- Liston C, Chen AC, Zebley BD, et al. (2014). Default mode network mechanisms of transcranial magnetic stimulation in depression. *Biol Psychiatry*, 76(7), 517–526. [doi:10.1016/j.biopsych.2014.01.023](https://doi.org/10.1016/j.biopsych.2014.01.023)
- Lynch CJ, Elbau IG, Ng T, et al. (2024). Frontostriatal salience network expansion in individuals in depression. *Nature*, 633(8030), 624–633. [doi:10.1038/s41586-024-07805-2](https://doi.org/10.1038/s41586-024-07805-2)
- Mayberg HS, Liotti M, Brannan SK, et al. (1999). Reciprocal limbic-cortical function and negative mood: converging PET findings in depression and normal sadness. *Am J Psychiatry*, 156(5), 675–682. [doi:10.1176/ajp.156.5.675](https://doi.org/10.1176/ajp.156.5.675)
- Mayberg HS, Lozano AM, Voon V, et al. (2005). Deep brain stimulation for treatment-resistant depression. *Neuron*, 45(5), 651–660. [doi:10.1016/j.neuron.2005.02.014](https://doi.org/10.1016/j.neuron.2005.02.014)
- Menon V, Uddin LQ (2010). Saliency, switching, attention and control: a network model of insula function. *Brain Struct Funct*, 214(5–6), 655–667. [doi:10.1007/s00429-010-0262-0](https://doi.org/10.1007/s00429-010-0262-0)
- Mitchell AS (2015). The mediodorsal thalamus as a higher order thalamic relay nucleus important for learning and decision-making. *Neurosci Biobehav Rev*, 54, 76–88. [doi:10.1016/j.neubiorev.2015.03.001](https://doi.org/10.1016/j.neubiorev.2015.03.001)
- Ochsner KN, Gross JJ (2005). The cognitive control of emotion. *Trends Cogn Sci*, 9(5), 242–249. [doi:10.1016/j.tics.2005.03.010](https://doi.org/10.1016/j.tics.2005.03.010)
- Oltedal L, Narr KL, Abbott C, et al. (2018). Volume of the human hippocampus and clinical response following electroconvulsive therapy. *Biol Psychiatry*, 84(8), 574–581. [doi:10.1016/j.biopsych.2018.05.017](https://doi.org/10.1016/j.biopsych.2018.05.017)
- Pizzagalli DA, Holmes AJ, Dillon DG, et al. (2009). Reduced caudate and nucleus accumbens response to rewards in unmedicated individuals with major depressive disorder. *Am J Psychiatry*, 166(6), 702–710. [doi:10.1176/appi.ajp.2008.08081201](https://doi.org/10.1176/appi.ajp.2008.08081201)
- Ramirez-Mahaluf JP, Roxin A, Mayberg HS, Compte A (2017). A computational model of major depression: the role of glutamate dysfunction on cingulo-frontal network dynamics. *Cereb Cortex*, 27(1), 660–679. [doi:10.1093/cercor/bhv249](https://doi.org/10.1093/cercor/bhv249)
- Ray JP, Price JL (1993). The organization of projections from the mediodorsal nucleus of the thalamus to orbital and medial prefrontal cortex in macaque monkeys. *J Comp Neurol*, 337(1), 1–31. [doi:10.1002/cne.903370102](https://doi.org/10.1002/cne.903370102)
- Riva-Posse P, Choi KS, Holtzheimer PE, et al. (2014). Defining critical white matter pathways mediating successful subcallosal cingulate deep brain stimulation for treatment-resistant depression. *Biol Psychiatry*, 76(12), 963–969. [doi:10.1016/j.biopsych.2014.03.029](https://doi.org/10.1016/j.biopsych.2014.03.029)
- Scheidegger M, Walter M, Lehmann M, et al. (2012). Ketamine decreases resting state functional network connectivity in healthy subjects: implications for antidepressant drug action. *PLoS One*, 7(9), e44799. [doi:10.1371/journal.pone.0044799](https://doi.org/10.1371/journal.pone.0044799)
- Schmaal L, Veltman DJ, van Erp TGM, et al. (2016). Subcortical brain alterations in major depressive disorder: findings from the ENIGMA Major Depressive Disorder working group. *Mol Psychiatry*, 21(6), 806–812. [doi:10.1038/mp.2015.69](https://doi.org/10.1038/mp.2015.69)
- Schmitz TW, Correia MM, Ferreira CS, Prescot AP, Anderson MC (2017). Hippocampal GABA enables inhibitory control over unwanted thoughts. *Nat Commun*, 8, 1311. [doi:10.1038/s41467-017-00956-z](https://doi.org/10.1038/s41467-017-00956-z)
- Seeley WW, Menon V, Schatzberg AF, et al. (2007). Dissociable intrinsic connectivity networks for salience processing and executive control. *J Neurosci*, 27(9), 2349–2356. [doi:10.1523/JNEUROSCI.5587-06.2007](https://doi.org/10.1523/JNEUROSCI.5587-06.2007)
- Seitzman BA, Gratton C, Marek S, et al. (2020). A set of functionally-defined brain regions with improved representation of the subcortex and cerebellum. *NeuroImage*, 206, 116290. [doi:10.1016/j.neuroimage.2019.116290](https://doi.org/10.1016/j.neuroimage.2019.116290)
- Sheline YI, Barch DM, Donnelly JM, et al. (2001). Increased amygdala response to masked emotional faces in depressed subjects resolves with antidepressant treatment: an fMRI study. *Biol Psychiatry*, 50(9), 651–658. DOI †
- Sheline YI, Price JL, Yan Z, Mintun MA (2010). Resting-state functional MRI in depression unmasks increased connectivity between networks via the dorsal nexus. *PNAS*, 107(24), 11020–11025. [doi:10.1073/pnas.1000446107](https://doi.org/10.1073/pnas.1000446107)
- Siegel JS, Subramanian S, Perry D, et al. (2024). Psilocybin desynchronizes the human brain. *Nature*, 632(8023), 131–138. [doi:10.1038/s41586-024-07624-5](https://doi.org/10.1038/s41586-024-07624-5)
- Siegle GJ, Steinhauer SR, Thase ME, Stenger VA, Carter CS (2002). Can't shake that feeling: event-related fMRI assessment of sustained amygdala activity in response to emotional information in depressed individuals. *Biol Psychiatry*, 51(9), 693–707. [doi:10.1016/S0006-3223(02)01314-8](<https://doi.org/10.1016/S0006-3223(02)01314-8>)
- Socoró-Garrigosa M, Sanz Perl Y, Kringelbach ML, et al. (2025). Perturbing whole-brain models of brain hierarchy: an application for depression following pharmacological treatment. *Ann NY Acad Sci*, 1550(1), 255–272. [doi:10.1111/nyas.15391](https://doi.org/10.1111/nyas.15391)
- Sridharan D, Levitin DJ, Menon V (2008). A critical role for the right fronto-insular cortex in switching between central-executive and default-mode networks. *PNAS*, 105(34), 12569–12574. [doi:10.1073/pnas.0800005105](https://doi.org/10.1073/pnas.0800005105)
- Wang XJ (2001). Synaptic reverberation underlying mnemonic persistent activity. *Trends Neurosci*, 24(8), 455–463. †
- Wilson HR, Cowan JD (1972). Excitatory and inhibitory interactions in localized populations of model neurons. *Biophys J*, 12(1), 1–24. [doi:10.1016/S0006-3495(72)86068-5](<https://doi.org/10.1016/S0006-3495(72)86068-5>)
- Wilson HR, Cowan JD (1973). A mathematical theory of the functional dynamics of cortical and thalamic nervous tissue. *Kybernetik*, 13(2), 55–80. [doi:10.1007/BF00288786](https://doi.org/10.1007/BF00288786)
- Yan CG, Chen X, Li L, et al. (2019). Reduced default mode network functional connectivity in patients with recurrent major depressive disorder. *PNAS*, 116(18), 9078–9083. †
- Yang Y, Cui Y, Sang K, et al. (2018). Ketamine blocks bursting in the lateral habenula to rapidly relieve depression. *Nature*, 554(7692), 317–322. [doi:10.1038/nature25509](https://doi.org/10.1038/nature25509)

### Added for the evidence review

- Anderson MC, Floresco SB (2022). Prefrontal-hippocampal interactions supporting the extinction of emotional memories: the retrieval stopping model. *Neuropsychopharmacology*, 47(1), 180–195. [doi:10.1038/s41386-021-01131-1](https://doi.org/10.1038/s41386-021-01131-1)
- Andrews-Hanna JR, Reidler JS, Sepulcre J, Poulin R, Buckner RL (2010). Functional-anatomic fractionation of the brain's default network. *Neuron*, 65(4), 550–562. [doi:10.1016/j.neuron.2010.02.005](https://doi.org/10.1016/j.neuron.2010.02.005)
- Benoit RG, Anderson MC (2012). Opposing mechanisms support the voluntary forgetting of unwanted memories. *Neuron*, 76(2), 450–460. [doi:10.1016/j.neuron.2012.07.025](https://doi.org/10.1016/j.neuron.2012.07.025)
- Benoit RG, Hulbert JC, Huddleston E, Anderson MC (2015). Adaptive top-down suppression of hippocampal activity and the purging of intrusive memories from consciousness. *J Cogn Neurosci*, 27(1), 96–111. [doi:10.1162/jocn\_a\_00696](https://doi.org/10.1162/jocn_a_00696)
- Berman MG, Peltier S, Nee DE, Kross E, Deldin PJ, Jonides J (2011). Depression, rumination and the default network. *Soc Cogn Affect Neurosci*, 6(5), 548–555. [doi:10.1093/scan/nsq080](https://doi.org/10.1093/scan/nsq080)
- Chen AC, Oathes DJ, Chang C, et al. (2013). Causal interactions between fronto-parietal central executive and default-mode networks in humans. *PNAS*, 110(49), 19944–19949. [doi:10.1073/pnas.1311772110](https://doi.org/10.1073/pnas.1311772110)
- Dolcos F, LaBar KS, Cabeza R (2005). Remembering one year later: role of the amygdala and the medial temporal lobe memory system in retrieving emotional memories. *PNAS*, 102(7), 2626–2631. [doi:10.1073/pnas.0409848102](https://doi.org/10.1073/pnas.0409848102)
- Elbau IG, Lynch CJ, Downar J, et al. (2023). Functional connectivity mapping for rTMS target selection in depression. *Am J Psychiatry*, 180(3), 230–240. [doi:10.1176/appi.ajp.20220306](https://doi.org/10.1176/appi.ajp.20220306)
- Gagnepain P, Henson RN, Anderson MC (2014). Suppressing unwanted memories reduces their unconscious influence via targeted cortical inhibition. *PNAS*, 111(13), E1310–E1319. [doi:10.1073/pnas.1311468111](https://doi.org/10.1073/pnas.1311468111)
- Gagnepain P, Hulbert J, Anderson MC (2017). Parallel regulation of memory and emotion supports the suppression of intrusive memories. *J Neurosci*, 37(27), 6423–6441. [doi:10.1523/JNEUROSCI.2732-16.2017](https://doi.org/10.1523/JNEUROSCI.2732-16.2017)
- Grosshagauer S, Woletz M, Vasileiadi M, et al. (2024). Chronometric TMS-fMRI of personalized left dorsolateral prefrontal target reveals state-dependency of subgenual anterior cingulate cortex effects. *Mol Psychiatry*, 29, 2678–2688. [doi:10.1038/s41380-024-02535-3](https://doi.org/10.1038/s41380-024-02535-3)
- Hamilton JP, Chen G, Thomason ME, Schwartz ME, Gotlib IH (2011). Investigating neural primacy in major depressive disorder: multivariate Granger causality analysis of resting-state fMRI time-series data. *Mol Psychiatry*, 16(7), 763–772. [doi:10.1038/mp.2010.46](https://doi.org/10.1038/mp.2010.46)
- Hamilton JP, Farmer M, Fogelman P, Gotlib IH (2015). Depressive rumination, the default-mode network, and the dark matter of clinical neuroscience. *Biol Psychiatry*, 78(4), 224–230. [doi:10.1016/j.biopsych.2015.02.020](https://doi.org/10.1016/j.biopsych.2015.02.020)
- Hamilton JP, Gotlib IH (2008). Neural substrates of increased memory sensitivity for negative stimuli in major depression. *Biol Psychiatry*, 63(12), 1155–1162. [doi:10.1016/j.biopsych.2007.12.015](https://doi.org/10.1016/j.biopsych.2007.12.015)
- Jamieson AJ, Harrison BJ, Razi A, Davey CG (2022). Rostral anterior cingulate network effective connectivity in depressed adolescents and associations with treatment response in a randomized controlled trial. *Neuropsychopharmacology*, 47(6), 1240–1248. [doi:10.1038/s41386-021-01214-z](https://doi.org/10.1038/s41386-021-01214-z)
- Joormann J, Hertel PT, LeMoult J, Gotlib IH (2009). Training forgetting of negative material in depression. *J Abnorm Psychol*, 118(1), 34–43. [doi:10.1037/a0013794](https://doi.org/10.1037/a0013794)
- Joyce MKP, Barbas H (2018). Cortical connections position primate area 25 as a keystone for interoception, emotion, and memory. *J Neurosci*, 38(7), 1677–1698. [doi:10.1523/JNEUROSCI.2363-17.2017](https://doi.org/10.1523/JNEUROSCI.2363-17.2017)
- Joyce MKP, García-Cabezas MÁ, John YJ, Barbas H (2020). Serial prefrontal pathways are positioned to balance cognition and emotion in primates. *J Neurosci*, 40(43), 8306–8328. [doi:10.1523/JNEUROSCI.0860-20.2020](https://doi.org/10.1523/JNEUROSCI.0860-20.2020)
- Mamat Z, Anderson MC (2023). Improving mental health by training the suppression of unwanted thoughts. *Sci Adv*, 9(38), eadh5292. [doi:10.1126/sciadv.adh5292](https://doi.org/10.1126/sciadv.adh5292)
- McGaugh JL (2004). The amygdala modulates the consolidation of memories of emotionally arousing experiences. *Annu Rev Neurosci*, 27, 1–28. [doi:10.1146/annurev.neuro.27.070203.144157](https://doi.org/10.1146/annurev.neuro.27.070203.144157)
- Murphy K, Fox MD (2017). Towards a consensus regarding global signal regression for resting state functional connectivity MRI. *NeuroImage*, 154, 169–173. [doi:10.1016/j.neuroimage.2016.11.052](https://doi.org/10.1016/j.neuroimage.2016.11.052)
- Quirk GJ, Mueller D (2008). Neural mechanisms of extinction learning and retrieval. *Neuropsychopharmacology*, 33(1), 56–72. [doi:10.1038/sj.npp.1301555](https://doi.org/10.1038/sj.npp.1301555)
- Singh A, Erwin-Grabner T, Sutcliffe G, et al. (2019). Personalized repetitive transcranial magnetic stimulation temporarily alters default mode network in healthy subjects. *Sci Rep*, 9, 5631. [doi:10.1038/s41598-019-42067-3](https://doi.org/10.1038/s41598-019-42067-3)
- Solomon EA, Hassan U, Trapp NT, Boes AD, Keller CJ (2026). DLPFC TMS suppresses high-frequency neural activity in the human sgACC. *Brain Stimul*, 19(1), 102985. [doi:10.1016/j.brs.2025.11.012](https://doi.org/10.1016/j.brs.2025.11.012)
- Stramaccia DF, Meyer AK, Rischer KM, Fawcett JM, Benoit RG (2021). Memory suppression and its deficiency in psychological disorders: a focused meta-analysis. *J Exp Psychol Gen*, 150(5), 828–850. [doi:10.1037/xge0000971](https://doi.org/10.1037/xge0000971)
- Trapp NT, Liu X, Li Z, et al. (2025). Dorsolateral prefrontal cortex TMS evokes responses in the subgenual anterior cingulate cortex: intracranial EEG evidence from two human cases. *Brain Stimul*, 18(4), 1202–1204. [doi:10.1016/j.brs.2025.06.011](https://doi.org/10.1016/j.brs.2025.06.011)
- Vink JJT, Mandija S, Petrov PI, et al. (2018). A novel concurrent TMS-fMRI method to reveal propagation patterns of prefrontal magnetic brain stimulation. *Hum Brain Mapp*, 39(11), 4580–4592. [doi:10.1002/hbm.24307](https://doi.org/10.1002/hbm.24307)
- Weigand A, Horn A, Caballero R, et al. (2018). Prospective validation that subgenual connectivity predicts antidepressant efficacy of transcranial magnetic stimulation sites. *Biol Psychiatry*, 84(1), 28–37. [doi:10.1016/j.biopsych.2017.10.028](https://doi.org/10.1016/j.biopsych.2017.10.028)
- Young KD, Siegle GJ, Bodurka J, Drevets WC (2016). Amygdala activity during autobiographical memory recall in depressed and vulnerable individuals: association with symptom severity and autobiographical overgenerality. *Am J Psychiatry*, 173(1), 78–89. [doi:10.1176/appi.ajp.2015.15010119](https://doi.org/10.1176/appi.ajp.2015.15010119)
- Young KD, Siegle GJ, Zotev V, et al. (2017). Randomized clinical trial of real-time fMRI amygdala neurofeedback for major depressive disorder: effects on symptoms and autobiographical memory recall. *Am J Psychiatry*, 174(8), 748–755. [doi:10.1176/appi.ajp.2017.16060637](https://doi.org/10.1176/appi.ajp.2017.16060637)
- Zhou Y, Friston KJ, Zeidman P, Chen J, Li S, Razi A (2018). The hierarchical organization of the default, dorsal attention and salience networks in adolescents and young adults. *Cereb Cortex*, 28(2), 726–737. [doi:10.1093/cercor/bhx307](https://doi.org/10.1093/cercor/bhx307)
