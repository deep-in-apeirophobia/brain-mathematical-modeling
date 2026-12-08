# Major Depressive Disorder: Neuroscience, Circuits, Treatment and Dynamical-Systems Models

Nov 7, 2026 · @Atrin

## Summary

Major depressive disorder (MDD) is best treated as a heterogeneous syndrome. Genetic risk, stress, inflammation and sleep disruption push a distributed limbic–cortical circuit into a self-sustaining state. About 322 million people have depression worldwide, per WHO's 2026 fact sheet. No single lesion, transmitter or gene explains it.

The circuit evidence converges on five nodes. The subgenual anterior cingulate (sgACC, Brodmann area 25) is overactive and over-coupled to the default mode network. The left dorsolateral prefrontal cortex (dlPFC) is underactive. The amygdala and insula over-respond to negative input. The ventral striatum under-responds to reward. The hippocampus is slightly smaller, especially in recurrent and early-onset illness.

Treatments act on different parts of this circuit. SSRIs shift amygdala bias within days. Psychotherapy engages prefrontal–hippocampal systems. Ketamine rebuilds prefrontal synapses and silences habenular bursting within hours. TMS works best at dlPFC sites most anticorrelated with sgACC. Deep brain stimulation (DBS) targets white-matter hubs beside sgACC.

Mathematical models make the field's verbal theories testable. Bistable attractors explain why episodes persist after their trigger is gone. Tipping-point models predict early-warning signals before onset. Symptom networks show hysteresis. Feedback models of the HPA axis show how glucocorticoid resistance can lock in. Reinforcement-learning models separate anhedonia from slow learning.

This report reviews each layer with verified references, then implements and runs six of these models. It ends with a tiered reading list. The Python code that regenerates every figure is delivered with the report.

**How to read it.** Sections 1–4 cover the biology, sections 5–6 the models, and sections 7–9 the open problems and sources. A dagger (†) in the references marks details recalled but not re-checked against the publisher page for this report.

## 1. Clinical picture: what MDD is and who has it

MDD is diagnosed from symptoms, not biomarkers. DSM-5-TR (APA, 2022) requires five or more of nine symptoms during the same two-week period. They must represent a change from previous functioning, and one must be depressed mood or loss of interest or pleasure (anhedonia). They must cause distress or impairment and must not be better explained by a substance, a medical condition, a psychotic disorder or a history of mania. ICD-11 codes the same syndrome as 6A70 (single episode) or 6A71 (recurrent depressive disorder).

| # | DSM-5-TR symptom | Domain | Circuit most often linked (Section 3) |
| --- | --- | --- | --- |
| 1 | Depressed mood most of the day | Affective | sgACC, amygdala, default mode network |
| 2 | Markedly diminished interest or pleasure (anhedonia) | Reward | Ventral striatum, VTA, medial OFC |
| 3 | Significant weight or appetite change | Neurovegetative | Hypothalamus, insula |
| 4 | Insomnia or hypersomnia | Neurovegetative | Hypothalamus, brainstem arousal systems |
| 5 | Psychomotor agitation or retardation | Motor | Striatum, dopamine systems |
| 6 | Fatigue or loss of energy | Neurovegetative | Insula (interoception), inflammation-sensitive circuits |
| 7 | Worthlessness or excessive guilt | Cognitive–affective | sgACC, medial PFC, anterior temporal cortex |
| 8 | Poor concentration or indecisiveness | Cognitive | dlPFC, frontoparietal control network |
| 9 | Recurrent thoughts of death or suicide | Affective–cognitive | sgACC, OFC, habenula |

### Heterogeneity is the rule

Two people can meet criteria while sharing only one symptom. Fried and Nesse (2015) found 1,030 unique symptom profiles among 3,703 STAR\*D patients; the most common profile covered only 1.8%. This heterogeneity is one reason imaging and genetic effects are small on average (Section 7). It also motivates the symptom-network and biotype approaches in Sections 3 and 5.

Clinical subtypes recognised as specifiers include melancholic, atypical, anxious distress, psychotic features, peripartum onset and seasonal pattern. Melancholic depression has the strongest link to HPA-axis overactivity (Section 2).

### Course

MDD is often recurrent. The kindling hypothesis holds that each episode lowers the threshold for the next (Post, 1992). Consistent with it, life stress predicts first episodes more strongly than later ones (Kendler et al., 2000). Model 3 in Section 6 simulates this shift from triggered to spontaneous episodes.

Treatment response is often partial. STAR\*D originally reported 67% cumulative remission over four treatment steps (Rush et al., 2006). A protocol-faithful reanalysis of the patient-level data found 35% (Pigott et al., 2023).

### Epidemiology and burden

| Measure | Figure | Source |
| --- | --- | --- |
| People with depression worldwide | About 322 million | [WHO fact sheet, 11 Sep 2026](https://www.who.int/news-room/fact-sheets/detail/depression) |
| Adults with depression, 2023 | 5.2% (men 4.1%, women 6.2%) | WHO, from GBD 2023 |
| Adults aged 70+ | 5.4% | WHO, from GBD 2023 |
| Female-to-male ratio | About 1.5 | WHO |
| Suicide deaths, 2021 | About 727,000; third leading cause of death at ages 15–29 | WHO |
| Pregnant and postpartum women with depression | More than 10% | WHO |
| Share treated in high-income countries | About one third | WHO |
| Mental disorders as a cause of disability | Leading cause of years lived with disability (17.3%); 5th cause of DALYs | GBD 2023 Mental Disorder Collaborators, 2026 |
| US lifetime prevalence of DSM-5 MDD | 20.6% (NESARC-III) | Hasin et al., 2018 † |
| Heritability (twin studies) | About 37% | Sullivan et al., 2000 |

## 2. How MDD arises: the main mechanistic accounts

MDD has no single cause. Seven lines of evidence each explain part of it, and they interact through feedback loops. Those loops are why the illness can outlast its trigger, a property the models in Section 5 formalise.

| Account | Core claim | Strongest evidence | Main caveat |
| --- | --- | --- | --- |
| Polygenic risk | Thousands of common variants each add a little risk | 697 associations at 635 loci (Adams et al., 2025) | Each variant's effect is tiny; heritability about 37% |
| Stress and HPA axis | Chronic stress and impaired glucocorticoid feedback drive illness | Stress precedes onset (Kendler et al., 1999); DST non-suppression (Carroll et al., 1981) | Strongest in melancholic and severe cases |
| Monoamines | Serotonin, noradrenaline and dopamine signalling are disturbed | All 21 antidepressants beat placebo (Cipriani et al., 2018) | No consistent evidence that low serotonin causes MDD (Moncrieff et al., 2023) |
| Neuroplasticity | Stress shrinks synapses and dendrites; treatment regrows them | Neurogenesis needed for antidepressant effects in mice (Santarelli et al., 2003) | Human evidence is mostly indirect |
| Glutamate and GABA | Excitatory–inhibitory balance in PFC is disrupted | Low prefrontal Glx and GABA (Hasler et al., 2007); ketamine works in hours | Spectroscopy effects vary between studies |
| Inflammation | Immune signals induce sickness-like depression | Higher CRP, IL-6 and TNF-α (Osimo et al., 2020); interferon-α induces depression | Applies to a subgroup, perhaps a quarter to a third † |
| Sleep and circadian | Disrupted sleep and clocks cause and maintain episodes | Insomnia predicts depression, pooled OR 2.60 (Baglioni et al., 2011) | Sleep-deprivation benefit is fast but brief |

### Genetic risk

Twin studies put heritability at about 37% (Sullivan et al., 2000). Genome-wide studies have grown from 44 risk variants (Wray et al., 2018) to 102 (Howard et al., 2019), which highlighted prefrontal regions. The 2025 Psychiatric Genomics Consortium study used 688,808 cases and 4,364,225 controls from 29 countries. It found 697 associations, 293 of them new, enriched for neuronal genes and antidepressant drug targets (Adams et al., 2025).

The older candidate-gene era did not survive this scale. Large samples gave no support to historical candidate genes or their gene-by-environment interactions (Border et al., 2019). That includes the serotonin-transporter by stress interaction (Caspi et al., 2003).

### Stress and the HPA axis

Stressful life events precede and partly cause onset (Kendler et al., 1999; Hammen, 2005). Stress activates the hypothalamic–pituitary–adrenal (HPA) axis. Corticotropin-releasing hormone (CRH) from the hypothalamus drives ACTH from the pituitary, which drives cortisol from the adrenal cortex. Cortisol normally switches the axis off through glucocorticoid receptors (GR).

In many patients this brake fails. Carroll et al. (1981) showed that dexamethasone fails to suppress cortisol in melancholic depression. A meta-analysis of four decades of studies confirmed raised HPA activity, with large variation across groups (Stetler & Miller, 2011). The corticosteroid-receptor hypothesis holds that impaired GR feedback is a cause, not just a marker (Holsboer, 2000; Pariante & Lightman, 2008). Model 4 (Section 6) shows how that feedback failure can become self-sustaining.

Animal models show that response to stress varies between individuals. After chronic social defeat, some mice become socially avoidant and others stay resilient. The difference depends on BDNF signalling in the VTA–nucleus accumbens pathway (Krishnan et al., 2007). Maier and Seligman (2016) reinterpreted learned helplessness: passivity is the default response to prolonged uncontrollable stress, and learning control engages medial PFC circuits that restrain it.

### Monoamines

The first antidepressants were found by chance in the 1950s. Iproniazid inhibits monoamine oxidase and imipramine blocks monoamine reuptake. This led to the catecholamine hypothesis (Schildkraut, 1965) and the serotonin hypothesis (Coppen, 1967).

The simple chemical-imbalance version is not supported. An umbrella review found no consistent evidence that low serotonin causes depression (Moncrieff et al., 2023). Critics replied that the serotonin system is still clearly implicated in how depression arises and is treated (Jauhar, Arnone et al., 2023; Jauhar, Cowen & Browning, 2023). Today monoamines are seen as tuning emotional processing and plasticity, not as setting mood level directly (Harmer et al., 2017).

### Neuroplasticity and neurotrophins

The neurotrophic hypothesis holds that stress lowers brain-derived neurotrophic factor (BDNF) and shrinks hippocampal and prefrontal neurons, and that antidepressants reverse this (Duman et al., 1997; Duman & Monteggia, 2006). In mice, blocking hippocampal neurogenesis with X-irradiation abolished the behavioural effects of two antidepressant classes (Santarelli et al., 2003). Price and Duman (2020) argue that plasticity is the substrate through which drugs and psychotherapy produce lasting cognitive change.

### Glutamate and GABA

Proton MR spectroscopy shows lower prefrontal glutamate/glutamine (Glx) and GABA in MDD (Hasler et al., 2007), which supports a glutamate hypothesis (Sanacora et al., 2012). The rapid effect of ketamine was the turning point (Berman et al., 2000; Zarate et al., 2006; Krystal et al., 2019). In rodents ketamine triggers mTOR-dependent synapse formation in PFC (Li et al., 2010). New dendritic spines are needed to sustain, but not to start, its effect (Moda-Sava et al., 2019).

### Inflammation

A meta-analysis of 5,166 patients and 5,083 controls found higher inflammatory markers in MDD, including CRP and IL-6 (Osimo et al., 2020; earlier, Dowlati et al., 2010). Cytokines induce "sickness behaviour", with fatigue, anhedonia, social withdrawal and sleep change. Interferon-α therapy induces full depressive episodes in some patients (Dantzer et al., 2008). Miller and Raison (2016) frame this as an evolutionary defence response that misfires in modern settings. It likely applies most to a high-inflammation subgroup.

### Sleep and circadian rhythms

Insomnia more than doubles later risk of depression (pooled odds ratio 2.60 across 21 cohorts; Baglioni et al., 2011). Paradoxically, one night of total sleep deprivation lifts mood quickly in many patients, though the effect usually reverses after recovery sleep (Wu & Bunney, 1990). Borbély and Wirz-Justice (1982) explained this with the two-process sleep model: depression as a deficient build-up of homeostatic sleep pressure (Process S).

### Cognitive and computational accounts

Beck's cognitive model holds that negative schemas bias attention, interpretation and memory. Beck (2008) later linked these biases to amygdala hyper-reactivity and weak prefrontal control. Computational work restates these ideas as parameters. Anhedonia maps to lower reward sensitivity (Huys et al., 2013). Patients learn faster from punishment (Pike & Robinson, 2022). Mood may track the momentum of recent outcomes and bias how new ones are perceived (Eldar et al., 2016).

### How the pieces fit together

The accounts link into loops. Stress and inflammation raise cortisol and cytokines, which reduce prefrontal and hippocampal plasticity. Weaker prefrontal control releases limbic reactivity and blunts reward. The resulting rumination, poor sleep and withdrawal generate more stress.

Each loop is a positive feedback. In dynamical-systems terms, positive feedback can create a second stable state: a "depressed attractor" the system stays in after the trigger is gone. The diagram below summarises the loops; Section 5 reviews the mathematics.

&#91;embedded content: Integrative model of MDD pathways · 6 levels, 1 feedback loop\]

Each downward arrow is a pathway with direct evidence in this section. The return arrow on the right is what can make the illness self-sustaining.

## 3. Brain regions and networks

MDD involves a distributed circuit, not one region. Its core is a ventral "affective" system (sgACC, amygdala, insula, hypothalamus, ventral striatum) held in check by a dorsal "control" system (dlPFC, dorsal ACC, parietal cortex). Brainstem monoamine nuclei and the lateral habenula tune both. Figure 1 maps the 17 regions in the table; numbers match.

&#91;image: Glass-brain map of 17 regions implicated in MDD, coloured by system\]

*Figure 1. Core circuit of MDD in MNI space (approximate canonical coordinates, for display).*

| # | Region | What it does | How its role was found | What changes in MDD |
| --- | --- | --- | --- | --- |
| 1 | Subgenual ACC (sgACC, Brodmann area 25) | Links emotion to autonomic and endocrine output | Brodmann defined area 25 by cytoarchitecture in 1909. Drevets et al. (1997) combined PET and MRI and found grey-matter loss and altered activity. Mayberg et al. (1999) showed it rises during induced sadness. | Over-active and over-coupled to the default mode network (Greicius et al., 2007). Activity falls with recovery. First DBS target for depression (Mayberg et al., 2005). |
| 2 | Pregenual / rostral ACC | Emotion regulation; bridges dorsal and ventral systems | Mayberg (1997) placed it at the centre of her limbic–cortical model | Higher pre-treatment metabolism predicts better response (Mayberg, 1997) |
| 3 | Dorsal ACC | Conflict monitoring; salience network node | Seeley et al. (2007) separated salience and executive networks in resting fMRI | Stronger response to negative stimuli (Hamilton et al., 2012) |
| 4 | Ventromedial / medial PFC | Self-referential thought, valuation; default mode hub | Phineas Gage's 1848 injury (Harlow, 1848, 1868), reconstructed from his skull by Damasio et al. (1994), showed this region shapes personality and social judgement | Over-engaged during self-focus and rumination; a "dorsal nexus" links networks (Sheline et al., 2010) |
| 5 | Left dorsolateral PFC (dlPFC) | Working memory, cognitive control, top-down emotion regulation | Falls during sadness and rises with recovery (Mayberg et al., 1999). Lesions that cause depression map to a circuit centred on it (Padmanabhan et al., 2019; 461 lesions) | Under-active; frontoparietal network under-connected (Kaiser et al., 2015). The main TMS target |
| 6 | Lateral orbitofrontal cortex | Signals non-reward and punishment | Primate single-neuron work by Rolls and colleagues on reward value † | Lateral OFC connectivity up, medial OFC (reward) connectivity down, in 421 patients vs 488 controls (Cheng et al., 2016). Basis of the non-reward attractor theory (Rolls, 2016) |
| 7 | Amygdala | Threat detection, emotional salience and memory | Klüver and Bucy (1939) removed monkeys' temporal lobes and abolished fear ("psychic blindness"). Later work localised much of this to the amygdala † | Over-responds to masked fearful faces; normalises with treatment (Sheline et al., 2001). Seven days of escitalopram normalise it before mood changes (Godlewska et al., 2012) |
| 8 | Hippocampus | Episodic memory, context; inhibits the HPA axis via dense GR | Patient H.M.'s 1953 bilateral resection abolished new memory (Scoville & Milner, 1957) | Smaller: Cohen's d = −0.14 in 1,728 patients vs 7,199 controls; −0.17 if recurrent, −0.20 if onset at 21 or younger (Schmaal et al., 2016). Grows with ECT (Oltedal et al., 2018) |
| 9 | Nucleus accumbens / ventral striatum | Reward anticipation, motivation | Olds and Milner (1954) found rats would work to stimulate septal and striatal sites, opening reward neuroscience | Weaker response to reward (Pizzagalli et al., 2009). DBS target for anhedonia (Schlaepfer et al., 2008) |
| 10 | Anterior insula | Interoception, awareness of bodily state; salience hub | Craig (2009) synthesised its role in bodily awareness; Seeley et al. (2007) placed it in the salience network | Over-responds to negative stimuli. Baseline metabolism predicts CBT vs escitalopram response (McGrath et al., 2013) |
| 11 | Posterior cingulate / precuneus | Core of the default mode network; autobiographical thought | Raichle et al. (2001) named the "default mode" from regions that deactivate during tasks; it anticorrelates with task networks (Fox et al., 2005) | Default-mode dominance tracks rumination (Hamilton et al., 2011); direction of change is debated (see below) |
| 12 | Mediodorsal thalamus / pulvinar | Relays limbic–prefrontal loops | Classical tract-tracing anatomy † | Larger contribution to the default mode network (Greicius et al., 2007); higher resting pulvinar activity (Hamilton et al., 2012) |
| 13 | Hypothalamus | Drives the HPA axis (CRH), sleep and appetite | Ovine CRF was isolated and sequenced in 1981 (Vale et al., 1981 †) | CRH and cortisol over-activity; dexamethasone non-suppression (Carroll et al., 1981) |
| 14 | Lateral habenula | "Anti-reward": signals worse-than-expected outcomes and suppresses dopamine | Matsumoto and Hikosaka (2007) recorded it in monkeys; anatomy reviewed by Sutherland (1982 †) | In rodent models its input to VTA is potentiated (Li et al., 2011). Its NMDA-dependent bursting drives depression-like behaviour and ketamine blocks it (Yang et al., 2018; Cui et al., 2018) |
| 15 | Ventral tegmental area (VTA) | Dopamine source for reward learning and motivation | Dahlström and Fuxe (1964 †) mapped monoamine cell groups by fluorescence histochemistry | Silencing VTA dopamine neurons induces depression-like behaviour and activating them reverses it (Tye et al., 2013). Phasic firing raises susceptibility to social defeat (Chaudhury et al., 2013) |
| 16 | Dorsal raphe | Main serotonin source for the forebrain | Dahlström and Fuxe (1964 †) | Target of SSRIs. Drives passivity under uncontrollable stress (Maier & Seligman, 2016) |
| 17 | Locus coeruleus | Noradrenaline; arousal and stress response | Dahlström and Fuxe (1964 †) | Target of SNRIs and tricyclics; altered stress-related arousal |

### Large-scale networks

Most connectivity findings fall into four networks (Figure 2). The default mode network (DMN: medial PFC, PCC, angular gyrus, hippocampus) supports self-referential thought. The salience network (anterior insula, dorsal ACC, amygdala) flags what matters. The frontoparietal control network (dlPFC, posterior parietal) implements goal-directed control. The reward network (ventral striatum, OFC, VTA) drives motivation. Menon's "triple network" model frames psychopathology as failed switching between the first three (Menon, 2011 †).

&#91;image: Default mode, salience, frontoparietal and reward network nodes on glass brains\]

*Figure 2. Four large-scale networks, nodes from the Seitzman et al. (2020) atlas.*

A meta-analysis of 27 resting-state datasets (556 patients, 518 controls) found the frontoparietal network under-connected and the DMN over-connected and more coupled to frontoparietal regions (Kaiser et al., 2015). The 25-site REST-meta-MDD consortium (1,300 patients, 1,128 controls) found the opposite for the DMN: reduced connectivity, and only in recurrent MDD (Yan et al., 2019). Medication and illness stage likely explain part of the gap.

Precision functional mapping, which scans each person for hours, has produced the most striking recent result. The salience network was nearly twice as large in most depressed individuals, and stayed enlarged whatever their current mood (Lynch et al., 2024). That makes it a candidate trait marker.

### Circuit models: Mayberg's limbic–cortical model

Mayberg (1997) proposed that depression is a failure of coordination between a dorsal cortical compartment (dlPFC, dorsal ACC, parietal cortex) and a ventral limbic compartment (sgACC, insula, hypothalamus, brainstem), linked through the rostral ACC. Induced sadness in healthy people raises sgACC and lowers right dlPFC activity, and recovery reverses the pattern (Mayberg et al., 1999). This reciprocal relationship is the basis of Model 1 (Section 6) and the target logic of both TMS and DBS (Section 4).

&#91;embedded content: Limbic–cortical model after Mayberg (1997) · 2 compartments, 1 bridge, 4 modulators\]

In MDD the ventral side is over-active and the dorsal side under-active. Recovery by any route restores the balance (Mayberg et al., 1999).

### Biotypes and subtypes

Drysdale et al. (2017) clustered 1,188 people into four connectivity "biotypes" that predicted TMS response. A re-analysis with the same methods found neither the correlations nor the clusters statistically significant (Dinga et al., 2019). Tozzi et al. (2024) defined six biotypes in 801 untreated patients using default, salience and frontoparietal circuits plus task responses; they differed in symptoms and treatment response.

### How strong is the imaging evidence?

Group differences are real but small. In 861 patients and 948 controls, the best single imaging measure classified diagnosis only 54–56% correctly (Winter et al., 2022). A meta-analysis of 92 publications found no convergent abnormality in its main analyses (Gray et al., 2020). Only secondary analyses implicated sgACC, hippocampus, amygdala and putamen.

Causal methods are adding stronger evidence. Lesions that cause depression share a circuit centred on left dlPFC (Padmanabhan et al., 2019). Lesion and stimulation maps separate "dysphoric" from "anxiosomatic" symptom targets (Siddiqi et al., 2020).

## 4. How treatments act on the circuit

Effective treatments act at different levels but converge on the same circuit: they quiet sgACC and amygdala over-activity, restore dlPFC control and reward responsiveness, and rebuild synaptic connectivity. They differ mostly in speed. Drugs and psychotherapy take weeks; ketamine, sleep deprivation, ECT and accelerated TMS can act in hours to days.

| Treatment | Primary circuit action | Onset | Key evidence |
| --- | --- | --- | --- |
| SSRIs / SNRIs | Shift amygdala and emotional bias first; raise BDNF and plasticity later | 2–6 weeks | 522 trials, all 21 drugs beat placebo (Cipriani et al., 2018) |
| CBT and other psychotherapy | Strengthen prefrontal–hippocampal top-down control | Weeks | CBT vs control g = 0.79 across 409 trials (Cuijpers et al., 2023) |
| ECT | Brain-wide; grows hippocampal and amygdala volume | 1–3 weeks | Real vs sham effect size −0.91 (UK ECT Review Group, 2003) |
| rTMS / iTBS (left dlPFC) | Excites dlPFC; restores its anticorrelation with sgACC | 4–6 weeks | iTBS non-inferior to 10 Hz rTMS (Blumberger et al., 2018) |
| Accelerated iTBS (SNT/SAINT) | Same circuit, individual sgACC-anticorrelated target, 50 sessions in 5 days | Days | MADRS down 52.5% vs 11.1% sham (Cole et al., 2022) |
| DBS (subcallosal cingulate) | Modulates white-matter hub beside sgACC | Weeks to months | Open-label promise; sham-controlled trial negative (Holtzheimer et al., 2017) |
| Ketamine / esketamine | NMDA block; synaptogenesis in PFC; stops habenula bursting | Hours | 71% response at 24 h (Zarate et al., 2006) |
| Psilocybin | 5-HT2A agonism; desynchronises networks and lowers modularity | 1 day to weeks | 25 mg vs 1 mg: MADRS −6.6 at week 3 (Goodwin et al., 2022) |
| Zuranolone | GABA-A positive modulation | Days | Approved for postpartum depression, not MDD |
| Sleep deprivation | Raises sleep pressure; rapid but transient | Hours | Wu and Bunney (1990) |
| Exercise | Plasticity, inflammation and reward systems † | Weeks | Walking or jogging g = −0.62 (Noetel et al., 2024) |

&#91;image: TMS and DBS targets for depression on glass brains\]

*Figure 3. Neuromodulation targets in MNI space (approximate, for display).*

### Antidepressant drugs

A network meta-analysis of 522 trials and 116,477 participants found all 21 antidepressants more effective than placebo. Odds ratios for response ranged from 2.13 (amitriptyline) to 1.37 (reboxetine) (Cipriani et al., 2018). The average drug–placebo difference is modest, about 1.8 points on the Hamilton scale, and larger in severe depression (Kirsch et al., 2008).

The circuit story explains the delay. SSRIs shift emotional processing within days, before mood improves (Harmer et al., 2009). Seven days of escitalopram normalised amygdala hyper-reactivity to fearful faces before mood ratings separated from placebo (Godlewska et al., 2012). Patients then relearn from a less negatively biased world over weeks. Slower effects on BDNF and hippocampal neurogenesis consolidate the change (Santarelli et al., 2003; Harmer et al., 2017).

### Psychotherapy

Across 409 trials and 52,702 patients, CBT beat control conditions with g = 0.79. Combined CBT and medication beat medication alone (g = 0.51 in the short term) (Cuijpers et al., 2023).

Psychotherapy appears to work top-down. In a PET study of 17 patients, CBT raised hippocampal and dorsal cingulate activity and lowered frontal activity, a different pattern from paroxetine (Goldapple et al., 2004). DeRubeis et al. (2008) contrast therapy, which strengthens prefrontal control, with drugs that damp limbic reactivity. Baseline right anterior insula metabolism predicted which of CBT or escitalopram would work (McGrath et al., 2013).

### Electroconvulsive therapy (ECT)

ECT remains the most effective acute treatment for severe depression. Real ECT beat sham with a standardised effect of −0.91 across 6 trials (256 patients), and beat drugs with −0.80 across 18 trials (UK ECT Review Group, 2003). In 281 patients, hippocampal volume grew 0.28% per session (Oltedal et al., 2018). The growth was not positively linked to improvement, so it may be a marker rather than the mechanism.

### Transcranial magnetic stimulation (TMS)

George et al. (1995) first showed that daily left-prefrontal rTMS improves mood. A multisite trial of 301 patients confirmed it (O'Reardon et al., 2007), and the US FDA cleared it in 2008 †. Intermittent theta burst stimulation (iTBS), lasting 3 minutes, was non-inferior to 37.5-minute 10 Hz rTMS in more than 400 patients (Blumberger et al., 2018).

Target location matters. Fox et al. (2012) found that dlPFC sites more anticorrelated with sgACC in resting fMRI were more effective. Their optimal target was MNI (−38, 44, 26). TMS also normalised sgACC hyperconnectivity with the DMN (Liston et al., 2014).

Stanford Neuromodulation Therapy (SNT, formerly SAINT) combines a personalised anticorrelation target with 10 iTBS sessions a day for 5 days. In an open-label study of 22 patients, 90.5% of completers remitted (Cole et al., 2020). In a sham-controlled trial of 29 patients, MADRS fell 52.5% vs 11.1% at 4 weeks, with 78.6% remission in the active arm (Cole et al., 2022). The FDA cleared SNT in 2022 †. However, connectivity-guided targeting with standard iTBS dosing was no better than standard rTMS in 255 patients (Morriss et al., 2024).

### Deep brain stimulation (DBS)

Mayberg et al. (2005) implanted subcallosal cingulate electrodes in 6 treatment-resistant patients; 4 sustained a response at 6 months. In longer follow-up of 20 patients, 64.3% responded at the last visit, 3 to 6 years later (Kennedy et al., 2011). The sham-controlled BROADEN trial (90 patients) found no difference at 6 months, 20% vs 17% (Holtzheimer et al., 2017).

Tractography explained part of the gap. Every responder's stimulation reached a shared set of white-matter tracts: forceps minor, uncinate fasciculus, cingulum bundle and subcortical fibres. Electrode location alone did not separate responders (Riva-Posse et al., 2014). Other targets include the nucleus accumbens (3 patients; Schlaepfer et al., 2008) and the superolateral medial forebrain bundle (6 of 7 improved within days; Schlaepfer et al., 2013).

The newest step is closed-loop stimulation. In one patient, a personal amygdala biomarker triggered ventral striatal stimulation and produced rapid, lasting improvement (Scangos et al., 2021). Cingulate local field potentials have also been reported to track recovery during DBS (Alagapan et al., 2023 †).

### Ketamine and esketamine

A single sub-anaesthetic infusion of ketamine improves symptoms within hours (Berman et al., 2000). In 18 treatment-resistant patients, 71% responded the day after infusion, with an effect size of 1.46 (Zarate et al., 2006). Proposed mechanisms act at several levels:

- NMDA-receptor block triggers a glutamate surge, BDNF release and mTOR-dependent synapse formation in PFC (Li et al., 2010).
- New prefrontal spines are needed to sustain, but not to start, the response (Moda-Sava et al., 2019).
- Ketamine blocks NMDA-dependent burst firing in the lateral habenula (Yang et al., 2018).
- The metabolite (2R,6R)-HNK has antidepressant effects in mice through AMPA receptors, without NMDA block (Zanos et al., 2016); this remains debated.

Nasal esketamine with a new oral antidepressant cut MADRS about 4 points more than placebo spray at day 28 (Popova et al., 2019). The FDA approved it for treatment-resistant depression in 2019 †.

### Psychedelics

In a 6-week trial of 59 patients, psilocybin did not significantly beat escitalopram, a standard SSRI, on the primary measure (difference 2.0 points on the QIDS-SR-16) (Carhart-Harris et al., 2021). In 233 treatment-resistant patients, a single 25 mg dose beat 1 mg by 6.6 MADRS points at week 3; 10 mg did not (Goodwin et al., 2022). Psilocybin is not an approved treatment; phase 3 programmes were reporting in 2025–2026, so check current status.

The network effect is distinctive. Brain modularity fell after psilocybin, and the fall correlated with improvement (r = 0.54 at 6 months), with no such change after escitalopram (Daws et al., 2022). In healthy adults, psilocybin changed functional connectivity more than three times as much as methylphenidate, most strongly by desynchronising the DMN (Siegel et al., 2024).

**What these measures mean.** Both studies use functional connectivity: the correlation between the fMRI signals of two brain regions over minutes of scanning. Regions whose signals rise and fall together count as connected, and tightly connected groups form networks such as the DMN.

*Modularity* (Newman's Q) scores how cleanly this connectivity graph splits into separate networks. High Q means dense connections inside networks and few between them. Daws et al. computed Q from each patient's connectivity matrix before and after treatment. A fall in Q means the networks became less segregated, with more cross-talk between them. It does not mean the whole brain became more synchronised.

*Desynchronising the DMN* (Siegel et al.) describes the same blurring from inside the network. DMN regions such as medial prefrontal and posterior cingulate cortex stopped fluctuating together as tightly, so the network became less distinct from the rest of the brain. Both findings suggest psilocybin loosens rigid network boundaries. Whether that is how it relieves depression is still a hypothesis.

### Neuroactive steroids, sleep and exercise

Zuranolone, an oral GABA-A positive allosteric modulator, cut HAM-D scores by 14.1 vs 12.3 points at day 15 in 543 patients with MDD (Clayton et al., 2023). The FDA approved it in August 2023 for postpartum depression but not for MDD.

One night of sleep deprivation improves mood within hours in many patients, but most relapse after recovery sleep (Wu & Bunney, 1990). Across 218 trials and 14,170 participants, walking or jogging (g = −0.62), yoga (−0.55) and strength training (−0.49) all reduced depression (Noetel et al., 2024).

## 5. Mathematical and dynamical-systems models of MDD

Models of MDD share one idea: depression is a state a nonlinear system can fall into and stay in. Positive feedback creates multiple stable states (multistability); slow variables move the system between them; noise and stressors push it over thresholds. Eight families of models express this at different scales, from synapses to symptoms.

| Family | Representative work | State variables | What it explains | Main limitation |
| --- | --- | --- | --- | --- |
| Circuit attractor (spiking or rate) | Ramirez-Mahaluf et al., 2017; Rolls, 2016 | Firing rates of vACC/sgACC and dlPFC, or OFC populations | Why sgACC stays active after a sad event; how SSRIs and DBS act | Two-region scope; parameters not fitted to patients |
| Whole-brain network | Deco & Kringelbach, 2014; Kringelbach et al., 2020; Deco et al., 2018 | Local neural-mass or oscillator states on a structural connectome | Resting-state FC patterns; effects of drugs acting on receptor maps | Fitted mainly to healthy or psychedelic data so far |
| Tipping points | Scheffer et al., 2009; van de Leemput et al., 2014 | One or a few mood variables with a slowly moving control parameter | Sudden onset and recovery; early-warning signals | Signals are noisy and give false alarms (Helmich et al., 2023) |
| Symptom networks | Borsboom, 2017; Cramer et al., 2016 | Binary or continuous symptom states | Hysteresis: why episodes outlast stress; which symptoms to target | Networks estimated from cross-sectional data may not be causal |
| Neuroendocrine (HPA) | Gupta et al., 2007; Sriram et al., 2012; Walker et al., 2010 | CRH, ACTH, cortisol, GR | Bistable feedback; cortisol rhythms in depression vs PTSD; ultradian pulses | Few patient-level validations |
| Reinforcement learning and Bayesian | Huys et al., 2013; Huys & Dayan, 2009; Rutledge et al., 2014; Eldar et al., 2016 | Values, learning rates, reward sensitivity, beliefs about control | Anhedonia, negative bias, helplessness, mood dynamics | Parameter reliability is often low † |
| Active inference and allostasis | Stephan et al., 2016; Barrett et al., 2016 | Beliefs about bodily states and one's ability to control them | Fatigue, interoceptive symptoms, low self-efficacy | Mostly conceptual; few quantitative tests |
| Disease course (kindling, noise) | Post, 1992; Huber et al., 1999, 2003; Demic & Cheng, 2014 | Episode-generating oscillator or state machine with slow sensitization | Recurrence becoming autonomous; noise effects; chronic vs episodic courses | Hard to fit to sparse clinical histories |

### Circuit attractor models

Ramirez-Mahaluf et al. (2017) built a spiking network of two mutually inhibiting areas: ventral ACC for emotional processing and dlPFC for cognitive processing. Slowing glutamate clearance in vACC produced sustained vACC activity that resisted dlPFC activation and disrupted dlPFC responses to cognitive tasks. SSRIs were modelled as 5-HT1A activation in vACC. They normalised hyperactivity in a dose-dependent way but also blunted normal emotional responses. DBS was modelled as 130 Hz stimulation of vACC interneurons. The model also predicted oscillatory markers in the theta and beta/gamma bands.

Rolls (2016) proposed a similar attractor for the lateral orbitofrontal "non-reward" system: triggered too easily, it stays active and is sustained by rumination. Both build on the Wilson–Cowan formalism for interacting excitatory and inhibitory populations (Wilson & Cowan, 1972). Model 1 in Section 6 is a rate-model reduction of the first.

### Whole-brain network models

Whole-brain models place a neural-mass or oscillator model at each region and couple regions through a diffusion-MRI connectome (Deco & Kringelbach, 2014; Breakspear, 2017). Kringelbach et al. (2020) coupled such a model to serotonin release from the raphe, weighted by 5-HT2A receptor density from PET, and fitted it to psilocybin fMRI in healthy volunteers. Deco et al. (2018) used receptor maps to explain the effects of LSD. Fitting these models to depressed patients, and simulating TMS or DBS in silico, is an active frontier. Model 6 uses the simplest member of this family, a linear stochastic network.

### Tipping points and early-warning signals

Complex systems approaching a tipping point (a fold bifurcation) recover more slowly from small perturbations. This "critical slowing down" raises autocorrelation and variance (Scheffer et al., 2009). The canonical form is:

```latex
\frac{dx}{dt} = h + r x - x^{3} + \sigma \, \xi(t)
```

In experience-sampling data, rising autocorrelation, variance and cross-emotion correlation preceded transitions into and out of depression (van de Leemput et al., 2014). Single-patient studies during antidepressant tapering found similar warnings (Wichers et al., 2016; Wichers et al., 2020). Emotional inertia, the autocorrelation of affect, is higher in depression (Kuppens et al., 2010; Houben et al., 2015).

The signal is real but weak at the individual level. In a preregistered study of 41 patients sampled 5 times a day for 4 months, rising autocorrelation preceded 8 of 9 symptom transitions but also appeared in 62.5% of people without one; variance did not discriminate (Helmich et al., 2023). Model 3 reproduces this mixture of real signal and false alarms.

### Symptom networks

The network theory treats symptoms as causally interacting parts rather than effects of one hidden disease (Borsboom & Cramer, 2013; Borsboom, 2017). Cramer et al. (2016) simulated 14 binary symptoms with weights estimated from twin data:

```latex
A_i^{t} = \sum_j c\, W_{ij} X_j^{t-1} + S_i^{t}, \qquad P(X_i^{t}=1) = \frac{1}{1 + e^{\,b_i - A_i^{t}}}
```

Here c is overall connectivity, S is stress and b\_i is each symptom's threshold. Strongly connected networks jumped between a healthy and a depressed state, avoided intermediate states, and showed hysteresis: recovery needed a larger fall in stress than the rise that caused onset. Longitudinal networks can also be estimated from experience-sampling data with multilevel vector autoregression (Bringmann et al., 2013). Model 2 reimplements the Cramer model with illustrative weights.

### Neuroendocrine models of the HPA axis

Gupta et al. (2007) added the glucocorticoid receptor to a CRH–ACTH–cortisol model. GR boosting its own synthesis produced two stable states; sustained stress could flip the axis into a high-GR, low-cortisol state, a pattern linked to hypocortisolism. Sriram et al. (2012) fitted a related model to 24-hour cortisol profiles. Depression corresponded to weaker negative feedback with a high, variable nadir; PTSD to strong feedback with a low nadir. Walker et al. (2010) showed that a delayed pituitary–adrenal loop alone generates hourly (ultradian) cortisol pulses. Model 4 explores the opposite loop to Gupta's: cortisol-induced GR down-regulation, the core of the GR-resistance hypothesis.

### Reinforcement learning and Bayesian models

Computational psychiatry describes behaviour with model parameters that can be estimated per person (Montague et al., 2012; Huys et al., 2016; Friston et al., 2014). Fitting a Q-learning model to probabilistic-reward-task data, Huys et al. (2013) found that depression and anhedonia lowered reward sensitivity more than learning rate:

```latex
Q_{t+1}(s,a) = Q_t(s,a) + \varepsilon\,\big(\rho\, r_t - Q_t(s,a)\big)
```

A meta-analysis found patients with mood and anxiety disorders have higher punishment learning rates and slightly lower reward learning rates (Pike & Robinson, 2022). Depressed patients learned more from negative than positive outcomes in a bandit task (Vandendriessche et al., 2023).

Other models target mood itself. Momentary happiness follows a decaying sum of recent rewards, expectations and prediction errors, replicated in 18,420 smartphone users (Rutledge et al., 2014). Eldar et al. (2016) propose that mood tracks the momentum of outcomes and biases how new ones are perceived, a loop that can destabilise mood. Learned helplessness has been formalised as a learned prior that outcomes are uncontrollable (Huys & Dayan, 2009), and stress biases controllability inference (Ligneul et al., 2022). Serotonin has been modelled as Pavlovian pruning of negative thought paths (Dayan & Huys, 2008). Model 5 simulates the reward-sensitivity result.

### Active inference and allostasis

These models treat the brain as predicting and regulating the body. Chronic dysregulation sensed through interoception could produce a belief of low "allostatic self-efficacy": fatigue first, then depression (Stephan et al., 2016). Barrett et al. (2016) propose that depression arises from an energy-inefficient predictive system with poorly calibrated interoceptive predictions.

### Models of the illness course

Huber et al. (1999) used a neuron-like oscillator to model disease course. Raising a single disease parameter moved the system from stable to periodic to chaotic dynamics, and noise widened the range of behaviour. A later paper modelled episode sensitization: positive feedback between the disease process and its episodes shifts the course from triggered to autonomous episodes (Huber et al., 2003). Demic and Cheng (2014) combined a finite-state machine with a dynamical model and found patients split into a high-risk chronic group and a low-risk stochastic group. In that model antidepressants and CBT changed only a few parameters.

Two related models are worth knowing. The two-process model of sleep regulation explains rapid antidepressant effects of sleep deprivation (Borbély & Wirz-Justice, 1982). Best et al. (2010) modelled serotonin synthesis, release and reuptake in a single terminal, a building block for pharmacological simulation. Bipolar disorder has its own oscillator models (Goldbeter, 2011), a useful contrast to unipolar MDD. Durstewitz et al. (2021) and Nelson et al. (2017) review the move from static to dynamic models of mental illness.

## 6. Simulations: six models, implemented and run

All six models produce a "depressed" state that persists after its trigger is removed, and each identifies a different lever for getting out. They are teaching models: small re-implementations of published ideas, with parameters set by hand to show the mechanism, not fitted to patients. Numbers below are in model units unless stated.

| Model | Based on | Key result in this run |
| --- | --- | --- |
| 1. Cingulo-frontal attractor | Ramirez-Mahaluf et al., 2017 | Below glutamate clearance k ≈ 0.16, a sad event leaves vACC stuck on and dlPFC suppressed |
| 2. Symptom-network hysteresis | Cramer et al., 2016 | Strong network: onset at stress 0.95, recovery only at −0.11; 60 of 60 runs still ill after stress returns to baseline |
| 3. Tipping point and kindling | van de Leemput et al., 2014; Huber et al., 2003 | Autocorrelation rises before 97% of transitions, but 22% of runs without a transition look the same |
| 4. HPA axis and GR feedback | Holsboer, 2000; Gupta et al., 2007 | 2× stress for 6 weeks locks in 3.4× higher cortisol; raising GR synthesis restores normal levels within 7 days |
| 5. Reward learning | Huys et al., 2013 | Low reward sensitivity caps response bias at about 0.09; low learning rate only delays it |
| 6. Brain-network FC | Gilson et al., 2016 †; Fox et al., 2012 | Weaker dlPFC control raises sgACC–PCC correlation from 0.08 to 0.36 and halves dlPFC suppression of sgACC |

### Model 1 · Cingulo-frontal attractor network

Two rate populations stand for ventral/subgenual ACC (r\_v) and dlPFC (r\_d). They inhibit each other with weight w\_c. G is extracellular glutamate in vACC, cleared at rate k:

```latex
\dot r_v = -r_v + f\!\left(w_v r_v + g\,G - w_c r_d + I_v^{0} + I_v(t)\right),\quad \dot r_d = -r_d + f\!\left(w_d r_d - w_c r_v + I_d^{0} + I_d(t)\right),\quad \tau_G \dot G = -k\,G + a\, r_v
```

f is a sigmoid with threshold 0.5 and slope 0.05; w\_v = 0.2, w\_d = 0.5, w\_c = 0.8, g = 0.6, a = 0.1, τ\_G = 2. A "sad event" is a 20-unit input pulse to vACC.

&#91;image: Model 1 simulation: cingulo-frontal attractor, bifurcation diagram and treatments\]

*Figure 4. Model 1: a sad event, the bifurcation in glutamate clearance, and four treatments.*

With normal clearance (k = 1), the sad event briefly switches vACC on and dlPFC off, then the system returns to the healthy state. With slow clearance (k = 0.1), accumulated glutamate keeps vACC active after the event and dlPFC stays suppressed. A bistable region with two coexisting attractors appears for k below about 0.16 (panel B).

The four treatments separate cleanly (panel C):

- **SSRI-like tonic inhibition of vACC** (5-HT1A) gives remission at once, but a second sad event no longer evokes any vACC response. This reproduces the emotional blunting Ramirez-Mahaluf et al. reported.
- **DBS-like pulsed inhibition** gives remission within about 30 time units. A second sad event evokes a normal transient response, and the system recovers while stimulation stays on.
- **TMS-like dlPFC bursts** flip the switch back after the first burst. Because clearance is still slow, the second sad event re-traps the system: remission without reduced vulnerability, which relapses.
- **Restoring glutamate clearance** (k ramped from 0.1 to 0.6) gives remission only after a delay of about 51 units. Emotional reactivity is then normal and the system is no longer vulnerable.

The lesson: state-resetting treatments (TMS, DBS) and parameter-changing treatments (restoring clearance, plasticity) are different. Durable recovery needs the parameter to move out of the bistable range.

### Model 2 · Symptom network with hysteresis

Nine binary DSM-5 symptoms update asynchronously with Glauber dynamics. Each node uses the Cramer et al. (2016) activation rule with inverse temperature β = 4, illustrative weights (0.3–1.0) and thresholds (2.0–3.0). Stress S is swept slowly up and then down, averaged over 40 runs.

&#91;image: Model 2 simulation: symptom network and hysteresis loops\]

*Figure 5. Model 2: network structure, hysteresis loops at weak and strong connectivity, and response to a stress pulse.*

The weakly connected network (c = 0.5) has no hysteresis: symptoms switch on and off at the same stress, about 1.65. The strongly connected network (c = 1.5) switches on at S ≈ 0.95 but recovers only when stress falls to −0.11, a gap of 1.06.

A stress pulse (S = 1.8 for 80 sweeps) applied to both networks shows why this matters. Back at background stress (S = 0.4), the weak network recovered in all 60 runs. The strong network kept a mean of 6.8 active symptoms, and all 60 runs still met the five-symptom threshold. Removing the stressor is not enough once symptoms sustain each other. Treatments must lower connectivity or directly switch off central symptoms.

### Model 3 · Tipping point, critical slowing down and kindling

The top half integrates the fold normal form from Section 5 (r = 1, σ = 0.18). The load h rises linearly from −0.8 to 0.55 over 2,000 days, sampled daily. Early-warning indicators are lag-1 autocorrelation and variance of Gaussian-detrended residuals in a rolling window of half the pre-transition series. The bottom half is an excitable FitzHugh–Nagumo unit:

```latex
\dot x = x - \tfrac{x^{3}}{3} - y + I(t) + \sigma\xi(t), \qquad \dot y = \epsilon\,(x + a - b\,y), \qquad a \leftarrow \max(a - \Delta a,\ a_{\min}) \text{ at each episode}
```

Random stressors are brief pulses in I(t). Each episode lowers the threshold parameter a by 0.03 (from 1.25 to a floor of 0.85), the sensitization rule.

&#91;image: Model 3 simulation: tipping point, early-warning signals and kindling\]

*Figure 6. Model 3: landscape, transition, early-warning signals, ensemble test, and episode sensitization.*

The shift came at h = 0.26, before the deterministic fold at 0.385, because noise kicks the system over the shrinking barrier. In the example run, autocorrelation and variance rose steadily before the shift (Kendall τ = 0.83 and 0.98).

Across 60 runs, τ exceeded 0.5 before 97% of transitions (median 0.80). In 60 matched runs with no approaching tipping point, the median τ was −0.08, yet 22% still exceeded 0.5. This is the pattern Helmich et al. (2023) found in patients: a real group-level signal with too many false alarms for individual prediction.

In the kindling simulation, the first half produced 12 episodes, 11 after a stressor and 1 spontaneous. The second half produced 17, with 11 triggered and 6 spontaneous. As the threshold fell, episodes came more often and stopped needing triggers, the shift that Kendler et al. (2000) observed epidemiologically.

### Model 4 · HPA axis with glucocorticoid-receptor feedback

The model tracks CRH (C), ACTH (A), free cortisol (F), GR level (R) and dexamethasone (D\_x). Time is in hours. Cortisol bound to GR, B = R·F/(1+F), inhibits CRH and ACTH. Sustained high cortisol degrades GR through a steep Hill term:

```latex
\dot C = \frac{S(t)\,D(t)}{1 + (B/K_1)^2} - 2C,\quad \dot A = \frac{2C}{1 + (B_p/K_2)^2} - 3A,\quad \dot F = 1.8A - 0.6F,\quad \dot R = \gamma\Big[k_{R0}(1+u(t)) - k_{Rd}R - k_{deg}\frac{F^{4}}{K_F^{4}+F^{4}}R\Big]
```

D(t) is a 24-hour circadian drive peaking near 05:00, S(t) is stress, and u(t) is an antidepressant-induced rise in GR synthesis. Pariante and colleagues report that antidepressants increase GR expression †. B\_p adds dexamethasone at the pituitary. Parameters: K\_1 = K\_2 = 0.3, k\_R0 = 0.06, k\_Rd = 0.02, k\_deg = 0.2, K\_F = 0.5, γ = 0.25.

&#91;image: Model 4 simulation: HPA axis cortisol rhythms, stress map and treatment course\]

*Figure 7. Model 4: 24-hour cortisol in the two states, the stress dose × duration map, and a 240-day course.*

The loop "less GR → weaker feedback → more cortisol → less GR" creates two stable states. In the GR-resistant state, daily mean cortisol is 3.4× higher (0.50 vs 0.15) and the evening nadir is 2.2× higher (0.17 vs 0.08). Both match the direction of findings in depression (Stetler & Miller, 2011; Sriram et al., 2012).

Whether stress locks in the high-cortisol state depends on dose and duration. A 2× stress needed 42 days to switch the axis, 2.25× needed 28 days and 2.5× needed 21 days. Stress at 1.75× or less never switched it within 56 days.

In the 240-day course, 2× stress tipped the axis after 33 days, and cortisol stayed high for two months after the stress ended. A 50% rise in GR synthesis, applied for 8 weeks, normalised cortisol within 7 days. The healthy state persisted after the drug was stopped.

The model also reproduces dexamethasone non-suppression (Carroll et al., 1981). Dexamethasone at 23:00 cut next-morning cortisol to 17% of baseline in the normal state but only to 50% in the resistant state. Post-dexamethasone cortisol at 16:00 was 8× higher (0.13 vs 0.015).

### Model 5 · Reinforcement learning on the probabilistic reward task

Two hard-to-distinguish stimuli are shown. Correct answers to the "rich" stimulus are rewarded with probability 0.6, and to the "lean" one with probability 0.2 (Pizzagalli et al., 2005). The agent learns Q values with the Huys et al. (2013) update rule from Section 5. It chooses by a softmax over learned value plus an instruction weight (γ = 1.6), under perceptual confusion ζ = 0.32. Response bias is computed per 100-trial block as in the task:

```latex
\log b = \tfrac{1}{2}\log\frac{\text{Rich}_{\text{correct}}\cdot\text{Lean}_{\text{incorrect}}}{\text{Rich}_{\text{incorrect}}\cdot\text{Lean}_{\text{correct}}}
```

&#91;image: Model 5 simulation: response bias in the probabilistic reward task\]

*Figure 8. Model 5: response bias by block, and block-3 bias across reward sensitivity and learning rate.*

Simulated healthy participants (ρ = 1.0, ε = 0.2; 300 per group) built a bias toward the rich stimulus across blocks: 0.15, 0.18, 0.23. With low reward sensitivity (ρ = 0.4), bias stayed flat at 0.08–0.09. With a low learning rate (ε = 0.05), bias started lower (0.11) but caught up (0.22 by block 3).

The two deficits look alike in a short task but separate over time and in the parameter map (panel B). This is why Huys et al. (2013) could attribute anhedonia to reward sensitivity rather than learning.

### Model 6 · Linear stochastic brain-network model

Fourteen regions follow a multivariate Ornstein–Uhlenbeck process with signed effective connectivity W:

```latex
d\mathbf{x} = A\,\mathbf{x}\,dt + \sqrt{2D}\,d\mathbf{W},\quad A = -I + W,\qquad A\Sigma + \Sigma A^{\top} + 2D = 0
```

The stationary covariance Σ solves the Lyapunov equation, so functional connectivity is exact. A 4,000-unit simulation matched it (r = 0.99). Healthy couplings form DMN, salience, executive and reward modules, with inhibitory dlPFC → sgACC and parietal → PCC links. These produce the anticorrelation Fox et al. (2005) described.

The MDD variant makes seven changes drawn from Sections 3–4. sgACC couples to PCC and mPFC; amygdala drives sgACC; dlPFC → sgACC inhibition weakens; frontoparietal and VTA–NAcc coupling weaken; and mPFC–dlPFC coupling rises. sgACC also settles more slowly. The "TMS-like" variant restores dlPFC → sgACC inhibition and dlPFC–parietal coupling only. These couplings are a schematic of the literature, not an estimated connectome.

&#91;image: Model 6 simulation: network couplings, impulse response and functional connectivity\]

*Figure 9. Model 6: changed couplings, sgACC response to a dlPFC pulse, and FC matrices.*

In the MDD network, sgACC–PCC correlation rose from 0.08 to 0.36 and sgACC–dlPFC anticorrelation nearly vanished (−0.15 to −0.01). dlPFC–parietal correlation halved (0.30 to 0.15), as did VTA–NAcc correlation (0.25 to 0.13). A pulse to dlPFC suppressed sgACC less than half as much (trough −0.05 vs −0.11).

The TMS-like change restored the anticorrelation (−0.11) and the dlPFC response (−0.13). It left sgACC–DMN hyperconnectivity untouched at 0.36. Liston et al. (2014) did see that hyperconnectivity normalise after TMS, so the model implies that TMS must also change sgACC's own coupling, through plasticity, not only excite dlPFC. That prediction is testable.

### The code

Three Python files reproduce every figure. They need numpy, scipy, matplotlib, networkx and, for the brain maps, nilearn.

| File | Contents |
| --- | --- |
| mdd\_models.py | All six models as documented functions returning NumPy arrays |
| make\_figures.py | Runs each model, saves Figures 4–9 and prints the numbers quoted here; run `python make_figures.py` or `python make_figures.py 1 4` for selected models |
| brain\_maps.py | Glass-brain Figures 1–3 from MNI coordinates and the bundled Seitzman atlas |

Natural extensions: fit Model 5 to your own task data; replace Model 6's schematic W with an effective connectivity estimate from patient fMRI; add noise and a stressor process to Model 1 to study relapse statistics.

## 7. Open problems and where the field is going

The central problem is that group-average findings are robust but too small to guide individual care. Six open questions follow from the sections above.

1. **Heterogeneity.** With over a thousand symptom profiles (Fried & Nesse, 2015), "MDD" may pool several mechanisms. The single best imaging measure classifies only 54–56% of cases correctly (Winter et al., 2022). Precision mapping of individuals (Lynch et al., 2024) and biotypes that replicate (Tozzi et al., 2024; contrast Dinga et al., 2019) are the main responses.
2. **Cause versus correlate.** Most imaging is correlational, and many changes may be consequences of illness or medication. Lesion-network mapping, stimulation studies and longitudinal designs give stronger causal evidence (Padmanabhan et al., 2019; Siddiqi et al., 2020).
3. **How antidepressants work.** The serotonin-deficit story has given way to an emotional-learning and plasticity account (Harmer et al., 2017; Moncrieff et al., 2023; Jauhar et al., 2023). Why some patients respond and others do not is still unexplained.
4. **Targeting.** Personalised targets have strong rationale (Fox et al., 2012), but connectivity-guided iTBS did not beat standard rTMS (Morriss et al., 2024), and sham-controlled DBS was negative (Holtzheimer et al., 2017). Tractography and closed-loop sensing (Riva-Posse et al., 2014; Scangos et al., 2021) may be what was missing.
5. **Model validation.** Most dynamical models are fitted to no patient data, or to healthy volunteers. Early-warning signals give frequent false alarms at the individual level (Helmich et al., 2023). Model parameters must be reliable within people before they can stratify them.
6. **Linking scales.** Genes, cortisol, cytokines, synapses, circuits and symptoms are modelled separately. A multiscale model, for example HPA and inflammatory state setting the parameters of a circuit attractor, has not been built and validated.

### Promising directions for modelling research

- **Fit dynamical models to intensive longitudinal data.** Experience sampling and wearables give the dense individual time series that tipping-point and network models need.
- **Whole-brain models of patients.** Fitting connectome-based models to individual patients' fMRI would allow in-silico trials of TMS targets and DBS settings before treatment.
- **Computational phenotyping.** Reward sensitivity, punishment learning and controllability beliefs, measured with reliable tasks, could stratify patients for treatment.
- **Bifurcation-informed treatment design.** Model 1 suggests combining state-resetting treatments (TMS, ECT, ketamine) with parameter-changing ones (psychotherapy, plasticity-promoting drugs) to prevent relapse. That combination is testable.
- **Closed-loop control.** Control theory applied to sensed neural biomarkers could keep a patient's circuit out of the depressed basin, as the first closed-loop DBS case suggests (Scangos et al., 2021).

## 8. Reading list

Read in tier order: overviews first, then the landmark circuit papers, then the modelling core. Full citations are in Section 9.

### Tier 1 · Start here: overviews

1. Marx et al. (2023), *Major depressive disorder*, Nat Rev Dis Primers. The current all-round primer on clinical features, causes and treatment.
2. Malhi & Mann (2018), *Depression*, Lancet. Concise clinical review.
3. Price & Drevets (2010), *Neurocircuitry of mood disorders*. The anatomical map behind Section 3.
4. Pizzagalli (2014), *Depression, stress, and anhedonia*. Links stress, reward circuits and anhedonia.
5. Harmer, Duman & Cowen (2017), *How do antidepressants work?* The emotional-learning and plasticity account.
6. Krystal et al. (2019), *Ketamine: a paradigm shift*. Why rapid antidepressants changed the field.

### Tier 2 · Landmark circuit and imaging papers

1. Mayberg (1997) and Mayberg et al. (1999). The limbic–cortical model and its PET evidence.
2. Drevets et al. (1997). Subgenual PFC abnormalities.
3. Mayberg et al. (2005). First DBS for depression.
4. Greicius et al. (2007). sgACC and the default mode network.
5. Fox et al. (2012). Why some TMS sites work better.
6. Kaiser et al. (2015). Network meta-analysis of resting-state connectivity.
7. Schmaal et al. (2016). ENIGMA subcortical effect sizes.
8. Padmanabhan et al. (2019). Causal evidence from brain lesions.
9. Winter et al. (2022). How small the imaging effects really are.
10. Lynch et al. (2024). Salience network expansion with precision mapping.

### Tier 3 · Mechanisms

1. Holsboer (2000) and Pariante & Lightman (2008). The HPA axis and GR resistance.
2. Duman & Monteggia (2006). The neurotrophic model.
3. Miller & Raison (2016). Inflammation.
4. Li et al. (2010), Moda-Sava et al. (2019) and Yang et al. (2018). How ketamine acts on synapses and the habenula.
5. Adams et al. (2025). State of the art in depression genetics.
6. Moncrieff et al. (2023), with Jauhar, Arnone et al. (2023). Both sides of the serotonin debate.
7. Maier & Seligman (2016). Learned helplessness reinterpreted through neuroscience.

### Tier 4 · Modelling core

1. Scheffer et al. (2009). Early-warning signals for critical transitions, the general theory.
2. van de Leemput et al. (2014). Critical slowing down applied to depression.
3. Helmich et al. (2023). The preregistered patient test, and its limits.
4. Borsboom (2017) and Cramer et al. (2016). Network theory and its simulation.
5. Ramirez-Mahaluf et al. (2017). A biophysical circuit model of MDD and its treatments.
6. Huys et al. (2013). Reinforcement-learning parameters of anhedonia.
7. Huys, Maia & Frank (2016). Computational psychiatry as a field.
8. Deco & Kringelbach (2014) and Breakspear (2017). Whole-brain modelling.
9. Sriram et al. (2012) and Gupta et al. (2007). HPA-axis dynamics.
10. Huber et al. (2003). Episode sensitization with noise.
11. Durstewitz, Huys & Koppe (2021). Psychiatric illness as disordered network dynamics.

### Tier 5 · Textbooks for the mathematics

1. Strogatz, *Nonlinear Dynamics and Chaos*, 2nd ed. (CRC Press, 2015). Bifurcations, bistability and hysteresis from first principles.
2. Izhikevich, *Dynamical Systems in Neuroscience* (MIT Press, 2007). Phase planes and excitability in neurons.
3. Ermentrout & Terman, *Mathematical Foundations of Neuroscience* (Springer, 2010). Neural-mass and network models, including Wilson–Cowan.
4. Dayan & Abbott, *Theoretical Neuroscience* (MIT Press, 2001). The standard computational neuroscience text.
5. Sutton & Barto, *Reinforcement Learning: An Introduction*, 2nd ed. (MIT Press, 2018). The algorithms behind Model 5.
6. Redish & Gordon (eds.), *Computational Psychiatry: New Perspectives on Mental Illness* (MIT Press, 2016) †. Edited survey of the field.

## 9. References

Citations were checked against publisher, index or repository records for this report in November 2026. † marks details recalled but not re-checked; confirm them before citing in your own work.

### A–G

- Adams MJ, Streit F, et al.; Major Depressive Disorder Working Group of the Psychiatric Genomics Consortium (2025). Trans-ancestry genome-wide study of depression identifies 697 associations implicating cell types and pharmacotherapies. *Cell*, 188(3), 640–652.e9. [doi:10.1016/j.cell.2024.12.002](https://doi.org/10.1016/j.cell.2024.12.002)
- Alagapan S, Choi KS, Heisig S, et al. (2023). Cingulate dynamics track depression recovery with deep brain stimulation. *Nature*, 622, 130–138. †
- American Psychiatric Association (2022). *Diagnostic and Statistical Manual of Mental Disorders*, 5th ed., text revision (DSM-5-TR). [doi:10.1176/appi.books.9780890425787](https://doi.org/10.1176/appi.books.9780890425787)
- Baglioni C, Battagliese G, Feige B, et al. (2011). Insomnia as a predictor of depression: a meta-analytic evaluation of longitudinal epidemiological studies. *J Affect Disord*, 135(1–3), 10–19. [doi:10.1016/j.jad.2011.01.011](https://doi.org/10.1016/j.jad.2011.01.011)
- Barrett LF, Quigley KS, Hamilton P (2016). An active inference theory of allostasis and interoception in depression. *Phil Trans R Soc B*, 371(1708), 20160011. [doi:10.1098/rstb.2016.0011](https://doi.org/10.1098/rstb.2016.0011)
- Beck AT (2008). The evolution of the cognitive model of depression and its neurobiological correlates. *Am J Psychiatry*, 165(8), 969–977. [doi:10.1176/appi.ajp.2008.08050721](https://doi.org/10.1176/appi.ajp.2008.08050721)
- Berman RM, Cappiello A, Anand A, et al. (2000). Antidepressant effects of ketamine in depressed patients. *Biol Psychiatry*, 47(4), 351–354. DOI †
- Best J, Nijhout HF, Reed M (2010). Serotonin synthesis, release and reuptake in terminals: a mathematical model. *Theor Biol Med Model*, 7, 34. [doi:10.1186/1742-4682-7-34](https://doi.org/10.1186/1742-4682-7-34)
- Blumberger DM, Vila-Rodriguez F, Thorpe KE, et al. (2018). Effectiveness of theta burst versus high-frequency repetitive transcranial magnetic stimulation in patients with depression (THREE-D): a randomised non-inferiority trial. *Lancet*, 391(10131), 1683–1692. [doi:10.1016/S0140-6736(18)30295-2](<https://doi.org/10.1016/S0140-6736(18)30295-2>)
- Borbély AA, Wirz-Justice A (1982). Sleep, sleep deprivation and depression: a hypothesis derived from a model of sleep regulation. *Hum Neurobiol*, 1, 205–210.
- Border R, Johnson EC, Evans LM, et al. (2019). No support for historical candidate gene or candidate gene-by-interaction hypotheses for major depression across multiple large samples. *Am J Psychiatry*, 176(5), 376–387. [doi:10.1176/appi.ajp.2018.18070881](https://doi.org/10.1176/appi.ajp.2018.18070881)
- Borsboom D (2017). A network theory of mental disorders. *World Psychiatry*, 16(1), 5–13. [doi:10.1002/wps.20375](https://doi.org/10.1002/wps.20375)
- Borsboom D, Cramer AOJ (2013). Network analysis: an integrative approach to the structure of psychopathology. *Annu Rev Clin Psychol*, 9, 91–121. [doi:10.1146/annurev-clinpsy-050212-185608](https://doi.org/10.1146/annurev-clinpsy-050212-185608)
- Breakspear M (2017). Dynamic models of large-scale brain activity. *Nat Neurosci*, 20(3), 340–352. [doi:10.1038/nn.4497](https://doi.org/10.1038/nn.4497)
- Bringmann LF, Vissers N, Wichers M, et al. (2013). A network approach to psychopathology: new insights into clinical longitudinal data. *PLoS One*, 8(4), e60188. [doi:10.1371/journal.pone.0060188](https://doi.org/10.1371/journal.pone.0060188)
- Carhart-Harris R, Giribaldi B, Watts R, et al. (2021). Trial of psilocybin versus escitalopram for depression. *N Engl J Med*, 384(15), 1402–1411. [doi:10.1056/NEJMoa2032994](https://doi.org/10.1056/NEJMoa2032994)
- Carroll BJ, Feinberg M, Greden JF, et al. (1981). A specific laboratory test for the diagnosis of melancholia: standardization, validation, and clinical utility. *Arch Gen Psychiatry*, 38(1), 15–22. [doi:10.1001/archpsyc.1981.01780260017001](https://doi.org/10.1001/archpsyc.1981.01780260017001)
- Caspi A, Sugden K, Moffitt TE, et al. (2003). Influence of life stress on depression: moderation by a polymorphism in the 5-HTT gene. *Science*, 301(5631), 386–389. [doi:10.1126/science.1083968](https://doi.org/10.1126/science.1083968)
- Chaudhury D, Walsh JJ, Friedman AK, et al. (2013). Rapid regulation of depression-related behaviours by control of midbrain dopamine neurons. *Nature*, 493(7433), 532–536. [doi:10.1038/nature11713](https://doi.org/10.1038/nature11713)
- Cheng W, Rolls ET, Qiu J, et al. (2016). Medial reward and lateral non-reward orbitofrontal cortex circuits change in opposite directions in depression. *Brain*, 139(12), 3296–3309. [doi:10.1093/brain/aww255](https://doi.org/10.1093/brain/aww255)
- Cipriani A, Furukawa TA, Salanti G, et al. (2018). Comparative efficacy and acceptability of 21 antidepressant drugs for the acute treatment of adults with major depressive disorder: a systematic review and network meta-analysis. *Lancet*, 391(10128), 1357–1366. [doi:10.1016/S0140-6736(17)32802-7](<https://doi.org/10.1016/S0140-6736(17)32802-7>)
- Clayton AH, Lasser R, Parikh SV, et al. (2023). Zuranolone for the treatment of adults with major depressive disorder: a randomized, placebo-controlled phase 3 trial. *Am J Psychiatry*, 180, 676–684. [doi:10.1176/appi.ajp.20220459](https://doi.org/10.1176/appi.ajp.20220459)
- Cole EJ, Stimpson KH, Bentzley BS, et al. (2020). Stanford Accelerated Intelligent Neuromodulation Therapy for treatment-resistant depression. *Am J Psychiatry*, 177(8), 716–726. DOI †
- Cole EJ, Phillips AL, Bentzley BS, et al. (2022). Stanford Neuromodulation Therapy (SNT): a double-blind randomized controlled trial. *Am J Psychiatry*, 179, 132–141. [doi:10.1176/appi.ajp.2021.20101429](https://doi.org/10.1176/appi.ajp.2021.20101429)
- Coppen A (1967). The biochemistry of affective disorders. *Br J Psychiatry*, 113(504), 1237–1264. [doi:10.1192/bjp.113.504.1237](https://doi.org/10.1192/bjp.113.504.1237)
- Craig AD (2009). How do you feel — now? The anterior insula and human awareness. *Nat Rev Neurosci*, 10(1), 59–70. [doi:10.1038/nrn2555](https://doi.org/10.1038/nrn2555)
- Cramer AOJ, van Borkulo CD, Giltay EJ, et al. (2016). Major depression as a complex dynamic system. *PLoS One*, 11(12), e0167490. [doi:10.1371/journal.pone.0167490](https://doi.org/10.1371/journal.pone.0167490)
- Cui Y, Yang Y, Ni Z, et al. (2018). Astroglial Kir4.1 in the lateral habenula drives neuronal bursts in depression. *Nature*, 554(7692), 323–327. [doi:10.1038/nature25752](https://doi.org/10.1038/nature25752)
- Cuijpers P, Miguel C, Harrer M, et al. (2023). Cognitive behavior therapy vs. control conditions, other psychotherapies, pharmacotherapies and combined treatment for depression: a comprehensive meta-analysis including 409 trials with 52,702 patients. *World Psychiatry*, 22(1), 105–115. [doi:10.1002/wps.21069](https://doi.org/10.1002/wps.21069)
- Dahlström A, Fuxe K (1964). Evidence for the existence of monoamine-containing neurons in the central nervous system. *Acta Physiol Scand*, 62 Suppl 232, 1–55. †
- Damasio H, Grabowski T, Frank R, et al. (1994). The return of Phineas Gage: clues about the brain from the skull of a famous patient. *Science*, 264(5162), 1102–1105. [doi:10.1126/science.8178168](https://doi.org/10.1126/science.8178168)
- Dantzer R, O'Connor JC, Freund GG, et al. (2008). From inflammation to sickness and depression: when the immune system subjugates the brain. *Nat Rev Neurosci*, 9(1), 46–56. [doi:10.1038/nrn2297](https://doi.org/10.1038/nrn2297)
- Daws RE, Timmermann C, Giribaldi B, et al. (2022). Increased global integration in the brain after psilocybin therapy for depression. *Nat Med*, 28, 844–851. [doi:10.1038/s41591-022-01744-z](https://doi.org/10.1038/s41591-022-01744-z)
- Dayan P, Huys QJM (2008). Serotonin, inhibition, and negative mood. *PLoS Comput Biol*, 4(2), e4. [doi:10.1371/journal.pcbi.0040004](https://doi.org/10.1371/journal.pcbi.0040004)
- Deco G, Kringelbach ML (2014). Great expectations: using whole-brain computational connectomics for understanding neuropsychiatric disorders. *Neuron*, 84, 892–905. [doi:10.1016/j.neuron.2014.08.034](https://doi.org/10.1016/j.neuron.2014.08.034)
- Deco G, Cruzat J, Cabral J, et al. (2018). Whole-brain multimodal neuroimaging model using serotonin receptor maps explains non-linear functional effects of LSD. *Curr Biol*, 28(19), 3065–3074. [doi:10.1016/j.cub.2018.07.083](https://doi.org/10.1016/j.cub.2018.07.083)
- Demic S, Cheng S (2014). Modeling the dynamics of disease states in depression. *PLoS One*, 9(10), e110358. [doi:10.1371/journal.pone.0110358](https://doi.org/10.1371/journal.pone.0110358)
- DeRubeis RJ, Siegle GJ, Hollon SD (2008). Cognitive therapy versus medication for depression: treatment outcomes and neural mechanisms. *Nat Rev Neurosci*, 9(10), 788–796. [doi:10.1038/nrn2345](https://doi.org/10.1038/nrn2345)
- Dinga R, Schmaal L, Penninx BWJH, et al. (2019). Evaluating the evidence for biotypes of depression: methodological replication and extension of Drysdale et al. (2017). *NeuroImage Clin*, 22, 101796. [doi:10.1016/j.nicl.2019.101796](https://doi.org/10.1016/j.nicl.2019.101796)
- Dowlati Y, Herrmann N, Swardfager W, et al. (2010). A meta-analysis of cytokines in major depression. *Biol Psychiatry*, 67(5), 446–457. [doi:10.1016/j.biopsych.2009.09.033](https://doi.org/10.1016/j.biopsych.2009.09.033)
- Drevets WC, Price JL, Simpson JR, et al. (1997). Subgenual prefrontal cortex abnormalities in mood disorders. *Nature*, 386(6627), 824–827. [doi:10.1038/386824a0](https://doi.org/10.1038/386824a0)
- Drysdale AT, Grosenick L, Downar J, et al. (2017). Resting-state connectivity biomarkers define neurophysiological subtypes of depression. *Nat Med*, 23(1), 28–38. [doi:10.1038/nm.4246](https://doi.org/10.1038/nm.4246)
- Duman RS, Heninger GR, Nestler EJ (1997). A molecular and cellular theory of depression. *Arch Gen Psychiatry*, 54(7), 597–606. [doi:10.1001/archpsyc.1997.01830190015002](https://doi.org/10.1001/archpsyc.1997.01830190015002)
- Duman RS, Monteggia LM (2006). A neurotrophic model for stress-related mood disorders. *Biol Psychiatry*, 59(12), 1116–1127. [doi:10.1016/j.biopsych.2006.02.013](https://doi.org/10.1016/j.biopsych.2006.02.013)
- Durstewitz D, Huys QJM, Koppe G (2021). Psychiatric illnesses as disorders of network dynamics. *Biol Psychiatry Cogn Neurosci Neuroimaging*. [doi:10.1016/j.bpsc.2020.01.001](https://doi.org/10.1016/j.bpsc.2020.01.001)
- Eldar E, Rutledge RB, Dolan RJ, Niv Y (2016). Mood as representation of momentum. *Trends Cogn Sci*, 20(1), 15–24. [doi:10.1016/j.tics.2015.07.010](https://doi.org/10.1016/j.tics.2015.07.010)
- Fox MD, Snyder AZ, Vincent JL, et al. (2005). The human brain is intrinsically organized into dynamic, anticorrelated functional networks. *PNAS*, 102(27), 9673–9678. [doi:10.1073/pnas.0504136102](https://doi.org/10.1073/pnas.0504136102)
- Fox MD, Buckner RL, White MP, et al. (2012). Efficacy of transcranial magnetic stimulation targets for depression is related to intrinsic functional connectivity with the subgenual cingulate. *Biol Psychiatry*, 72(7), 595–603. [doi:10.1016/j.biopsych.2012.04.028](https://doi.org/10.1016/j.biopsych.2012.04.028)
- Fried EI, Nesse RM (2015). Depression is not a consistent syndrome: an investigation of unique symptom patterns in the STAR\*D study. *J Affect Disord*, 172, 96–102. [doi:10.1016/j.jad.2014.10.010](https://doi.org/10.1016/j.jad.2014.10.010)
- Friston KJ, Stephan KE, Montague R, Dolan RJ (2014). Computational psychiatry: the brain as a phantastic organ. *Lancet Psychiatry*, 1(2), 148–158. [doi:10.1016/S2215-0366(14)70275-5](<https://doi.org/10.1016/S2215-0366(14)70275-5>)
- GBD 2023 Mental Disorder Collaborators (2026). Updated trends in the global prevalence and burden of mental disorders, 1990–2023: a systematic analysis for the Global Burden of Disease Study 2023. *Lancet*, 407(10543), 2040–2064. [doi:10.1016/S0140-6736(26)00519-2](<https://doi.org/10.1016/S0140-6736(26)00519-2>)
- George MS, Wassermann EM, Williams WA, et al. (1995). Daily repetitive transcranial magnetic stimulation (rTMS) improves mood in depression. *NeuroReport*, 6(14), 1853–1856. [doi:10.1097/00001756-199510020-00008](https://doi.org/10.1097/00001756-199510020-00008)
- Gilson M, Moreno-Bote R, Ponce-Alvarez A, Ritter P, Deco G (2016). Estimation of directed effective connectivity from fMRI functional connectivity hints at asymmetries of cortical connectome. *PLoS Comput Biol*, 12(3), e1004762. †
- Godlewska BR, Norbury R, Selvaraj S, et al. (2012). Short-term SSRI treatment normalises amygdala hyperactivity in depressed patients. *Psychol Med*, 42(12), 2609–2617. [doi:10.1017/S0033291712000591](https://doi.org/10.1017/S0033291712000591)
- Goldapple K, Segal Z, Garson C, et al. (2004). Modulation of cortical-limbic pathways in major depression: treatment-specific effects of cognitive behavior therapy. *Arch Gen Psychiatry*, 61(1), 34–41. [doi:10.1001/archpsyc.61.1.34](https://doi.org/10.1001/archpsyc.61.1.34)
- Goldbeter A (2011). A model for the dynamics of bipolar disorders. *Prog Biophys Mol Biol*, 105, 119–127. [doi:10.1016/j.pbiomolbio.2010.11.007](https://doi.org/10.1016/j.pbiomolbio.2010.11.007)
- Goodwin GM, Aaronson ST, Alvarez O, et al. (2022). Single-dose psilocybin for a treatment-resistant episode of major depression. *N Engl J Med*, 387(18), 1637–1648. [doi:10.1056/NEJMoa2206443](https://doi.org/10.1056/NEJMoa2206443)
- Gray JP, Müller VI, Eickhoff SB, Fox PT (2020). Multimodal abnormalities of brain structure and function in major depressive disorder: a meta-analysis of neuroimaging studies. *Am J Psychiatry*, 177(5), 422–434. [doi:10.1176/appi.ajp.2019.19050560](https://doi.org/10.1176/appi.ajp.2019.19050560)
- Greicius MD, Flores BH, Menon V, et al. (2007). Resting-state functional connectivity in major depression: abnormally increased contributions from subgenual cingulate cortex and thalamus. *Biol Psychiatry*, 62(5), 429–437. [doi:10.1016/j.biopsych.2006.09.020](https://doi.org/10.1016/j.biopsych.2006.09.020)
- Gupta S, Aslakson E, Gurbaxani BM, Vernon SD (2007). Inclusion of the glucocorticoid receptor in a hypothalamic pituitary adrenal axis model reveals bistability. *Theor Biol Med Model*, 4, 8. [doi:10.1186/1742-4682-4-8](https://doi.org/10.1186/1742-4682-4-8)

### H–M

- Hamilton JP, Furman DJ, Chang C, et al. (2011). Default-mode and task-positive network activity in major depressive disorder: implications for adaptive and maladaptive rumination. *Biol Psychiatry*, 70(4), 327–333. [doi:10.1016/j.biopsych.2011.02.003](https://doi.org/10.1016/j.biopsych.2011.02.003)
- Hamilton JP, Etkin A, Furman DJ, et al. (2012). Functional neuroimaging of major depressive disorder: a meta-analysis and new integration of baseline activation and neural response data. *Am J Psychiatry*, 169(7), 693–703. [doi:10.1176/appi.ajp.2012.11071105](https://doi.org/10.1176/appi.ajp.2012.11071105)
- Hammen C (2005). Stress and depression. *Annu Rev Clin Psychol*, 1, 293–319. [doi:10.1146/annurev.clinpsy.1.102803.143938](https://doi.org/10.1146/annurev.clinpsy.1.102803.143938)
- Harlow JM (1848). Passage of an iron rod through the head. *Boston Med Surg J*, 39(20), 389–393. [doi:10.1056/NEJM184812130392001](https://doi.org/10.1056/NEJM184812130392001)
- Harlow JM (1868). Recovery from the passage of an iron bar through the head. *Publ Mass Med Soc*, 2(3), 327–347.
- Harmer CJ, Goodwin GM, Cowen PJ (2009). Why do antidepressants take so long to work? A cognitive neuropsychological model of antidepressant drug action. *Br J Psychiatry*, 195(2), 102–108. [doi:10.1192/bjp.bp.108.051193](https://doi.org/10.1192/bjp.bp.108.051193)
- Harmer CJ, Duman RS, Cowen PJ (2017). How do antidepressants work? New perspectives for refining future treatment approaches. *Lancet Psychiatry*, 4(5), 409–418. [doi:10.1016/S2215-0366(17)30015-9](<https://doi.org/10.1016/S2215-0366(17)30015-9>)
- Hasin DS, Sarvet AL, Meyers JL, et al. (2018). Epidemiology of adult DSM-5 major depressive disorder and its specifiers in the United States. *JAMA Psychiatry*, 75(4), 336–346. †
- Hasler G, van der Veen JW, Tumonis T, et al. (2007). Reduced prefrontal glutamate/glutamine and γ-aminobutyric acid levels in major depression determined using proton magnetic resonance spectroscopy. *Arch Gen Psychiatry*, 64(2), 193–200. [doi:10.1001/archpsyc.64.2.193](https://doi.org/10.1001/archpsyc.64.2.193)
- Helmich MA, Smit AC, Bringmann LF, et al. (2023). Detecting impending symptom transitions using early-warning signals in individuals receiving treatment for depression. *Clin Psychol Sci*, 11(6), 994–1010. [doi:10.1177/21677026221137006](https://doi.org/10.1177/21677026221137006)
- Holsboer F (2000). The corticosteroid receptor hypothesis of depression. *Neuropsychopharmacology*, 23(5), 477–501. [doi:10.1016/S0893-133X(00)00159-7](<https://doi.org/10.1016/S0893-133X(00)00159-7>)
- Holtzheimer PE, Husain MM, Lisanby SH, et al. (2017). Subcallosal cingulate deep brain stimulation for treatment-resistant depression: a multisite, randomised, sham-controlled trial. *Lancet Psychiatry*, 4(11), 839–849. [doi:10.1016/S2215-0366(17)30371-1](<https://doi.org/10.1016/S2215-0366(17)30371-1>)
- Houben M, Van Den Noortgate W, Kuppens P (2015). The relation between short-term emotion dynamics and psychological well-being: a meta-analysis. *Psychol Bull*, 141(4), 901–930. [doi:10.1037/a0038822](https://doi.org/10.1037/a0038822)
- Howard DM, Adams MJ, Clarke T-K, et al. (2019). Genome-wide meta-analysis of depression identifies 102 independent variants and highlights the importance of the prefrontal brain regions. *Nat Neurosci*, 22(3), 343–352. [doi:10.1038/s41593-018-0326-7](https://doi.org/10.1038/s41593-018-0326-7)
- Huber MT, Braun HA, Krieg JC (1999). Consequences of deterministic and random dynamics for the course of affective disorders. *Biol Psychiatry*, 46, 256–262. [doi:10.1016/S0006-3223(98)00311-4](<https://doi.org/10.1016/S0006-3223(98)00311-4>)
- Huber MT, Braun HA, Krieg JC (2003). On episode sensitization in recurrent affective disorders: the role of noise. *Neuropsychopharmacology*, 28(Suppl 1), S13–S20. [doi:10.1038/sj.npp.1300141](https://doi.org/10.1038/sj.npp.1300141)
- Huys QJM, Dayan P (2009). A Bayesian formulation of behavioral control. *Cognition*, 113, 314–328. DOI †
- Huys QJM, Maia TV, Frank MJ (2016). Computational psychiatry as a bridge from neuroscience to clinical applications. *Nat Neurosci*, 19(3), 404–413. [doi:10.1038/nn.4238](https://doi.org/10.1038/nn.4238)
- Huys QJM, Pizzagalli DA, Bogdan R, Dayan P (2013). Mapping anhedonia onto reinforcement learning: a behavioural meta-analysis. *Biol Mood Anxiety Disord*, 3, 12. [doi:10.1186/2045-5380-3-12](https://doi.org/10.1186/2045-5380-3-12)
- Jauhar S, Arnone D, Baldwin DS, et al. (2023). A leaky umbrella has little value: evidence clearly indicates the serotonin system is implicated in depression. *Mol Psychiatry*, 28(8), 3149–3152. [doi:10.1038/s41380-023-02095-y](https://doi.org/10.1038/s41380-023-02095-y)
- Jauhar S, Cowen PJ, Browning M (2023). Fifty years on: serotonin and depression. *J Psychopharmacol*, 37(3), 237–241. [doi:10.1177/02698811231161813](https://doi.org/10.1177/02698811231161813)
- Kaiser RH, Andrews-Hanna JR, Wager TD, Pizzagalli DA (2015). Large-scale network dysfunction in major depressive disorder: a meta-analysis of resting-state functional connectivity. *JAMA Psychiatry*, 72(6), 603–611. [doi:10.1001/jamapsychiatry.2015.0071](https://doi.org/10.1001/jamapsychiatry.2015.0071)
- Kendler KS, Karkowski LM, Prescott CA (1999). Causal relationship between stressful life events and the onset of major depression. *Am J Psychiatry*, 156(6), 837–841. [doi:10.1176/ajp.156.6.837](https://doi.org/10.1176/ajp.156.6.837)
- Kendler KS, Thornton LM, Gardner CO (2000). Stressful life events and previous episodes in the etiology of major depression in women: an evaluation of the "kindling" hypothesis. *Am J Psychiatry*, 157(8), 1243–1251. [doi:10.1176/appi.ajp.157.8.1243](https://doi.org/10.1176/appi.ajp.157.8.1243)
- Kennedy SH, Giacobbe P, Rizvi SJ, et al. (2011). Deep brain stimulation for treatment-resistant depression: follow-up after 3 to 6 years. *Am J Psychiatry*, 168(5), 502–510. [doi:10.1176/appi.ajp.2010.10081187](https://doi.org/10.1176/appi.ajp.2010.10081187)
- Kirsch I, Deacon BJ, Huedo-Medina TB, et al. (2008). Initial severity and antidepressant benefits: a meta-analysis of data submitted to the Food and Drug Administration. *PLoS Med*, 5(2), e45. [doi:10.1371/journal.pmed.0050045](https://doi.org/10.1371/journal.pmed.0050045)
- Klüver H, Bucy PC (1939). Preliminary analysis of functions of the temporal lobes in monkeys. *Arch Neurol Psychiatry*, 42, 979–1000.
- Krishnan V, Han MH, Graham DL, et al. (2007). Molecular adaptations underlying susceptibility and resistance to social defeat in brain reward regions. *Cell*, 131(2), 391–404. [doi:10.1016/j.cell.2007.09.018](https://doi.org/10.1016/j.cell.2007.09.018)
- Kringelbach ML, Cruzat J, Cabral J, et al. (2020). Dynamic coupling of whole-brain neuronal and neurotransmitter systems. *PNAS*, 117(17), 9566–9576. [doi:10.1073/pnas.1921475117](https://doi.org/10.1073/pnas.1921475117)
- Krystal JH, Abdallah CG, Sanacora G, et al. (2019). Ketamine: a paradigm shift for depression research and treatment. *Neuron*, 101(5), 774–778. [doi:10.1016/j.neuron.2019.02.005](https://doi.org/10.1016/j.neuron.2019.02.005)
- Kuppens P, Allen NB, Sheeber LB (2010). Emotional inertia and psychological maladjustment. *Psychol Sci*, 21(7), 984–991. [doi:10.1177/0956797610372634](https://doi.org/10.1177/0956797610372634)
- Li B, Piriz J, Mirrione M, et al. (2011). Synaptic potentiation onto habenula neurons in the learned helplessness model of depression. *Nature*, 470(7335), 535–539. [doi:10.1038/nature09742](https://doi.org/10.1038/nature09742)
- Li N, Lee B, Liu RJ, et al. (2010). mTOR-dependent synapse formation underlies the rapid antidepressant effects of NMDA antagonists. *Science*, 329, 959–964. [doi:10.1126/science.1190287](https://doi.org/10.1126/science.1190287)
- Ligneul R, Mainen ZF, Ly V, et al. (2022). Stress-sensitive inference of task controllability. *Nat Hum Behav*, 6, 812–822. [doi:10.1038/s41562-022-01306-w](https://doi.org/10.1038/s41562-022-01306-w)
- Liston C, Chen AC, Zebley BD, et al. (2014). Default mode network mechanisms of transcranial magnetic stimulation in depression. *Biol Psychiatry*, 76(7), 517–526. [doi:10.1016/j.biopsych.2014.01.023](https://doi.org/10.1016/j.biopsych.2014.01.023)
- Lynch CJ, Elbau IG, Ng T, et al. (2024). Frontostriatal salience network expansion in individuals in depression. *Nature*, 633(8030), 624–633. [doi:10.1038/s41586-024-07805-2](https://doi.org/10.1038/s41586-024-07805-2)
- Maier SF, Seligman MEP (2016). Learned helplessness at fifty: insights from neuroscience. *Psychol Rev*, 123(4), 349–367. [doi:10.1037/rev0000033](https://doi.org/10.1037/rev0000033)
- Malhi GS, Mann JJ (2018). Depression. *Lancet*, 392(10161), 2299–2312. [doi:10.1016/S0140-6736(18)31948-2](<https://doi.org/10.1016/S0140-6736(18)31948-2>)
- Marx W, Penninx BWJH, Solmi M, et al. (2023). Major depressive disorder. *Nat Rev Dis Primers*, 9(1), 44. [doi:10.1038/s41572-023-00454-1](https://doi.org/10.1038/s41572-023-00454-1)
- Matsumoto M, Hikosaka O (2007). Lateral habenula as a source of negative reward signals in dopamine neurons. *Nature*, 447(7148), 1111–1115. [doi:10.1038/nature05860](https://doi.org/10.1038/nature05860)
- Mayberg HS (1997). Limbic-cortical dysregulation: a proposed model of depression. *J Neuropsychiatry Clin Neurosci*, 9(3), 471–481. [doi:10.1176/jnp.9.3.471](https://doi.org/10.1176/jnp.9.3.471)
- Mayberg HS, Liotti M, Brannan SK, et al. (1999). Reciprocal limbic-cortical function and negative mood: converging PET findings in depression and normal sadness. *Am J Psychiatry*, 156(5), 675–682. [doi:10.1176/ajp.156.5.675](https://doi.org/10.1176/ajp.156.5.675)
- Mayberg HS, Lozano AM, Voon V, et al. (2005). Deep brain stimulation for treatment-resistant depression. *Neuron*, 45(5), 651–660. [doi:10.1016/j.neuron.2005.02.014](https://doi.org/10.1016/j.neuron.2005.02.014)
- McGrath CL, Kelley ME, Holtzheimer PE, et al. (2013). Toward a neuroimaging treatment selection biomarker for major depressive disorder. *JAMA Psychiatry*, 70(8), 821–829. [doi:10.1001/jamapsychiatry.2013.143](https://doi.org/10.1001/jamapsychiatry.2013.143)
- Menon V (2011). Large-scale brain networks and psychopathology: a unifying triple network model. *Trends Cogn Sci*, 15(10), 483–506. †
- Miller AH, Raison CL (2016). The role of inflammation in depression: from evolutionary imperative to modern treatment target. *Nat Rev Immunol*, 16(1), 22–34. [doi:10.1038/nri.2015.5](https://doi.org/10.1038/nri.2015.5)
- Moda-Sava RN, Murdock MH, Parekh PK, et al. (2019). Sustained rescue of prefrontal circuit dysfunction by antidepressant-induced spine formation. *Science*, 364(6436), eaat8078. [doi:10.1126/science.aat8078](https://doi.org/10.1126/science.aat8078)
- Moncrieff J, Cooper RE, Stockmann T, et al. (2023). The serotonin theory of depression: a systematic umbrella review of the evidence. *Mol Psychiatry*, 28(8), 3243–3256. [doi:10.1038/s41380-022-01661-0](https://doi.org/10.1038/s41380-022-01661-0)
- Montague PR, Dolan RJ, Friston KJ, Dayan P (2012). Computational psychiatry. *Trends Cogn Sci*, 16(1), 72–80. [doi:10.1016/j.tics.2011.11.018](https://doi.org/10.1016/j.tics.2011.11.018)
- Morriss R, Briley PM, Webster L, et al. (2024). Connectivity-guided intermittent theta burst versus repetitive transcranial magnetic stimulation for treatment-resistant depression: a randomized controlled trial. *Nat Med*, 30(2), 403–413. [doi:10.1038/s41591-023-02764-z](https://doi.org/10.1038/s41591-023-02764-z)

### N–Z

- Nelson B, McGorry PD, Wichers M, et al. (2017). Moving from static to dynamic models of the onset of mental disorder: a review. *JAMA Psychiatry*, 74(5), 528–534. [doi:10.1001/jamapsychiatry.2017.0001](https://doi.org/10.1001/jamapsychiatry.2017.0001)
- Noetel M, Sanders T, Gallardo-Gómez D, et al. (2024). Effect of exercise for depression: systematic review and network meta-analysis of randomised controlled trials. *BMJ*, 384, e075847. [doi:10.1136/bmj-2023-075847](https://doi.org/10.1136/bmj-2023-075847)
- Olds J, Milner P (1954). Positive reinforcement produced by electrical stimulation of septal area and other regions of rat brain. *J Comp Physiol Psychol*, 47(6), 419–427. [doi:10.1037/h0058775](https://doi.org/10.1037/h0058775)
- Oltedal L, Narr KL, Abbott C, et al. (2018). Volume of the human hippocampus and clinical response following electroconvulsive therapy. *Biol Psychiatry*, 84(8), 574–581. [doi:10.1016/j.biopsych.2018.05.017](https://doi.org/10.1016/j.biopsych.2018.05.017)
- O'Reardon JP, Solvason HB, Janicak PG, et al. (2007). Efficacy and safety of transcranial magnetic stimulation in the acute treatment of major depression: a multisite randomized controlled trial. *Biol Psychiatry*, 62(11), 1208–1216. [doi:10.1016/j.biopsych.2007.01.018](https://doi.org/10.1016/j.biopsych.2007.01.018)
- Osimo EF, Pillinger T, Rodriguez IM, et al. (2020). Inflammatory markers in depression: a meta-analysis of mean differences and variability in 5,166 patients and 5,083 controls. *Brain Behav Immun*, 87, 901–909. [doi:10.1016/j.bbi.2020.02.010](https://doi.org/10.1016/j.bbi.2020.02.010)
- Padmanabhan JL, Cooke D, Joutsa J, et al. (2019). A human depression circuit derived from focal brain lesions. *Biol Psychiatry*, 86(10), 749–758. [doi:10.1016/j.biopsych.2019.07.023](https://doi.org/10.1016/j.biopsych.2019.07.023)
- Pariante CM, Lightman SL (2008). The HPA axis in major depression: classical theories and new developments. *Trends Neurosci*, 31(9), 464–468. [doi:10.1016/j.tins.2008.06.006](https://doi.org/10.1016/j.tins.2008.06.006)
- Pariante CM, Miller AH (2001). Glucocorticoid receptors in major depression: relevance to pathophysiology and treatment. *Biol Psychiatry*, 49, 391–404. †
- Pigott HE, Kim T, Xu C, et al. (2023). What are the treatment remission, response and extent of improvement rates after up to four trials of antidepressant therapies in real-world depressed patients? A reanalysis of the STAR\*D study's patient-level data with fidelity to the original research protocol. *BMJ Open*, 13(7), e063095. [doi:10.1136/bmjopen-2022-063095](https://doi.org/10.1136/bmjopen-2022-063095)
- Pike AC, Robinson OJ (2022). Reinforcement learning in patients with mood and anxiety disorders vs control individuals: a systematic review and meta-analysis. *JAMA Psychiatry*, 79, 313–322. [doi:10.1001/jamapsychiatry.2022.0051](https://doi.org/10.1001/jamapsychiatry.2022.0051)
- Pizzagalli DA (2014). Depression, stress, and anhedonia: toward a synthesis and integrated model. *Annu Rev Clin Psychol*, 10, 393–423. [doi:10.1146/annurev-clinpsy-050212-185606](https://doi.org/10.1146/annurev-clinpsy-050212-185606)
- Pizzagalli DA, Holmes AJ, Dillon DG, et al. (2009). Reduced caudate and nucleus accumbens response to rewards in unmedicated individuals with major depressive disorder. *Am J Psychiatry*, 166(6), 702–710. [doi:10.1176/appi.ajp.2008.08081201](https://doi.org/10.1176/appi.ajp.2008.08081201)
- Pizzagalli DA, Jahn AL, O'Shea JP (2005). Toward an objective characterization of an anhedonic phenotype: a signal-detection approach. *Biol Psychiatry*, 57(4), 319–327. [doi:10.1016/j.biopsych.2004.11.026](https://doi.org/10.1016/j.biopsych.2004.11.026)
- Popova V, Daly EJ, Trivedi M, et al. (2019). Efficacy and safety of flexibly dosed esketamine nasal spray combined with a newly initiated oral antidepressant in treatment-resistant depression: a randomized double-blind active-controlled study. *Am J Psychiatry*, 176(6), 428–438. [doi:10.1176/appi.ajp.2019.19020172](https://doi.org/10.1176/appi.ajp.2019.19020172)
- Post RM (1992). Transduction of psychosocial stress into the neurobiology of recurrent affective disorder. *Am J Psychiatry*, 149(8), 999–1010. [doi:10.1176/ajp.149.8.999](https://doi.org/10.1176/ajp.149.8.999)
- Price JL, Drevets WC (2010). Neurocircuitry of mood disorders. *Neuropsychopharmacology*, 35(1), 192–216. [doi:10.1038/npp.2009.104](https://doi.org/10.1038/npp.2009.104)
- Price RB, Duman R (2020). Neuroplasticity in cognitive and psychological mechanisms of depression: an integrative model. *Mol Psychiatry*, 25(3), 530–543. [doi:10.1038/s41380-019-0615-x](https://doi.org/10.1038/s41380-019-0615-x)
- Raichle ME, MacLeod AM, Snyder AZ, et al. (2001). A default mode of brain function. *PNAS*, 98(2), 676–682. [doi:10.1073/pnas.98.2.676](https://doi.org/10.1073/pnas.98.2.676)
- Ramirez-Mahaluf JP, Roxin A, Mayberg HS, Compte A (2017). A computational model of major depression: the role of glutamate dysfunction on cingulo-frontal network dynamics. *Cereb Cortex*, 27(1), 660–679. [doi:10.1093/cercor/bhv249](https://doi.org/10.1093/cercor/bhv249)
- Riva-Posse P, Choi KS, Holtzheimer PE, et al. (2014). Defining critical white matter pathways mediating successful subcallosal cingulate deep brain stimulation for treatment-resistant depression. *Biol Psychiatry*, 76(12), 963–969. [doi:10.1016/j.biopsych.2014.03.029](https://doi.org/10.1016/j.biopsych.2014.03.029)
- Rolls ET (2016). A non-reward attractor theory of depression. *Neurosci Biobehav Rev*, 68, 47–58. [doi:10.1016/j.neubiorev.2016.05.007](https://doi.org/10.1016/j.neubiorev.2016.05.007)
- Rush AJ, Trivedi MH, Wisniewski SR, et al. (2006). Acute and longer-term outcomes in depressed outpatients requiring one or several treatment steps: a STAR\*D report. *Am J Psychiatry*, 163(11), 1905–1917. [doi:10.1176/appi.ajp.163.11.1905](https://doi.org/10.1176/appi.ajp.163.11.1905)
- Rutledge RB, Skandali N, Dayan P, Dolan RJ (2014). A computational and neural model of momentary subjective well-being. *PNAS*, 111(33), 12252–12257. [doi:10.1073/pnas.1407535111](https://doi.org/10.1073/pnas.1407535111)
- Sanacora G, Treccani G, Popoli M (2012). Towards a glutamate hypothesis of depression: an emerging frontier of neuropsychopharmacology for mood disorders. *Neuropharmacology*, 62(1), 63–77. [doi:10.1016/j.neuropharm.2011.07.036](https://doi.org/10.1016/j.neuropharm.2011.07.036)
- Santarelli L, Saxe M, Gross C, et al. (2003). Requirement of hippocampal neurogenesis for the behavioral effects of antidepressants. *Science*, 301(5634), 805–809. [doi:10.1126/science.1083328](https://doi.org/10.1126/science.1083328)
- Scangos KW, Khambhati AN, Daly PM, et al. (2021). Closed-loop neuromodulation in an individual with treatment-resistant depression. *Nat Med*, 27(10), 1696–1700. [doi:10.1038/s41591-021-01480-w](https://doi.org/10.1038/s41591-021-01480-w)
- Scheffer M, Bascompte J, Brock WA, et al. (2009). Early-warning signals for critical transitions. *Nature*, 461(7260), 53–59. [doi:10.1038/nature08227](https://doi.org/10.1038/nature08227)
- Schildkraut JJ (1965). The catecholamine hypothesis of affective disorders: a review of supporting evidence. *Am J Psychiatry*, 122(5), 509–522. [doi:10.1176/ajp.122.5.509](https://doi.org/10.1176/ajp.122.5.509)
- Schlaepfer TE, Cohen MX, Frick C, et al. (2008). Deep brain stimulation to reward circuitry alleviates anhedonia in refractory major depression. *Neuropsychopharmacology*, 33(2), 368–377. [doi:10.1038/sj.npp.1301408](https://doi.org/10.1038/sj.npp.1301408)
- Schlaepfer TE, Bewernick BH, Kayser S, et al. (2013). Rapid effects of deep brain stimulation for treatment-resistant major depression. *Biol Psychiatry*, 73, 1204–1212. [doi:10.1016/j.biopsych.2013.01.034](https://doi.org/10.1016/j.biopsych.2013.01.034)
- Schmaal L, Veltman DJ, van Erp TGM, et al. (2016). Subcortical brain alterations in major depressive disorder: findings from the ENIGMA Major Depressive Disorder working group. *Mol Psychiatry*, 21(6), 806–812. [doi:10.1038/mp.2015.69](https://doi.org/10.1038/mp.2015.69)
- Scoville WB, Milner B (1957). Loss of recent memory after bilateral hippocampal lesions. *J Neurol Neurosurg Psychiatry*, 20(1), 11–21. [doi:10.1136/jnnp.20.1.11](https://doi.org/10.1136/jnnp.20.1.11)
- Seeley WW, Menon V, Schatzberg AF, et al. (2007). Dissociable intrinsic connectivity networks for salience processing and executive control. *J Neurosci*, 27(9), 2349–2356. [doi:10.1523/JNEUROSCI.5587-06.2007](https://doi.org/10.1523/JNEUROSCI.5587-06.2007)
- Seitzman BA, Gratton C, Marek S, et al. (2020). A set of functionally-defined brain regions with improved representation of the subcortex and cerebellum. *NeuroImage*, 206, 116290. †
- Sheline YI, Wang PW, Gado MH, et al. (1996). Hippocampal atrophy in recurrent major depression. *PNAS*, 93(9), 3908–3913. [doi:10.1073/pnas.93.9.3908](https://doi.org/10.1073/pnas.93.9.3908)
- Sheline YI, Barch DM, Donnelly JM, et al. (2001). Increased amygdala response to masked emotional faces in depressed subjects resolves with antidepressant treatment: an fMRI study. *Biol Psychiatry*, 50(9), 651–658. DOI †
- Sheline YI, Price JL, Yan Z, Mintun MA (2010). Resting-state functional MRI in depression unmasks increased connectivity between networks via the dorsal nexus. *PNAS*, 107(24), 11020–11025. [doi:10.1073/pnas.1000446107](https://doi.org/10.1073/pnas.1000446107)
- Siddiqi SH, Taylor SF, Cooke D, et al. (2020). Distinct symptom-specific treatment targets for circuit-based neuromodulation. *Am J Psychiatry*, 177(5), 435–446. [doi:10.1176/appi.ajp.2019.19090915](https://doi.org/10.1176/appi.ajp.2019.19090915)
- Siegel JS, Subramanian S, Perry D, et al. (2024). Psilocybin desynchronizes the human brain. *Nature*, 632(8023), 131–138. [doi:10.1038/s41586-024-07624-5](https://doi.org/10.1038/s41586-024-07624-5)
- Sriram K, Rodriguez-Fernandez M, Doyle FJ III (2012). Modeling cortisol dynamics in the neuro-endocrine axis distinguishes normal, depression, and post-traumatic stress disorder (PTSD) in humans. *PLoS Comput Biol*, 8(2), e1002379. [doi:10.1371/journal.pcbi.1002379](https://doi.org/10.1371/journal.pcbi.1002379)
- Stephan KE, Manjaly ZM, Mathys CD, et al. (2016). Allostatic self-efficacy: a metacognitive theory of dyshomeostasis-induced fatigue and depression. *Front Hum Neurosci*, 10, 550. [doi:10.3389/fnhum.2016.00550](https://doi.org/10.3389/fnhum.2016.00550)
- Stetler C, Miller GE (2011). Depression and hypothalamic-pituitary-adrenal activation: a quantitative summary of four decades of research. *Psychosom Med*, 73(2), 114–126. [doi:10.1097/PSY.0b013e31820ad12b](https://doi.org/10.1097/PSY.0b013e31820ad12b)
- Sullivan PF, Neale MC, Kendler KS (2000). Genetic epidemiology of major depression: review and meta-analysis. *Am J Psychiatry*, 157(10), 1552–1562. [doi:10.1176/appi.ajp.157.10.1552](https://doi.org/10.1176/appi.ajp.157.10.1552)
- Sutherland RJ (1982). The dorsal diencephalic conduction system: a review of the anatomy and functions of the habenular complex. *Neurosci Biobehav Rev*, 6, 1–13. †
- Tozzi L, Zhang X, Pines A, et al. (2024). Personalized brain circuit scores identify clinically distinct biotypes in depression and anxiety. *Nat Med*, 30(7), 2076–2087. [doi:10.1038/s41591-024-03057-9](https://doi.org/10.1038/s41591-024-03057-9)
- Tye KM, Mirzabekov JJ, Warden MR, et al. (2013). Dopamine neurons modulate neural encoding and expression of depression-related behaviour. *Nature*, 493(7433), 537–541. [doi:10.1038/nature11740](https://doi.org/10.1038/nature11740)
- UK ECT Review Group (2003). Efficacy and safety of electroconvulsive therapy in depressive disorders: a systematic review and meta-analysis. *Lancet*, 361(9360), 799–808. [doi:10.1016/S0140-6736(03)12705-5](<https://doi.org/10.1016/S0140-6736(03)12705-5>)
- Vale W, Spiess J, Rivier C, Rivier J (1981). Characterization of a 41-residue ovine hypothalamic peptide that stimulates secretion of corticotropin and β-endorphin. *Science*, 213, 1394–1397. †
- van de Leemput IA, Wichers M, Cramer AOJ, et al. (2014). Critical slowing down as early warning for the onset and termination of depression. *PNAS*, 111(1), 87–92. [doi:10.1073/pnas.1312114110](https://doi.org/10.1073/pnas.1312114110)
- Vandendriessche H, Demmou A, Bavard S, et al. (2023). Contextual influence of reinforcement learning performance of depression: evidence for a negativity bias? *Psychol Med*, 53(10), 4696–4706. [doi:10.1017/S0033291722001593](https://doi.org/10.1017/S0033291722001593)
- Walker JJ, Terry JR, Lightman SL (2010). Origin of ultradian pulsatility in the hypothalamic-pituitary-adrenal axis. *Proc R Soc B*, 277, 1627–1633. [doi:10.1098/rspb.2009.2148](https://doi.org/10.1098/rspb.2009.2148)
- Wichers M, Groot PC, Psychosystems, ESM Group, EWS Group (2016). Critical slowing down as a personalized early warning signal for depression. *Psychother Psychosom*, 85(2), 114–116. [doi:10.1159/000441458](https://doi.org/10.1159/000441458)
- Wichers M, Smit AC, Snippe E (2020). Early warning signals based on momentary affect dynamics can expose nearby transitions in depression: a confirmatory single-subject time-series study. *J Person-Oriented Res*, 6(1), 1–15. [doi:10.17505/jpor.2020.22042](https://doi.org/10.17505/jpor.2020.22042)
- Wilson HR, Cowan JD (1972). Excitatory and inhibitory interactions in localized populations of model neurons. *Biophys J*, 12(1), 1–24. [doi:10.1016/S0006-3495(72)86068-5](<https://doi.org/10.1016/S0006-3495(72)86068-5>)
- Winter NR, Leenings R, Ernsting J, et al. (2022). Quantifying deviations of brain structure and function in major depressive disorder across neuroimaging modalities. *JAMA Psychiatry*, 79(9), 879–888. [doi:10.1001/jamapsychiatry.2022.1780](https://doi.org/10.1001/jamapsychiatry.2022.1780)
- World Health Organization (2026). Depressive disorder (depression). Fact sheet, 11 September 2026. [who.int](https://www.who.int/news-room/fact-sheets/detail/depression)
- Wray NR, Ripke S, Mattheisen M, et al. (2018). Genome-wide association analyses identify 44 risk variants and refine the genetic architecture of major depression. *Nat Genet*, 50(5), 668–681. [doi:10.1038/s41588-018-0090-3](https://doi.org/10.1038/s41588-018-0090-3)
- Wu JC, Bunney WE (1990). The biological basis of an antidepressant response to sleep deprivation and relapse: review and hypothesis. *Am J Psychiatry*, 147(1), 14–21. [doi:10.1176/ajp.147.1.14](https://doi.org/10.1176/ajp.147.1.14)
- Yan CG, Chen X, Li L, et al. (2019). Reduced default mode network functional connectivity in patients with recurrent major depressive disorder. *PNAS*, 116(18), 9078–9083. †
- Yang Y, Cui Y, Sang K, et al. (2018). Ketamine blocks bursting in the lateral habenula to rapidly relieve depression. *Nature*, 554(7692), 317–322. [doi:10.1038/nature25509](https://doi.org/10.1038/nature25509)
- Zanos P, Moaddel R, Morris PJ, et al. (2016). NMDAR inhibition-independent antidepressant actions of ketamine metabolites. *Nature*, 533(7604), 481–486. [doi:10.1038/nature17998](https://doi.org/10.1038/nature17998)
- Zarate CA, Singh JB, Carlson PJ, et al. (2006). A randomized trial of an N-methyl-D-aspartate antagonist in treatment-resistant major depression. *Arch Gen Psychiatry*, 63(8), 856–864. [doi:10.1001/archpsyc.63.8.856](https://doi.org/10.1001/archpsyc.63.8.856)

### Textbooks (Section 8)

- Dayan P, Abbott LF (2001). *Theoretical Neuroscience*. MIT Press.
- Ermentrout GB, Terman DH (2010). *Mathematical Foundations of Neuroscience*. Springer.
- Izhikevich EM (2007). *Dynamical Systems in Neuroscience*. MIT Press.
- Redish AD, Gordon JA, eds. (2016). *Computational Psychiatry: New Perspectives on Mental Illness*. MIT Press. †
- Strogatz SH (2015). *Nonlinear Dynamics and Chaos*, 2nd ed. CRC Press.
- Sutton RS, Barto AG (2018). *Reinforcement Learning: An Introduction*, 2nd ed. MIT Press.
