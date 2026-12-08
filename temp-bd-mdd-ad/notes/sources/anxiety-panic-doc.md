# Anxiety & Panic: Neurocircuitry, Treatment, and Mathematical Models

Nov 21, 2026 · @Atrin

## Summary

A panic attack is best explained as a runaway body–brain feedback loop: interoceptive signals (CO2, heartbeat, breathing) are detected in the brainstem and insula, valued as threatening by the amygdala and BNST, and turned into a sympathetic and respiratory surge by the hypothalamus, PAG and locus coeruleus, which in turn produces more interoceptive signal. Panic disorder is a loop with too much gain and too little braking.

- **Symptoms and scale.** At least 4 of 13 symptoms peaking within minutes; 22.7% of US adults have had an isolated attack and 4.7% develop panic disorder (sections 1–2).
- **Circuit.** Twelve regions in three tiers: detectors (NTS, insula), evaluators and regulators (amygdala, BNST, ACC, vmPFC, lateral PFC, hippocampus) and effectors (hypothalamus, PAG, locus coeruleus, raphe). CO2 can trigger panic even without an amygdala (section 3).
- **Networks.** Salience-network over-engagement with weak coupling to executive and default-mode networks (section 4).
- **Treatment.** SSRIs and benzodiazepines mainly turn down amygdala, insula and PAG gain; CBT and exposure mainly strengthen prefrontal regulation and extinction, with overlap (section 5).
- **Models.** Symptom-network ODEs, Bayesian/active-inference, circuit and neural-mass, DCM, Markov/HMM and tipping-point models; only neural-mass and DCM predict regional activity directly (section 6).
- **Simulations.** Four linked models (section 7) predict about 3-fold CO2 hypersensitivity in PD, a 4-fold rise in insula–amygdala resting connectivity that SSRIs and CBT reverse, an all-or-none amygdala response, and attacks that are forecastable only near a tipping point or from the measured trigger. Section 8 lists six falsifiable predictions.

## 1. The syndrome: symptoms, diagnosis, epidemiology

A panic attack is an abrupt surge of intense fear or discomfort that peaks within minutes and includes at least 4 of 13 symptoms; panic disorder (PD) is recurrent unexpected attacks plus at least one month of worry about further attacks or a maladaptive change in behaviour ([DSM-5 criteria, Canadian guideline table](https://bmcpsychiatry.biomedcentral.com/articles/10.1186/1471-244X-14-S1-S1/tables/11); [MSD Manual](https://www.msdmanuals.com/professional/psychiatric-disorders/anxiety-and-stressor-related-disorders/panic-attacks-and-panic-disorder)). Attacks often peak within seconds and fade over minutes to about half an hour ([St Joseph's ATRC](https://www.stjoes.ca/health-services/mental-health-addiction-services/mental-health-services/anxiety-treatment-and-research-clinic-atrc-/definitions-and-useful-links/panic-disorder-and-agoraphobia)). Since DSM-5, agoraphobia is a separate diagnosis, and "panic attack" is a specifier that can attach to any disorder.

### Stress, anxiety, anxiety disorder and panic: how they differ

The four terms differ in what drives them, how long they last and whether they cause harm: stress answers a present demand, anxiety anticipates a future threat, an anxiety disorder is anxiety that is excessive, persistent and impairing, and panic is a fear response to a threat felt as imminent, even when there is none.

| Term | What drives it | Time course | When it is a clinical problem | Main circuit (sections 3–4) |
| --- | --- | --- | --- | --- |
| Stress | An external demand, such as an exam or an argument; can help (meeting a deadline) or harm (lost sleep) ([NIMH](https://www.nimh.nih.gov/health/publications/so-stressed-out-fact-sheet/index.shtml)) | Fades once the situation is resolved | Not a diagnosis; a warning sign when it feels unmanageable, disrupts daily life, causes avoidance or seems always present (NIMH) | HPA axis (hypothalamic CRF → cortisol) and sympathetic output |
| Anxiety | Anticipation of a future or uncertain threat ([DSM-5 clinical synthesis](https://pmc.ncbi.nlm.nih.gov/articles/PMC6526972)); an internal reaction, often to stress (NIMH) | Persistent apprehension that can continue with no immediate threat (NIMH) | Normal and useful when proportionate to the threat | BNST (sustained threat), anterior insula, dACC, weakly checked by vmPFC |
| Anxiety disorder | The same fear and anxiety, but marked: out of proportion to the actual threat ([Craske & Stein, 2016](https://medfam.fmposgrado.unam.mx/wp-content/uploads/2021/05/craske2016.pdf)) | Persistent, typically at least 6 months for most disorders ([Focus review](https://psychiatryonline.org/doi/10.1176/appi.focus.15203)) | By definition: persistent and impairing social, work or other functioning; includes GAD, social anxiety, specific phobia, agoraphobia and panic disorder | Over-engaged salience network, weak prefrontal regulation |
| Panic attack | Fear: the response to a real or perceived imminent threat ([DSM-5 definition](https://medworksmedia.com/?p=7644)), here usually a bodily signal misread as danger | Abrupt surge peaking within minutes, fading within about half an hour | Not a diagnosis on its own: it occurs across many disorders and in 22.7% of adults at some point | CeA, PAG, hypothalamus, locus coeruleus (imminent-threat mode) |
| Panic disorder | Recurrent *unexpected* attacks | At least 1 month of worry about attacks or behaviour change after one | It is one of the anxiety disorders | The full loop in section 2, plus BNST-driven anticipatory anxiety between attacks |

The states feed each other: chronic stress raises anxiety, anticipatory anxiety about the next attack is what turns isolated panic attacks into panic disorder, and DSM-5 treats panic attacks as a particular type of fear response that features across the anxiety disorders ([DSM-5 text](https://medworksmedia.com/?p=7644)).

### The 13 symptoms and the circuits thought to generate them

The right-hand column is this report's synthesis of the circuit literature reviewed in sections 3–4 (Gorman 2000; Klein 1993; Johnson 2010; Feinstein 2013). Treat it as a working map, not a settled fact.

| DSM-5 symptom | Bodily system | Proposed generator (synthesis) |
| --- | --- | --- |
| Palpitations, pounding or fast heart | Cardiovascular | CeA, dorsomedial hypothalamus (orexin) and dlPAG drive sympathetic outflow; locus coeruleus (LC) |
| Sweating | Sympathetic | Hypothalamic sympathetic command |
| Trembling or shaking | Motor / adrenergic | LC noradrenaline, adrenal adrenaline |
| Shortness of breath, smothering | Respiratory | Brainstem chemoreceptors; amygdala and BNST acid-sensing (ASIC1a); "suffocation alarm" |
| Feeling of choking | Upper airway | PAG and brainstem respiratory pattern generators |
| Chest pain or discomfort | Interoceptive | Cardiac and visceral afferents re-represented in posterior to anterior insula |
| Nausea or abdominal distress | Vagal / visceral | Nucleus of the solitary tract (NTS), insula |
| Dizziness, light-headedness, faintness | Cerebrovascular | Hyperventilation lowers CO2, constricting cerebral vessels |
| Chills or heat sensations | Vasomotor | Hypothalamic thermoregulation |
| Paresthesias (tingling) | Hypocapnic alkalosis | Hyperventilation |
| Derealization or depersonalization | Cortical integration | Insula, ACC and prefrontal cortex (least understood) |
| Fear of losing control or "going crazy" | Cognitive appraisal | Catastrophic interpretation: dACC, dmPFC, anterior insula |
| Fear of dying | Imminent-threat state | Amygdala to PAG shift under proximal threat |

### How common it is

In the US National Comorbidity Survey Replication (N = 9,282), lifetime prevalence was 22.7% for isolated panic attacks, 3.7% for PD without agoraphobia and 1.1% for PD with agoraphobia ([Kessler et al., 2006](https://pmc.ncbi.nlm.nih.gov/articles/PMC1958997)). The 12-month prevalence of PD is 2.7% of US adults, and lifetime prevalence 4.7% ([NIMH](https://www.nimh.nih.gov/sites/default/files/documents/health/statistics/prevalence/file_6.pdf)). PD usually begins in late adolescence or early adulthood and affects women about twice as often as men ([MSD Manual](https://www.msdmanuals.com/professional/psychiatric-disorders/anxiety-and-stressor-related-disorders/panic-attacks-and-panic-disorder)).

Two laboratory facts anchor the biology. Patients are more sensitive than controls to inhaled CO2, and low baseline end-tidal CO2 with high breath-to-breath variability predicted CO2-induced panic in 98 subjects ([Papp et al., 1997](https://ajp.psychiatryonline.org/doi/10.1176/ajp.154.11.1557)). And intravenous sodium lactate provokes attacks in patients far more than in controls, a finding first reported in 1967 ([Pitts & McClure, 1967](https://scilit.com/publications/a09ab1c7c3a5867a63ed231271f51be4)).

## 2. How a panic attack happens: six mechanisms that fit together

The best current account is a positive-feedback loop: a bodily or contextual cue is flagged as threatening, the threat state raises arousal, and the arousal is read as further evidence of danger. The six theories below each describe one arc of that loop, and they are complementary rather than rival.

1. **The fear network (Gorman et al., 1989, revised 2000).** Panic uses the same circuit as conditioned fear in animals: an amygdala-centred network interacting with hippocampus and medial prefrontal cortex, with amygdala projections to hypothalamus and brainstem producing the autonomic and behavioural signs ([Gorman et al., 2000](https://pubmed.ncbi.nlm.nih.gov/10739407/)). Attacks are framed as a failure to coordinate "upstream" cortical and "downstream" brainstem information ([Dresler, review of the hypothesis](https://cambridge.org/core/journals/european-psychiatry/article/fc2505-revise-the-revised-the-neuroanatomical-hypothesis-of-panic-disorder/C189D0771789998E8A71C781DD5A6CFF)). The same paper attributes onset to heritable factors plus stressful life events, especially in early childhood.
2. **The suffocation false alarm (Klein, 1993).** A brainstem suffocation monitor with a pathologically low threshold misfires, producing sudden air hunger, brief hyperventilation, panic and the urge to flee; CO2 hypersensitivity is the marker of that deranged monitor ([Klein, 1993](https://www.erowid.org/references/refs_view.php?ID=7002)). Molecular support came later: in mice, inhaled CO2 lowers brain pH and acid-sensing ion channel 1a (ASIC1a) in the amygdala is needed for CO2-evoked fear ([Ziemann et al., 2009](https://pmc.ncbi.nlm.nih.gov/articles/PMC2808123)), and the BNST acts as a second acid sensor ([Taugher et al., 2014](https://pmc.ncbi.nlm.nih.gov/articles/PMC4115136)).
3. **An amygdala-independent interoceptive route.** Three patients with bilateral amygdala lesions, normally fearless, had panic attacks after one breath of 35% CO2 ([Feinstein et al., 2013](https://pmc.ncbi.nlm.nih.gov/articles/PMC3739474)). The authors argue that internally generated threat reaches brainstem and other sites directly, while external threats are processed through the amygdala ([BPS Research Digest](https://bps.org.uk/research-digest/extreme-fear-experienced-without-amygdala)). Adrenergic (isoproterenol) challenges replicated panic in these patients ([Khalsa et al., 2016](https://pmc.ncbi.nlm.nih.gov/articles/PMC4804013)).
4. **Catastrophic misinterpretation (Clark, 1986).** Normal anxiety sensations such as palpitations are read as signs of imminent catastrophe, which raises anxiety and the sensations further ([Clark, 1986](https://ora.ox.ac.uk/objects/uuid:96416d34-2558-4cef-9622-401c7b11490a)). Escape, avoidance and in-situation safety behaviours keep those beliefs from being disconfirmed ([Salkovskis, Clark & Gelder, 1996](https://oxicptr.web.ox.ac.uk/node/708211)).
5. **Interoceptive prediction error (Paulus & Stein, 2006).** Anxiety-prone people show an amplified signal of the difference between observed and expected body state, with the anterior insula at its centre ([Paulus & Stein, 2006](https://manuscript.isc.ac/Inventory/10/503067.htm)). Later work recast this in active-inference terms ([Paulus, Feinstein & Khalsa, 2019](https://pmc.ncbi.nlm.nih.gov/articles/PMC7280559)), and anterior insula activity tracks breathing-related predictions and prediction errors that differ with trait anxiety ([Harrison et al., 2021](https://pmc.ncbi.nlm.nih.gov/articles/PMC8691949)).
6. **Defence circuits and their brakes.** As a threat gets closer, human brain activity shifts from ventromedial prefrontal cortex to periaqueductal gray (PAG) ([Mobbs et al., 2007](https://pmc.ncbi.nlm.nih.gov/articles/PMC2648508)). The Deakin–Graeff hypothesis holds that serotonin promotes anticipatory anxiety via amygdala and prefrontal cortex but inhibits panic in the dorsal PAG, so panic is a failure of that brake ([Graeff review](https://scielo.br/j/pn/a/L4v65ZYyTV9wRZbZSbTDY3r/?lang=en)). In panic-prone rats, orexin neurons of the dorsomedial-perifornical hypothalamus drive lactate-induced panic, and orexin-1 antagonists block it ([Johnson et al., 2010](https://scholarworks.indianapolis.iu.edu/items/57d13c7e-08ed-41d3-a34a-144aadda1ae1)).

Put together: trigger → brainstem and insular detection → amygdala/BNST threat valuation (weakly checked by vmPFC and hippocampus) → hypothalamic, PAG and LC output → bodily arousal → feedback into the insula, and catastrophic appraisal in dACC/dmPFC turning the gain up. The diagram below draws this loop, and the network model in section 7 makes it quantitative.

&#91;embedded content: panic loop · synthesis of Gorman 2000, Klein 1993, Paulus & Stein 2006, Deakin & Graeff 1991\]

Read the middle row left to right as one attack building, the bottom row right to left as the body's reply, and the vertical arrow as the feedback that closes the loop; blue boxes are the brakes that treatment strengthens.

### Anxiety, not panic: how the systems interact

Anxiety uses the same parts as panic in a slower, sustained mode. The BNST rather than the PAG is the hub, uncertainty and predicted body states keep it engaged, and the core problem is weak braking rather than a runaway loop. Uncertainty about a possible future threat undermines the ability to avoid it or soften its impact, and that produces anxiety ([Grupe & Nitschke, 2013](https://pmc.ncbi.nlm.nih.gov/articles/PMC4276319/)).

&#91;embedded content: anxiety circuit · 14 interactions, synthesis of the sources in the table\]

Read top to bottom: three cortical regions appraise or brake, the hippocampus and insula supply context and body predictions, the amygdala and BNST hold the threat state, and the bottom row turns it into arousal, hormones and avoidance.

| # | Connection | What it does in anxiety | Behaviour it links to | Evidence |
| --- | --- | --- | --- | --- |
| 1 | Lateral PFC → vmPFC → amygdala | Reappraisal and attentional control damp the amygdala; the route may run through vmPFC or through lateral temporal cortex | Reframing worries; when weak, distractibility and threat-biased attention | Human fMRI: reappraisal meta-analysis of 48 studies ([Buhle et al., 2014](https://pubmed.ncbi.nlm.nih.gov/23765157/)); reduced prefrontal recruitment in trait anxiety ([Bishop, 2009](https://ora.ox.ac.uk/objects/uuid:07d012bf-b39a-4ed6-b928-15ff47b05078)) |
| 2 | Ventral hippocampus ↔ vmPFC | Carries context; theta synchrony rises in anxiety-provoking places | Caution and avoidance in exposed or unfamiliar places | Mouse recordings ([Adhikari et al., 2010](https://pmc.ncbi.nlm.nih.gov/articles/PMC2822726)) |
| 3 | vmPFC ⊣ amygdala | Safety and extinction signal that inhibits amygdala output | Feeling safe; when weak, fear generalises | Rat extinction ([Milad & Quirk, 2002](https://link.springer.com/article/10.1038/nature01138)); human DTI: stronger amygdala–vmPFC pathway, lower trait anxiety ([Kim & Whalen, 2009](https://pmc.ncbi.nlm.nih.gov/articles/PMC2791525)) |
| 4 | dmPFC/dACC ↔ amygdala | "Aversive amplification": coupling rises under threat and sustains the anxious state | Hypervigilance, threat bias, worry | Human threat-of-shock fMRI ([Robinson et al., 2012](https://pmc.ncbi.nlm.nih.gov/articles/PMC3288162); [Vytal et al., 2014](https://pmc.ncbi.nlm.nih.gov/articles/PMC4160361)); engaged without threat in GAD and social anxiety ([Robinson et al., 2014](https://pmc.ncbi.nlm.nih.gov/articles/PMC4337019)) |
| 5 | Insula ↔ dACC | Salience network flags what matters, including body signals | Attention captured by bodily and threat cues | Human network studies ([Sylvester et al., 2012](https://pmc.ncbi.nlm.nih.gov/articles/PMC3432139)) |
| 6 | Insula → amygdala and BNST | Predicted body states and uncertainty feed both threat hubs | Intolerance of uncertainty, "what if" thinking, body checking | Review and model ([Grupe & Nitschke, 2013](https://pmc.ncbi.nlm.nih.gov/articles/PMC4276319/figure/F1)); [Paulus & Stein, 2010](https://pmc.ncbi.nlm.nih.gov/articles/PMC2886901) |
| 7 | BLA ↔ ventral hippocampus | BLA input to the ventral hippocampus raises anxiety | Avoidance of exposed areas | Mouse optogenetics: activating raised and inhibiting lowered anxiety ([Felix-Ortiz et al., 2013](https://pmc.ncbi.nlm.nih.gov/articles/PMC4205569)) |
| 8 | BLA → CeA | This specific projection is anxiolytic; activating all BLA cells does the opposite | Exploring versus hunkering down | Mouse optogenetics ([Tye et al., 2011](https://pmc.ncbi.nlm.nih.gov/articles/PMC3154022)) |
| 9 | CeA → BNST | CRF turns brief fear into sustained anxiety | Lasting apprehension after a threat | Rat startle studies ([Davis et al., 2010](https://pmc.ncbi.nlm.nih.gov/articles/PMC2795099)) |
| 10 | Locus coeruleus → BLA | Noradrenaline acting on β-receptors increases anxiety-like behaviour | Arousal, vigilance, aversion | Mouse optogenetics ([McCall et al., 2017](https://pmc.ncbi.nlm.nih.gov/articles/PMC5550275)) |
| 11 | Dorsal raphe → BNST | Serotonin at 5-HT2C receptors activates CRF cells that silence anxiolytic BNST outputs | Anxiety and jitteriness early in SSRI treatment | Mouse optogenetics ([Marcinkiewcz et al., 2016](https://pmc.ncbi.nlm.nih.gov/articles/PMC5124365)) |
| 12 | BNST → PVN (HPA axis) | Extended-amygdala CRF raises HPA and autonomic excitability | Cortisol surges, stress physiology | Rodent stress review ([PMC4240627 table](https://pmc.ncbi.nlm.nih.gov/articles/PMC4240627/table/T1)) |
| 13 | BNST → lateral hypothalamus, parabrachial | Separate outputs set separate features: risk avoidance (LH) and breathing rate (PB); oval BNST promotes anxiety, anterodorsal BNST opposes it | Avoidance, fast breathing | Mouse optogenetics ([Kim et al., 2013](https://pmc.ncbi.nlm.nih.gov/articles/PMC6690364)) |
| 14 | Cortisol ⊣ hippocampus and PFC | Normally negative feedback; chronic stress shrinks hippocampal and prefrontal dendrites and grows BLA dendrites, weakening the feedback | Chronic stress tipping into lasting anxiety | Rat morphology ([Vyas et al., 2002](https://repository.ias.ac.in/100595/)); review ([PMC4240627 table](https://pmc.ncbi.nlm.nih.gov/articles/PMC4240627/table/T1)) |

Evidence strength is uneven. Rows 7–13 are causal manipulations in rodents; rows 1–6 come from human imaging, where links are correlations of activity and their direction is inferred from anatomy.

## 3. The brain regions: what each does and how it was discovered

Twelve structures recur across the panic literature, arranged in three tiers: detectors (insula, brainstem chemosensors, NTS), evaluators and regulators (amygdala, BNST, hippocampus, ACC, ventromedial and lateral prefrontal cortex) and effectors (hypothalamus, PAG, locus coeruleus, raphe). Recent systematic reviews agree that PD involves an extended fear network spanning brainstem, anterior and mid-cingulate cortex, insula and lateral and medial prefrontal cortex, and that amygdala hyperactivation depends strongly on paradigm and sample ([Sobanski & Wagner, 2017](https://pmc.ncbi.nlm.nih.gov/articles/PMC5371170); [Kyriakoulis et al., 2025](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC11916057/)).

### Amygdala (basolateral and central nuclei)

**Role.** The basolateral complex (BLA) links cues to aversive outcomes; the central nucleus (CeA) is the output stage that projects to hypothalamus, PAG and brainstem to produce the autonomic and behavioural signs of fear (Gorman 2000). It also senses CO2 directly through ASIC1a (Ziemann 2009), yet it is not required for CO2-induced panic (Feinstein 2013).

**Discovery.** Karl Friedrich Burdach named the almond-shaped mass in the anterior temporal lobe "amygdala" in 1819–1822, and Meynert gave the first anatomical description in 1867 ([Pabba, 2013](https://pmc.ncbi.nlm.nih.gov/articles/PMC3755265)). Klüver and Bucy (1937, 1939) found that bilateral temporal lobectomy in rhesus monkeys produced docility and loss of emotional reactivity, while amygdala stimulation potentiated flight and defence (de Molina & Hunsperger 1959; Ursin & Kaada 1960) ([review](https://pmc.ncbi.nlm.nih.gov/articles/PMC3838492)). Weiskrantz (1956) narrowed the fear deficit to the amygdala itself ([deCampo & Fudge](https://pmc.ncbi.nlm.nih.gov/articles/PMC3221880)), and LeDoux's conditioning work in the 1980s and 1990s mapped the thalamo-amygdala fear pathway.

### Bed nucleus of the stria terminalis (BNST)

**Role.** Part of the "extended amygdala". The CeA mediates short, phasic fear to discrete imminent threats, while the lateral BNST mediates sustained, anxiety-like responses to diffuse or long-lasting threat, with corticotropin-releasing factor (CRF) acting there ([Davis et al., 2010](https://pmc.ncbi.nlm.nih.gov/articles/PMC2795099)). In panic it is the best candidate for anticipatory anxiety between attacks; it also detects CO2-induced acidosis (Taugher 2014).

**Discovery.** Named for its position at the end of the stria terminalis, it was grouped with the central amygdala as one macrostructure in the extended-amygdala work of Heimer, Alheid and de Olmos in the 1980s. Its functional split from the amygdala came from Davis and Walker's startle studies, which showed phasic and sustained fear could be dissociated by CeA versus BNST lesions and by drugs ([Walker, Miles & Davis, 2009](https://pmc.ncbi.nlm.nih.gov/articles/PMC2783512)). Later human and primate work has softened this into a division of labour rather than a strict double dissociation ([Shackman & Fox, 2016](https://dx.doi.org/10.1523/JNEUROSCI.0982-16.2016)).

### Insular cortex

**Role.** The insula re-represents the physiological state of the body. Interoceptive signals arrive in the posterior insula and are integrated forward into the anterior insula, which Craig proposed as the basis of subjective feeling; dyspnea and "air hunger" activate it ([Craig, 2009](https://repositorio.unab.cl/server/api/core/bitstreams/9b68d4ee-84b7-43be-ac03-126e79567185/content)). With the dACC it forms the salience network. In anxiety it carries the interoceptive prediction error (Paulus & Stein 2006).

**Discovery.** Johann Christian Reil described the cortex hidden in the lateral sulcus (dated 1796 or 1809 in different sources), hence "island of Reil" ([Gu et al., 2013](https://discovery-pp.ucl.ac.uk/1396468/1/cne23368.pdf)). Penfield's intraoperative stimulation in the 1950s evoked visceral sensations from it. Craig's 2002 synthesis of the lamina I spinothalamocortical pathway made it the interoceptive cortex, and Critchley and colleagues (2004) showed that right anterior insula activity tracks heartbeat awareness.

### Anterior and mid-cingulate cortex (dACC/MCC)

**Role.** Dorsal ACC and dorsomedial PFC support threat appraisal and the expression of fear, while ventral/rostral ACC and vmPFC support regulation (Etkin, Egner & Kalisch, 2011). In PD, ACC and MCC show abnormal activation and reduced volume (Asami et al., 2008, cited in [Dresler et al., 2013](https://www.doi.org/10.1007/S00702-012-0811-1)).

**Discovery.** Broca grouped the cingulate gyrus into his "great limbic lobe" in 1878; Papez (1937) placed it in a circuit for emotion. Its modern division into dorsal "cognitive" and ventral "affective" parts came from neuroimaging in the 1990s and 2000s.

### Ventromedial prefrontal cortex (vmPFC)

**Role.** The vmPFC stores fear-extinction memory and inhibits amygdala output. Infralimbic neurons fire when rats recall extinction, and destroying ventral medial PFC blocks extinction recall ([Milad & Quirk, 2002](https://link.springer.com/article/10.1038/nature01138)). Under proximal threat its activity hands over to the PAG (Mobbs 2007). Weak vmPFC–amygdala coupling is a recurring finding across anxiety disorders.

**Discovery.** Phineas Gage's 1848 tamping-iron injury, reported by Harlow, gave the first hint that frontal damage alters emotion and conduct; Damasio and colleagues reconstructed the lesion as ventromedial in 1994. The extinction role came from rodent lesion work in the 1990s (Morgan, Romanski & LeDoux 1993; Quirk et al. 2000) and Milad and Quirk's 2002 recordings.

### Lateral prefrontal cortex (dlPFC / IFG)

**Role.** Effortful reappraisal and attentional control; in PD, the left inferior frontal gyrus shows enhanced conditioning responses that normalise after CBT ([Kircher et al., 2013](https://nbn-resolving.org/urn:nbn:de:bsz:14-qucosa-120091)). It is the main node of the executive (frontoparietal) network in section 4.

### Hippocampus

**Role.** Encodes the context of threat and safety and compares expected with actual events; Gray and McNaughton's behavioural inhibition system places the septo-hippocampal system at the centre of anxiety as a comparator that is dampened by anxiolytics ([Gray, Précis](https://www.doi.org/10.1017/S0140525X00013066)). Ventral hippocampal lesions reduce fear expression in rats. In PD it is linked to failure to discriminate safe from dangerous contexts, which drives agoraphobic generalisation.

**Discovery.** Giulio Cesare Aranzi named it after the seahorse in 1587. Papez included it in his emotion circuit in 1937, and Scoville and Milner's 1957 report of patient H.M. established its memory role. Gray's 1970 comparison of anxiolytic drugs with septal and hippocampal lesions began the anxiety theory, reaching its mature form in Gray and McNaughton (2000) ([Front. Behav. Neurosci. review, 2022](https://www.frontiersin.org/journals/behavioral-neuroscience/articles/10.3389/fnbeh.2022.877633/epub)).

### Hypothalamus (PVN, dorsomedial/perifornical area)

**Role.** The paraventricular nucleus drives the HPA axis through CRF; the dorsomedial-perifornical hypothalamus, rich in orexin neurons, mobilises arousal, cardiovascular and respiratory responses and is required for lactate-induced panic in rats (Johnson 2010). Notably, cortisol rises during clinical panic attacks are inconsistent, which suggests panic is mainly a sympathetic and respiratory event rather than an HPA one ([Gorman et al., 2000](https://psychiatryonline.org/doi/10.1176/foc.2.3.426)).

**Discovery.** Walter Hess's diencephalic stimulation in cats (Nobel Prize 1949) mapped autonomic "defence" zones; in 1943 Hess and Brügger turned a placid cat into a defensive one by stimulating the perifornical hypothalamus ([Bandler chapter](https://doi.org/10.1007%2F978-1-4615-3302-3_11)). Selye described the stress syndrome in 1936, and Vale isolated CRF in 1981. Shekhar's lab built the GABA-deficient DMH rat model of panic that led to the orexin finding.

### Periaqueductal gray (PAG)

**Role.** The final common path for defensive output. Its dorsolateral and lateral columns drive active defence (flight, tachycardia, hypertension), while the ventrolateral column drives passive coping, freezing and opioid analgesia ([Bandler et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC3288184/figure/F2)). Electrical stimulation of rodent dorsal PAG is a standard panic model ([Lim et al.](https://dergipark.org.tr/en/download/article-file/189234)), and serotonin from the dorsal raphe restrains it (Deakin–Graeff).

**Discovery.** Hunsperger reported in 1956 that PAG stimulation in freely moving cats evoked defence reactions, after Hess's hypothalamic work (Bandler chapter, above). In humans, midbrain stimulation including the PAG produced feelings of fright (Nashold, Wilson & Slaughter, 1969) ([Forcelli et al., 2017](https://www.frontiersin.org/journals/neuroscience/articles/10.3389/fnins.2017.00163/full)). Bandler, Carrive and Shipley mapped the longitudinal columns with excitatory amino-acid microinjections in the late 1980s and 1990s.

### Locus coeruleus (LC)

**Role.** The main source of forebrain noradrenaline. LC neurons fire with sensory stimulation and arousal ([Foote, Aston-Jones & Bloom, 1980](https://pmc.ncbi.nlm.nih.gov/articles/PMC349541)), and the noradrenergic surge produces vigilance, tremor and tachycardia. The α2 antagonist yohimbine provokes panic in PD patients ([Charney et al., 1984](https://acnp.org/g4/GN401000036/36R.html)).

**Discovery.** Vicq d'Azyr drew the pigmented spot in 1786, and the Wenzel brothers named the "loci caerulei" (blue spots) in 1811–1812 ([Aston-Jones & Waterhouse, 2016](https://pmc.ncbi.nlm.nih.gov/articles/PMC4969192); [Chandler et al., 2019](https://pmc.ncbi.nlm.nih.gov/articles/PMC6794927)). Its neurons were shown to contain monoamines only in 1964 ([Dahlström & Fuxe; review](https://pmc.ncbi.nlm.nih.gov/articles/PMC8615727)). Redmond's 1970s work in stump-tailed monkeys showed that LC stimulation produced fear-like behaviour and that lesions reduced it ([Redmond summary](https://baillement.com/dossier/locus.c_anxiety.html)).

### Dorsal raphe and the serotonin brake

**Role.** Distinct serotonergic subpopulations project topographically: some promote anxiety through amygdala and prefrontal targets, while ventrolateral dorsal raphe and vlPAG neurons inhibit dPAG-evoked panic, and chronic (not acute) antidepressants strengthen this panic-inhibiting effect ([Paul et al., 2014](https://pmc.ncbi.nlm.nih.gov/articles/PMC4170046)). This explains why SSRIs can transiently worsen anxiety but are panicolytic over weeks.

### Brainstem chemosensors and the nucleus of the solitary tract (NTS)

**Role.** Central chemoreceptors (retrotrapezoid nucleus, medullary raphe) detect CO2/pH, and the NTS receives vagal cardiorespiratory afferents and relays them to parabrachial nucleus, hypothalamus, amygdala and insula. This is the anatomical substrate for Klein's suffocation monitor and for the amygdala-independent route in Feinstein 2013.

Figure 1 maps these regions on a glass brain, as placed in the simulations.

&#91;image: Glass brain showing the twelve panic-circuit regions coloured by network\]

*Figure 1. The twelve regions as placed in the simulations (approximate MNI centroids; brainstem nuclei schematic).*

## 4. Large-scale networks: salience up, control down

At the network level, anxiety is best described as an over-engaged salience/threat system that is poorly coupled to the executive and default-mode systems that would normally contextualise and regulate it.

- **Triple-network model.** Menon (2011) proposed that aberrant salience mapping across three networks underlies cognitive and affective dysfunction across psychiatry, anxiety included ([Menon, 2011](https://pubmed.ncbi.nlm.nih.gov/21908230/)). The salience network (SN) is anchored in anterior insula and dorsal ACC and switches between the default mode network (DMN) and the frontoparietal executive network (FPN/CEN) ([Menon, 2020 update](https://pmc.ncbi.nlm.nih.gov/articles/PMC7491636); [Seeley et al., 2007](https://doi.org/10.1523/JNEUROSCI.5587-06.2007)).
- **Anxiety-specific pattern.** Sylvester et al. proposed that anxiety disorders and high trait anxiety show increased function of the cingulo-opercular and ventral attention networks and decreased function of the frontoparietal and default-mode networks ([Sylvester et al., 2012](https://peeref.com/zh/works/16127500)).
- **Meta-analytic evidence.** An activation-likelihood meta-analysis of resting-state studies (835 anxious individuals, 508 controls) found hypo-connectivity of the affective network with the executive control network and DMN ([Xu et al., 2019](https://scholars.mssm.edu/en/publications/anxious-brain-networks-a-coordinate-based-activation-likelihood-e-2/)).
- **Directed coupling.** Dynamic causal modelling in social anxiety shows disrupted amygdala–orbitofrontal effective connectivity ([Sladky et al., 2015](https://pmc.ncbi.nlm.nih.gov/articles/PMC4379995)), and people with high somatic anxiety show enhanced top-down effective connectivity within interoceptive and exteroceptive hierarchies ([Human Connectome Project DCM study, 2022](https://pmc.ncbi.nlm.nih.gov/articles/PMC9314421/)).
- **Brain-state dynamics.** Hidden Markov models applied to fMRI identify recurring activation states; in youths, time spent in specific states during emotional movies correlated with generalised and social anxiety ([JAMA Psychiatry, 2025](https://jamanetwork.com/journals/jamapsychiatry/fullarticle/2827795)), and resting emotional brain dynamics are well described as a discrete-time Markov process ([PMC9026845](https://pmc.ncbi.nlm.nih.gov/articles/PMC9026845)).

For modelling, this suggests three measurable targets: within-SN activation, SN–FPN and amygdala–vmPFC coupling, and the dwell time of a high-threat brain state. Section 7 predicts all three. Figure 2 shows the twelve-node circuit used in the simulations, coloured by network.

&#91;image: Directed, signed connectivity of the 12-node panic circuit model\]

*Figure 2. Model 2 connectivity: 47 literature-derived edges (red excitatory, blue inhibitory) arranged from interoceptive input to effectors, with the bodily feedback loop.*

## 5. How treatment changes these regions

Medication mostly turns down the gain of the threat detectors and effectors (amygdala, insula, PAG), while CBT and exposure mostly change how cortex reads and regulates them (IFG, ACC, vmPFC–amygdala coupling); the effects overlap more than the classic "bottom-up drug, top-down therapy" story allows.

Clinically, CBT is the psychotherapy with the strongest evidence for anxiety disorders, and drug, psychological or combined treatment are all recommended ([Bandelow et al., 2017](https://pubmed.ncbi.nlm.nih.gov/28867934/)). In a meta-analysis across PD, GAD and social anxiety, individual CBT/exposure had a pre–post effect size of 1.30 across 93 studies ([Bandelow et al., 2015](https://www.epistemonikos.org/ar/documents/88803e97b42a25b105f4e97a1162a207dc693e71)). Gorman's revised model already predicted the split: serotonergic drugs desensitise the fear network from the amygdala ([Gorman et al., 2000](https://pubmed.ncbi.nlm.nih.gov/10739407/)), while the original 1989 version placed CBT's action at the cortical level ([Gorman, Focus reprint](https://focus.psychiatryonline.org/doi/10.1176/foc.2.3.426)).

| Treatment | Main target | Imaging and circuit evidence | How it enters the simulations (section 7) |
| --- | --- | --- | --- |
| SSRIs (acute) | 5-HT reuptake | One 20 mg dose of citalopram reduced amygdala response to fearful faces 3 h later ([Murphy et al., 2009](https://www.psych.ox.ac.uk/publications/139605)) | Not modelled (acute effect small) |
| SSRIs (1–3 weeks) | Amygdala, hippocampus, mPFC, insula | Seven days of citalopram reduced amygdala, hippocampus and mPFC responses to masked threat ([Harmer et al., 2006](https://www.neuroscience.ox.ac.uk/publications/97910)); 7 days of escitalopram normalised amygdala hyperactivity in depressed patients before mood improved ([Godlewska et al., 2012](https://pmc.ncbi.nlm.nih.gov/articles/PMC3488813)); 21 days attenuated amygdala and insula activation ([Arce et al., 2008](https://typeset.io/pdf/escitalopram-effects-on-insula-and-amygdala-bold-activation-1gqox8ho09.pdf)) | Amygdala gain down 25%, insula gain down 15% |
| SSRIs (chronic) | Raphe → dPAG brake | Chronic, not acute, antidepressants potentiate serotonin's panic-inhibiting effect in the dPAG circuit ([Paul et al., 2014](https://pmc.ncbi.nlm.nih.gov/articles/PMC4170046)) | Raphe → PAG inhibition up 60% |
| Benzodiazepines | GABA-A, global | Lorazepam dose-dependently reduced bilateral amygdala and insula activation during emotion processing ([Paulus et al., 2005](https://vufind-test.katalog.k.utb.cz/SummonRecord/FETCH-LOGICAL-a413t-9005d02b63a6d2b84bac16754cb1a83ba66612ddddd69bdb27f1243552d0ef1a2)) | Gain down 30% in amygdala, BNST, PAG, insula |
| CBT with exposure | IFG, fear network, vmPFC | CBT reduced IFG and fear-network activation (amygdala, insula, ACC) in step with improvement ([Kircher et al., 2013](https://psychiatryonline.org/doi/10.1176/pn.47.21.psychnews_47_21_16-b)); a single exposure session normalised hyperactivation in amygdala, dmPFC and dlPFC ([Reinecke et al., 2018](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC6195621/)) | vmPFC → amygdala inhibition up 80%, insula → amygdala down 35%, dlPFC → vmPFC up 50% |
| Orexin-1 antagonists (experimental) | DMH/perifornical hypothalamus | Blocked lactate-induced panic responses in panic-prone rats ([Johnson et al., 2010](https://lup.lub.lu.se/record/1547781)) | Hypothalamus gain down (exploratory run) |

Two cautions. Most SSRI imaging work is in healthy volunteers or depression, so effects in PD are extrapolated. And a meta-analysis of 22 psychotherapy imaging studies (n = 352) gave only partial support to the dual-process model, concluding that it may be too simple ([Marwood et al., 2018](https://pmc.ncbi.nlm.nih.gov/articles/PMC6267850)). Mechanistically, exposure works as extinction learning: a new vmPFC-dependent safety memory that inhibits amygdala output rather than erasing the fear memory (Milad & Quirk 2002), which is why relapse after context change is common.

## 6. Mathematical models of anxiety and panic: the literature

Six families of models exist, and they work at different scales: symptom-level dynamical systems explain why attacks are sudden and self-terminating, Bayesian models explain why the body is misread, circuit and neural-mass models generate region-level activity, DCM fits directed coupling to fMRI, Markov models describe state switching, and bifurcation theory says when a transition is about to happen. Only the neural-mass and DCM families predict brain network activity directly, so the simulations in section 7 bridge the symptom-level model to them.

| Model family | Scale | What it predicts | Key example | Data it is fitted to |
| --- | --- | --- | --- | --- |
| Symptom-network ODEs | Minutes to months | Attack onset and termination, onset of PD, treatment response | [Robinaugh et al., 2024](https://dare.uva.nl/id/9c3e42ab-1620-4399-9d93-31eabbd1536f) | EMA, attack diaries |
| Bayesian / active inference | Seconds to minutes | Misperceived symptoms, hypervigilance, safety behaviour | [Maisto et al., 2021](https://bvbvf1.bib-bvb.de/vufind/PrimoRecord/cdi_proquest_miscellaneous_2537634003); [Browning et al., 2015](https://pmc.ncbi.nlm.nih.gov/articles/PMC4644067) | Choices, ratings, pupil, interoceptive tasks |
| Biophysical circuit models | Milliseconds | Plasticity during conditioning and extinction | [Li, Nair & Quirk, 2009](https://pmc.ncbi.nlm.nih.gov/articles/PMC2666411) | Unit recordings in rodents |
| Neural mass and whole-brain models | 10 ms to minutes | Regional activity, simulated BOLD, functional connectivity | Wilson–Cowan; [neurolib](https://www.biorxiv.org/content/10.1101/2021.02.18.431886.full.pdf) | fMRI, EEG, DTI |
| Dynamic causal modelling (DCM) | Seconds | Directed (effective) connectivity | [Sladky et al., 2015](https://pmc.ncbi.nlm.nih.gov/articles/PMC4379995) | Task or resting fMRI |
| Markov chains and HMMs | Seconds to weeks | State occupancy, dwell time, transition risk | [JAMA Psychiatry HMM, 2025](https://jamanetwork.com/journals/jamapsychiatry/fullarticle/2827795); [Aarts et al., 2025](https://www.frontiersin.org/journals/psychiatry/articles/10.3389/fpsyt.2024.1501911/epub) | fMRI states, EMA |
| Bifurcation and early warning | Days to months | Approaching tipping points | [Schreuder et al., 2020](https://pmc.ncbi.nlm.nih.gov/articles/PMC7557008); [Helmich et al., 2021](https://core.ac.uk/download/518773809.pdf) | Dense time series |

### 6.1 A formal network theory of panic disorder (Robinaugh et al., 2024)

The most complete formal model of PD translates cognitive-behavioural theory into differential equations and shows that it reproduces core PD phenomena ([Robinaugh et al., 2024](https://research.wur.nl/en/publications/advancing-the-network-theory-of-mental-disorders-a-computational-/)); it is implemented as the R package `simPanic` ([PanicModel](https://ykunisato.r-universe.dev/PanicModel/doc/manual.html)). Its fast variables, taken from the authors' published code, are arousal A, perceived threat T, homeostatic feedback H and escape E:

```latex
\frac{dA}{dt} = r_A\,\big[(s\,T + N - H) - A\big], \qquad \frac{dT}{dt} = r_T\,\big[\sigma\big(k_T(S)\,(A - s_E E - h_T(S))\big) - T\big]
```

```latex
\frac{dH}{dt} = r_H\,\big[\sigma\big(k_H (A - h_H)\big) - 0.5\,H\big], \qquad \frac{dE}{dt} = r_E\,\big[\sigma\big(k_E (T - X - h_E)\big) - E\big]
```

Here σ is the logistic function and N is autocorrelated noise. The arousal schema S (the learned belief that arousal is dangerous) sets the steepness k\_T = 20 − 10·0.1^S and threshold h\_T = 0.25^S of the arousal-to-threat link, so a high S makes small arousal fluctuations tip into threat. S, the escape schema X and avoidance V change only once a day, after episodes of fear: escape during an attack strengthens S, while attacks ridden out without escape weaken it, which is the model's account of exposure.

### 6.2 Bayesian and active-inference models

Maisto et al. formalise symptom perception as active inference, combining prior beliefs with somatic input, choosing whether to attend to bodily channels and whether to take medicine; mis-set priors and precision produce misperception and hypervigilance ([Maisto et al., 2021, Psychological Review 128(4):690–710](https://bvbvf1.bib-bvb.de/vufind/PrimoRecord/cdi_proquest_miscellaneous_2537634003)). Paulus and colleagues describe two interoceptive failure modes: noisy, amplified self-referential predictions, and rigid models that fail to update in a new context ([Paulus, Feinstein & Khalsa, 2019](https://pmc.ncbi.nlm.nih.gov/articles/PMC7280559)). Browning et al. showed that high-trait-anxious people adjust their learning rate less between stable and volatile aversive environments, with a blunted pupil response to volatility that points to noradrenergic involvement ([Browning et al., 2015](https://www.omicsdi.org/dataset/biostudies-literature/S-EPMC4644067)).

### 6.3 Circuit and neural-mass models

At the microcircuit level, a conductance-based lateral amygdala model reproduced conditioning and extinction; extinction both depressed conditioned synapses and potentiated local interneurons ([Li, Nair & Quirk, 2009](https://omicsdi.org/dataset/biostudies-literature/S-EPMC2666411)). Later versions scaled to 800 principal neurons and 200 interneurons with dopaminergic and noradrenergic inputs ([Kim et al., 2015](https://pmc.ncbi.nlm.nih.gov/articles/PMC4600426)). At the macro level, whole-brain neural-mass models couple regional E–I populations through the structural connectome and generate BOLD signals that can be fitted to empirical data ([neurolib](https://www.biorxiv.org/content/10.1101/2021.02.18.431886.full.pdf); [review](https://pmc.ncbi.nlm.nih.gov/articles/PMC9180729)). None has yet been fitted to PD cohorts; that is the main gap, and section 7 builds an unfitted prototype for it. Data-driven connectome-based predictive modelling can already predict trait anxiety from resting connectivity, mainly through limbic and prefrontal edges, and generalised to an independent sample of 501 ([CPM study, 2021](https://pubmed.ncbi.nlm.nih.gov/33511990/)).

### 6.4 Effective connectivity (DCM)

DCM fits a bilinear neural state equation plus a haemodynamic forward model to fMRI, giving directed connection strengths. In anxiety it has shown disrupted amygdala–orbitofrontal coupling in social anxiety ([Sladky et al., 2015](https://pmc.ncbi.nlm.nih.gov/articles/PMC4379995)), weaker reciprocal IFG–vmPFC excitation in a fully connected IFG–vmPFC–amygdala model in 57 subjects ([stochastic DCM study](https://pmc.ncbi.nlm.nih.gov/articles/PMC6601720)), and enhanced top-down coupling in sensory hierarchies with high somatic anxiety ([2022](https://pmc.ncbi.nlm.nih.gov/articles/PMC9314421/)).

### 6.5 Markov chains and hidden Markov models

A Markov chain treats the clinical course as jumps between discrete states (calm, anticipatory anxiety, attack, avoidance) with a transition matrix P; the stationary distribution gives time in each state and mean first-passage times give expected time to the next attack. Hidden Markov models infer such states from noisy observations: fMRI brain states ([hidden semi-Markov models, tested on an anxiety-inducing task](https://pmc.ncbi.nlm.nih.gov/articles/PMC6504179)) or EMA symptom states ([Aarts et al., 2025](https://frontiersin.org/journals/psychiatry/articles/10.3389/fpsyt.2024.1501911/pdf)). EMA in individual PD patients before and after CBT already shows how symptom dynamics change with treatment ([Robinaugh et al., 2020](https://pmc.ncbi.nlm.nih.gov/articles/PMC7047468)).

### 6.6 Bistability, tipping points and early warnings

If panic is a switch between two attractors, then near the switch the calm state recovers more slowly from perturbations (critical slowing down), raising variance and autocorrelation. Rising autocorrelation in momentary affect has been tested as an early warning of symptom shifts ([Schreuder et al., 2020](https://pmc.ncbi.nlm.nih.gov/articles/PMC7557008)), but a recent critique argues there is so far little support for using such signals clinically and calls for prospective, real-time tests ([Tilburg perspective](https://research.tilburguniversity.edu/en/publications/slow-down-and-be-critical-before-using-early-warning-signals-in-p/)). Cusp-catastrophe models of anxiety and performance (Hardy & Parfitt, 1991) are an older version of the same idea.

## 7. Simulations: predicting panic-circuit activity

Four linked models were built and run for this report. Model 1 reproduces the published panic-disorder model and shows panic is a bistable switch; Model 2 turns the circuit of section 3 into a 12-region neural-mass model that predicts regional activity, simulated BOLD and connectivity; Model 3 compresses both into Markov chains and brain-state HMMs; Model 4 asks what can be forecast. The headline predictions: PD should be about 3 times more CO2-sensitive than health (ED50 0.16 vs 0.50, arbitrary units), insula–amygdala resting connectivity should be about 4 times higher (r 0.29 vs 0.07) and fall with SSRI or CBT, and attacks should be forecastable only when a slow parameter is drifting toward a tipping point or the trigger is measured.

The Python code that produces every number and figure in this section is delivered with the report (`run_all.py`, about 15 minutes on two cores).

### 7.1 Model 1: panic as a bistable switch (port of Robinaugh et al., 2024)

The R model was ported line by line to Python/numba with the authors' default parameters and treatment protocol (section 6.1). Three results:

- **A tipping point in the arousal schema.** With escape and noise switched off, the fast arousal–threat system has a second, "panic" attractor only when the arousal schema exceeds S ≈ 0.21 (a saddle-node bifurcation). Inside a feared situation (context C = 1) the threshold separating calm from panic drops further. The same arousal pulse that decays at S = 0.1 ignites a 10-minute attack at S = 0.8, which the slow homeostatic variable H then terminates.
- **Escape makes the disorder escalate.** In 60 virtual patients starting at S ≈ 0.8 and left untreated, attacks rose from 2.3 to 15.5 per week over 7 weeks as S climbed to 1.0: each escape during an attack strengthens the belief that arousal is dangerous.
- **CBT drives the schema below the tipping point.** The 5-week package lowered median S from 0.80 to 0.15. Attacks rose transiently in weeks 5–6 because interoceptive exposure deliberately provokes them; the only attacks in week 7 were those provoked by the final scheduled exposure session at its start, and no attacks occurred in the following 6 days (Model 3A).

&#91;image: Model 1 provoked attack at high vs low arousal schema, and quasi-potential\]

*Figure 3. A biological challenge at minute 10 ignites an attack only when the arousal schema is high; the quasi-potential shows the panic well opening as S rises.*

&#91;image: Model 1 bifurcation diagram and phase plane\]

*Figure 4. Fixed points of the fast subsystem against the arousal schema (left) and an attack trajectory on the phase plane (right).*

&#91;image: Model 1 virtual CBT trial: weekly attacks and arousal schema\]

*Figure 5. Virtual trial, 60 patients per arm: weekly attacks, arousal schema and final-week outcome.*

### 7.2 Model 2: a 12-region circuit model that predicts network activity

Each region is a firing-rate population with slow adaptation, coupled through 47 signed edges taken from the literature (Figure 2), with a bodily-arousal variable that feeds back to the NTS and a CO2/lactate input:

```latex
\tau_i \dot{x}_i = -x_i + F\!\Big(g_i\big[\textstyle\sum_j W_{ij}x_j + w^{B}_i B + w^{C}_i c(t) + I_i - \gamma_i a_i\big]\Big) + \sigma\,\xi_i(t), \qquad \tau_a \dot{a}_i = x_i - a_i
```

```latex
\tau_B \dot{B} = -B + \textstyle\sum_j b_j x_j + b_C\,c(t), \qquad F(u) = \big[1 + e^{-\beta(u-\theta)}\big]^{-1}
```

Simulated BOLD comes from the Balloon–Windkessel haemodynamic model (Friston et al., 2000; Stephan et al., 2007). The PD phenotype changes five things moderately rather than breaking one region: interoceptive gain (NTS→insula ×1.35, insula gain ×1.15), insula→amygdala ×1.3, CO2 chemosensitivity ×1.5, vmPFC→amygdala inhibition ×0.6, raphe→PAG inhibition ×0.6, plus slightly raised PAG excitability. Treatments are applied exactly as in the section 5 table. Virtual subjects differ by log-normal jitter (SD 0.15) on every edge.

**Predictions.**

- **The circuit ignites in a fixed order.** After a challenge, activity spreads NTS → insula → dACC and amygdala → LC, hypothalamus and PAG, and bodily arousal follows within seconds. At one dose (0.25) and identical noise, the PD circuit produced a 70-second attack, the SSRI circuit a shorter one, and the healthy, CBT and benzodiazepine circuits absorbed it.
- **CO2 hypersensitivity and partial reversal.** The dose giving 50% attacks (ED50) was 0.50 in healthy circuits, 0.16 in PD, 0.24 with SSRI, and 0.30 with CBT or benzodiazepine: treatment roughly halves the gap but does not close it.
- **Amygdala responses should be all-or-none.** Healthy circuits respond to a sub-threshold challenge in NTS (+0.45% BOLD) and insula (+0.28%) with essentially no amygdala or PAG response. Once the loop ignites, amygdala, dACC and LC jump by about 3%. Averages across subjects therefore track the proportion who panicked (PD 100%, SSRI 100%, benzodiazepine 67%, CBT 60%, healthy 0%), and trial-wise amygdala responses in CO2 studies should be bimodal rather than graded.
- **A resting-state signature.** In 15-minute simulated rest, insula–amygdala correlation rose from r = 0.07 (healthy) to 0.29 (PD) and fell to 0.14 (SSRI), 0.10 (CBT) and 0.08 (benzodiazepine); insula–dACC rose from 0.10 to 0.24. Amygdala–vmPFC correlation barely changed (0.065 vs 0.049) even though the inhibitory edge was 40% weaker: functional connectivity is blind to directed inhibition, so this edge must be tested with DCM. Reducing hypothalamic gain alone (an orexin-antagonist proxy) left the CO2 threshold unchanged (0.19 in both), because the amygdala→PAG and NTS→LC routes bypass the hypothalamus in this circuit.

&#91;image: Model 2 CO2 challenge: region by time activity and bodily arousal\]

*Figure 6. Same challenge, same noise: region-by-time activity for three conditions (top) and bodily arousal for all five (bottom).*

&#91;image: Model 2 dose-response curves and ED50 by condition\]

*Figure 7. Probability of an attack against challenge dose, 60 virtual subjects per condition, with logistic fits.*

&#91;image: Model 2 predicted BOLD response map\]

*Figure 8. Predicted BOLD response by region and condition (left) and the PD-minus-healthy map on a glass brain (right).*

&#91;image: Model 2 predicted resting-state functional connectivity\]

*Figure 9. Predicted resting functional connectivity in health, and its change with PD, CBT and SSRI.*

### 7.3 Model 3: Markov chains and brain-state HMMs

**Clinical chain.** Coarse-graining Model 1 into 5-minute states gives a 4-state chain that reproduces the continuous model's attack rates almost exactly (2.41 predicted vs 2.40 observed attacks per week before treatment; 15.29 vs 15.28 on the waitlist). Before treatment, the chance of moving from calm to anxious in 5 minutes is 0.0019 and from anxious to panic 0.33; by week 7 on the waitlist these are 0.0107 and 0.48, cutting the expected time from calm to the next attack from 70 to 11 hours. Once in panic the chance of staying there is unchanged (0.70), so the disorder worsens by making attacks easier to enter, not longer. After CBT no attacks occurred in 5,760 patient-hours.

&#91;image: Model 3A clinical Markov chain transition matrices and summary statistics\]

*Figure 10. Transition matrices before treatment, on the waitlist and after CBT, with stationary distributions, first-passage times and a check against the continuous model.*

**Brain-state HMM.** A 4-state Gaussian HMM fitted to 60-minute simulated BOLD sessions (4 conditions × 8 subjects, everyday perturbations about every 90 s) recovered: S1 baseline; S2 an "interoceptive alert" state (NTS +0.22 SD, insula +0.07, vmPFC −0.13, hippocampus −0.08); S3 a limbic-led panic state with everything about 3 SD up except vmPFC (+1.1); and S4 a whole-network panic state in which vmPFC and hippocampus are also recruited. Together S3/S4 caught every attack second, with 85% precision. Time in the panic states was 18.4% (PD), 6.2% (SSRI), 3.0% (CBT) and 0.9% (healthy); a visit to S4 lasted 137 s in PD, 69 s with SSRI and 20 s with CBT; time in the alert state was 20% in PD vs 10% in health.

&#91;image: Model 3B brain-state HMM: state profiles, decoded sequence, occupancy and dwell\]

*Figure 11. HMM brain states inferred from simulated BOLD: state profiles, one decoded PD session, occupancy, dwell time and agreement with ground-truth attacks.*

### 7.4 Model 4: early warnings and forecasting

**Early warnings near a tipping point.** When the NTS→insula gain drifted slowly upward, the first spontaneous attack came at a mean gain of ×2.75 (18 runs with a full 20-minute pre-attack window). The rising trend in insula variance separated pre-attack windows from matched no-drift runs perfectly (AUC 1.00 for neural and BOLD signals; amygdala 0.96), but lag-1 autocorrelation, the more specific marker of critical slowing, was weak (AUC 0.54–0.68). Part of the variance rise reflects the drifting gain amplifying noise directly, so this is an optimistic case.

&#91;image: Model 4A early-warning signals before a panic tipping point\]

*Figure 12. Slow drift in interoceptive gain ending in spontaneous panic, with rolling variance and autocorrelation of insula signals and their discriminative power.*

**Forecasting activity and attacks.** A vector-autoregressive model predicted held-out BOLD 1 s ahead with R² ≥ 0.95 in every region and about 0.77–0.83 at 10 s for insula, amygdala, dACC, LC and NTS, but no better than assuming nothing changes: linear models cannot anticipate the switch. Attack prediction split three ways: attacks approached by slow drift were fully predictable (AUC 1.00); attacks triggered by a measured perturbation were predicted by its size (AUC 0.80), with ambulatory thresholds matching the lab dose–response; and attacks triggered by random perturbations could not be predicted from the preceding network state (AUC 0.47). Predicting panic-circuit activity in daily life will therefore need measured interoceptive inputs (breathing, CO2, heart rate) and slowly changing control parameters, not just brain snapshots.

&#91;image: Model 4B forecasting of BOLD and of attacks\]

*Figure 13. Forecasting held-out BOLD (left), which attacks can be predicted (middle), and ambulatory attack probability by perturbation size (right).*

## 8. Limitations and a research agenda

The simulations are hypothesis generators: Model 1 is the published model run as released, but Model 2's connectivity is a hand-built synthesis in arbitrary units, so its numbers are predictions to test, not estimates.

**Main limitations**

- **Model 2 is not fitted to data.** Edge signs come from tract-tracing and lesion work; magnitudes were set so that healthy circuits absorb a moderate challenge and PD circuits do not. The next step is to fit it with DCM or whole-brain inversion to CO2- or lactate-challenge fMRI in PD.
- **Coarse anatomy.** BLA and CeA are lumped, PAG columns are lumped, and there is no laterality or thalamus. Splitting dlPAG/vlPAG and BLA/CeA/ITC is the most important refinement for panic versus anticipatory anxiety.
- **No explicit respiration.** CO2, pH, hyperventilation and hypocapnia are folded into one challenge input and one body variable. Coupling a respiratory chemoreflex model would let the model predict end-tidal CO2, a measured PD marker.
- **Time compression.** Everyday perturbations in the ambulatory runs occur about once a minute so that attacks appear within an hour of simulation; real attack rates are days apart (Model 1 handles that timescale).
- **The two levels are not yet joined.** Model 1 has psychological variables and Model 2 has regions. A joint model would map arousal onto NTS/LC/body, perceived threat onto aINS/AMY, and the arousal schema onto the insula→amygdala gain, then fit both to EMA plus physiology.
- **Clinical early warnings are unproven.** The early-warning result (section 7.4) is clean in simulation; the clinical literature urges caution until prospective tests succeed.

**Falsifiable predictions from this report**

| Prediction | Model | How to test |
| --- | --- | --- |
| PD shows a leftward-shifted, steeper CO2 dose–response; SSRI, CBT and benzodiazepines move it right but not back to healthy | 2 | Graded CO2 challenges (e.g. 7.5%–35%) before and after treatment |
| Insula–amygdala and insula–dACC resting FC are raised in PD and fall with SSRI or CBT | 2 | Resting fMRI in medication-free PD, pre/post treatment |
| Amygdala–vmPFC FC barely changes, while DCM-estimated vmPFC→amygdala inhibition is weaker in PD and strengthened by CBT | 2 | Compare FC with spectral DCM on the same data |
| A treatable control parameter (arousal schema / interoceptive gain) has a tipping point below which attacks stop | 1, 2 | Track anxiety sensitivity and attack frequency weekly during CBT |
| Variance and autocorrelation of insula signals (or heart rate) rise in the minutes to days before attacks | 4 | Wearable heart-rate/breathing + EMA, prospective prediction |
| Treatment shortens the dwell time of a high-threat brain state and lowers escalation probabilities | 3 | HMM on long resting or naturalistic fMRI before/after treatment |

## 9. Reading list

Read in this order: one or two items from each group gets you from the clinical syndrome to a model you can fit.

**1. Start here: the syndrome and its circuit**

- Gorman et al. (2000), *Neuroanatomical hypothesis of panic disorder, revised*. The organising framework every later paper tests.
- Sobanski & Wagner (2017) and Kyriakoulis et al. (2025). Systematic reviews of PD neuroimaging; what replicated and what did not.
- Kessler et al. (2006). The epidemiological baseline: panic attacks versus disorder.
- Davis, Walker, Miles & Grillon (2010). Phasic fear (CeA) versus sustained anxiety (BNST); essential for separating attacks from anticipatory anxiety.

**2. Interoception, chemosensation and the body**

- Klein (1993). The suffocation false-alarm theory; still the best account of CO2 and lactate sensitivity.
- Ziemann et al. (2009) and Taugher et al. (2014). ASIC1a acid sensing in amygdala and BNST.
- Feinstein et al. (2013) and Khalsa et al. (2016). Panic without an amygdala; the interoceptive route.
- Craig (2009). The insula as interoceptive cortex.
- Paulus & Stein (2006); Paulus, Feinstein & Khalsa (2019). Interoceptive prediction error and active inference.

**3. Defence circuits and neuromodulators**

- Mobbs et al. (2007). The vmPFC-to-PAG shift with threat imminence.
- Paul et al. (2014). The Deakin–Graeff serotonergic panic-inhibition system.
- Johnson et al. (2010). Orexin and the hypothalamic panic generator.
- Milad & Quirk (2002). Extinction memory in infralimbic cortex: the neural basis of exposure therapy.
- Gray & McNaughton (2000). The septo-hippocampal behavioural inhibition system.

**4. Treatment neuroscience**

- Harmer et al. (2006); Godlewska et al. (2012). Early SSRI effects on amygdala reactivity.
- Paulus et al. (2005). Benzodiazepine dose–response in amygdala and insula.
- Kircher et al. (2013); Lueken et al. (2013); Reinecke et al. (2018). What CBT and exposure change in PD.
- Marwood et al. (2018). Meta-analysis that tempers the simple top-down/bottom-up story.

**5. Networks**

- Menon (2011). The triple-network model.
- Sylvester et al. (2012). The anxiety-specific network pattern.
- Xu et al. (2019). Resting-state meta-analysis in anxiety.

**6. Mathematical and computational models**

- Robinaugh et al. (2024), with the `PanicModel` code. The model to build on; Model 1 here is a port of it.
- Maisto et al. (2021). Active inference model of panic symptom perception.
- Browning et al. (2015). Bayesian learning-rate adaptation and anxiety.
- Li, Nair & Quirk (2009). Biophysical amygdala fear and extinction model.
- Friston, Harrison & Penny (2003) for DCM; Friston et al. (2000) and Stephan et al. (2007) for the haemodynamic model.
- Vidaurre, Smith & Woolrich (2017). HMM brain-state dynamics.
- Scheffer et al. (2009); Helmich et al. (2021); and the Tilburg critique of early-warning signals in psychopathology.
- Wilson & Cowan (1972); Cakan et al., *neurolib*. Neural-mass foundations and a Python toolbox.

**7. History**

- Klüver & Bucy (1939); Weiskrantz (1956). Amygdala lesions and fear.
- Pabba (2013). Burdach to the modern amygdaloid complex.
- Aston-Jones & Waterhouse (2016). Two centuries of locus coeruleus research.
- Pitts & McClure (1967). The lactate study that started laboratory panic research.

## 10. References

Alphabetical. DOI links resolve to the publisher; PMC links are open access.

1. Aarts E, Montagne B, van der Meer TJ, Hagenaars MA (2025). Capturing crisis dynamics: a novel personalized approach using multilevel hidden Markov modeling. *Front Psychiatry* 15:1501911. [doi:10.3389/fpsyt.2024.1501911](https://doi.org/10.3389/fpsyt.2024.1501911)
2. American Psychiatric Association (2013; text revision 2022). *Diagnostic and Statistical Manual of Mental Disorders*, 5th ed. Washington, DC: APA.
3. Aston-Jones G, Waterhouse B (2016). Locus coeruleus: from global projection system to adaptive regulation of behavior. *Brain Res* 1645:75–78. [PMC4969192](https://pmc.ncbi.nlm.nih.gov/articles/PMC4969192)
4. Bandelow B, Reitt M, Röver C, Michaelis S, Görlich Y, Wedekind D (2015). Efficacy of treatments for anxiety disorders: a meta-analysis. *Int Clin Psychopharmacol* 30(4):183–192. [doi:10.1097/YIC.0000000000000078](https://doi.org/10.1097/YIC.0000000000000078)
5. Bandelow B, Michaelis S, Wedekind D (2017). Treatment of anxiety disorders. *Dialogues Clin Neurosci* 19(2):93–107. [doi:10.31887/DCNS.2017.19.2/bbandelow](https://doi.org/10.31887/DCNS.2017.19.2/bbandelow)
6. Bandler R, et al. (1991). Columnar organization in the midbrain periaqueductal gray. In Depaulis A, Bandler R (eds), *The Midbrain Periaqueductal Gray Matter*. Springer. [doi:10.1007/978-1-4615-3302-3\_11](https://doi.org/10.1007/978-1-4615-3302-3_11)
7. Browning M, Behrens TE, Jocham G, O'Reilly JX, Bishop SJ (2015). Anxious individuals have difficulty learning the causal statistics of aversive environments. *Nat Neurosci* 18(4):590–596. [doi:10.1038/nn.3961](https://doi.org/10.1038/nn.3961)
8. Cakan C, Jajcay N, Obermayer K (2021 preprint). neurolib: a simulation framework for whole-brain neural mass modeling. [bioRxiv](https://www.biorxiv.org/content/10.1101/2021.02.18.431886.full.pdf)
9. Chandler DJ, Jensen P, McCall JG, Pickering AE, Schwarz LA, Totah NK (2019). Redefining noradrenergic neuromodulation of behavior: impacts of a modular locus coeruleus architecture. *J Neurosci* 39(42):8239–8249. [PMC6794927](https://pmc.ncbi.nlm.nih.gov/articles/PMC6794927)
10. Charney DS, Heninger GR, Breier A (1984). Noradrenergic function in panic anxiety: effects of yohimbine in healthy subjects and patients with agoraphobia and panic disorder. *Arch Gen Psychiatry* 41:751–763.
11. Clark DM (1986). A cognitive approach to panic. *Behav Res Ther* 24(4):461–470. [doi:10.1016/0005-7967(86)90011-2](<https://doi.org/10.1016/0005-7967(86)90011-2>)
12. Craig AD (2002). How do you feel? Interoception: the sense of the physiological condition of the body. *Nat Rev Neurosci* 3:655–666. [doi:10.1038/nrn894](https://doi.org/10.1038/nrn894)
13. Craig AD (2009). How do you feel — now? The anterior insula and human awareness. *Nat Rev Neurosci* 10:59–70. [doi:10.1038/nrn2555](https://doi.org/10.1038/nrn2555)
14. Critchley HD, Wiens S, Rotshtein P, Öhman A, Dolan RJ (2004). Neural systems supporting interoceptive awareness. *Nat Neurosci* 7:189–195. [doi:10.1038/nn1176](https://doi.org/10.1038/nn1176)
15. Davis M, Walker DL, Miles L, Grillon C (2010). Phasic vs sustained fear in rats and humans: role of the extended amygdala in fear vs anxiety. *Neuropsychopharmacology* 35:105–135. [doi:10.1038/npp.2009.109](https://doi.org/10.1038/npp.2009.109)
16. Deakin JFW, Graeff FG (1991). 5-HT and mechanisms of defence. *J Psychopharmacol* 5(4):305–315. [doi:10.1177/026988119100500414](https://doi.org/10.1177/026988119100500414)
17. Dresler T, Guhn A, Tupak SV, et al. (2013). Revise the revised? New dimensions of the neuroanatomical hypothesis of panic disorder. *J Neural Transm* 120:3–29. [doi:10.1007/s00702-012-0811-1](https://doi.org/10.1007/s00702-012-0811-1)
18. Etkin A, Egner T, Kalisch R (2011). Emotional processing in anterior cingulate and medial prefrontal cortex. *Trends Cogn Sci* 15(2):85–93. [doi:10.1016/j.tics.2010.11.004](https://doi.org/10.1016/j.tics.2010.11.004)
19. Feinstein JS, Buzza C, Hurlemann R, et al. (2013). Fear and panic in humans with bilateral amygdala damage. *Nat Neurosci* 16:270–272. [doi:10.1038/nn.3323](https://doi.org/10.1038/nn.3323)
20. Foote SL, Aston-Jones G, Bloom FE (1980). Impulse activity of locus coeruleus neurons in awake rats and monkeys is a function of sensory stimulation and arousal. *PNAS* 77(5):3033–3037. [PMC349541](https://pmc.ncbi.nlm.nih.gov/articles/PMC349541)
21. Forcelli PA, Waguespack HF, Malkova L (2017). Defensive vocalizations and motor asymmetry triggered by disinhibition of the periaqueductal gray in non-human primates. *Front Neurosci* 11:163. [doi:10.3389/fnins.2017.00163](https://doi.org/10.3389/fnins.2017.00163)
22. Friston KJ, Mechelli A, Turner R, Price CJ (2000). Nonlinear responses in fMRI: the Balloon model, Volterra kernels, and other hemodynamics. *NeuroImage* 12:466–477. [doi:10.1006/nimg.2000.0630](https://doi.org/10.1006/nimg.2000.0630)
23. Friston KJ, Harrison L, Penny W (2003). Dynamic causal modelling. *NeuroImage* 19:1273–1302. [doi:10.1016/S1053-8119(03)00202-7](<https://doi.org/10.1016/S1053-8119(03)00202-7>)
24. Godlewska BR, Norbury R, Selvaraj S, Cowen PJ, Harmer CJ (2012). Short-term SSRI treatment normalises amygdala hyperactivity in depressed patients. *Psychol Med* 42:2609–2617. [doi:10.1017/S0033291712000591](https://doi.org/10.1017/S0033291712000591)
25. Gorman JM, Liebowitz MR, Fyer AJ, Stein J (1989). A neuroanatomical hypothesis for panic disorder. *Am J Psychiatry* 146:148–161. [doi:10.1176/ajp.146.2.148](https://doi.org/10.1176/ajp.146.2.148)
26. Gorman JM, Kent JM, Sullivan GM, Coplan JD (2000). Neuroanatomical hypothesis of panic disorder, revised. *Am J Psychiatry* 157:493–505. [doi:10.1176/appi.ajp.157.4.493](https://doi.org/10.1176/appi.ajp.157.4.493)
27. Graeff FG (2011). Defense-related emotions in humans. *Psychol Neurosci* 4(2). [doi:10.3922/j.psns.2011.2.003](https://www.redalyc.org/pdf/2070/207021112012.pdf)
28. Gray JA (1982). Précis of *The neuropsychology of anxiety*. *Behav Brain Sci* 5:469–484. [doi:10.1017/S0140525X00013066](https://doi.org/10.1017/S0140525X00013066)
29. Gray JA, McNaughton N (2000). *The Neuropsychology of Anxiety*, 2nd ed. Oxford University Press.
30. Gu X, Hof PR, Friston KJ, Fan J (2013). Anterior insular cortex and emotional awareness. *J Comp Neurol* 521:3371–3388. [doi:10.1002/cne.23368](https://doi.org/10.1002/cne.23368)
31. Hardy L, Parfitt G (1991). A catastrophe model of anxiety and performance. *Br J Psychol* 82:163–178. [doi:10.1111/j.2044-8295.1991.tb02391.x](https://doi.org/10.1111/j.2044-8295.1991.tb02391.x)
32. Harmer CJ, Mackay CE, Reid CB, Cowen PJ, Goodwin GM (2006). Antidepressant drug treatment modifies the neural processing of nonconscious threat cues. *Biol Psychiatry* 59:816–820. [doi:10.1016/j.biopsych.2005.10.015](https://doi.org/10.1016/j.biopsych.2005.10.015)
33. Harrison OK, Köchli L, Marino S, et al. (2021). Interoception of breathing and its relationship with anxiety. *Neuron* 109:4080–4093. [PMC8691949](https://pmc.ncbi.nlm.nih.gov/articles/PMC8691949)
34. Helmich MA, Olthof M, Oldehinkel AJ, Wichers M, Bringmann LF, Smit AC (2021). Early warning signals and critical transitions in psychopathology: challenges and recommendations. *Curr Opin Psychol* 41:51–58. [open copy](https://core.ac.uk/download/518773809.pdf)
35. Johnson PL, Truitt W, Fitz SD, et al. (2010). A key role for orexin in panic anxiety. *Nat Med* 16:111–115. [doi:10.1038/nm.2075](https://doi.org/10.1038/nm.2075)
36. Kessler RC, Chiu WT, Jin R, Ruscio AM, Shear K, Walters EE (2006). The epidemiology of panic attacks, panic disorder, and agoraphobia in the National Comorbidity Survey Replication. *Arch Gen Psychiatry* 63:415–424. [doi:10.1001/archpsyc.63.4.415](https://doi.org/10.1001/archpsyc.63.4.415)
37. Khalsa SS, Feinstein JS, Li W, Feusner JD, Adolphs R, Hurlemann R (2016). Panic anxiety in humans with bilateral amygdala lesions: pharmacological induction via cardiorespiratory interoceptive pathways. *J Neurosci* 36:3559–3566. [doi:10.1523/JNEUROSCI.4109-15.2016](https://doi.org/10.1523/JNEUROSCI.4109-15.2016)
38. Kim D, Samarth P, Feng F, Paré D, Nair SS (2015). Synaptic competition in the lateral amygdala and the stimulus specificity of conditioned fear: a biophysical modeling study. *Brain Struct Funct*. [PMC4600426](https://pmc.ncbi.nlm.nih.gov/articles/PMC4600426)
39. Kircher T, Arolt V, Jansen A, et al. (2013). Effect of cognitive-behavioral therapy on neural correlates of fear conditioning in panic disorder. *Biol Psychiatry* 73:93–101. [doi:10.1016/j.biopsych.2012.07.026](https://doi.org/10.1016/j.biopsych.2012.07.026)
40. Klein DF (1993). False suffocation alarms, spontaneous panics, and related conditions: an integrative hypothesis. *Arch Gen Psychiatry* 50:306–317. [doi:10.1001/archpsyc.1993.01820160076009](https://doi.org/10.1001/archpsyc.1993.01820160076009)
41. Klüver H, Bucy PC (1939). Preliminary analysis of functions of the temporal lobes in monkeys. *Arch Neurol Psychiatry* 42:979–1000. [doi:10.1001/archneurpsyc.1939.02270240017001](https://doi.org/10.1001/archneurpsyc.1939.02270240017001)
42. Kyriakoulis P, Wijaya C, Quagliato L, Freire RC, Nardi AE (2025). Neurocircuitry and neuroanatomy in panic disorder: a systematic review. *Alpha Psychiatry*. [doi:10.31083/AP38756](https://doi.org/10.31083/AP38756)
43. Li G, Nair SS, Quirk GJ (2009). A biologically realistic network model of acquisition and extinction of conditioned fear associations in lateral amygdala neurons. *J Neurophysiol* 101:1629–1646. [doi:10.1152/jn.90765.2008](https://doi.org/10.1152/jn.90765.2008)
44. Lueken U, Straube B, Konrad C, et al. (2013). Neural substrates of treatment response to cognitive-behavioral therapy in panic disorder with agoraphobia. *Am J Psychiatry* 170:1345–1355. [doi:10.1176/appi.ajp.2013.12111484](https://doi.org/10.1176/appi.ajp.2013.12111484)
45. Maisto D, Barca L, Van den Bergh O, Pezzulo G (2021). Perception and misperception of bodily symptoms from an active inference perspective: modelling the case of panic disorder. *Psychol Rev* 128(4):690–710. [doi:10.1037/rev0000290](https://doi.org/10.1037/rev0000290)
46. Marwood L, Wise T, Perkins AM, Cleare AJ (2018). Meta-analyses of the neural mechanisms and predictors of response to psychotherapy in depression and anxiety. *Neurosci Biobehav Rev* 95:61–72. [doi:10.1016/j.neubiorev.2018.09.022](https://doi.org/10.1016/j.neubiorev.2018.09.022)
47. Menon V (2011). Large-scale brain networks and psychopathology: a unifying triple network model. *Trends Cogn Sci* 15:483–506. [doi:10.1016/j.tics.2011.08.003](https://doi.org/10.1016/j.tics.2011.08.003)
48. Milad MR, Quirk GJ (2002). Neurons in medial prefrontal cortex signal memory for fear extinction. *Nature* 420:70–74. [doi:10.1038/nature01138](https://doi.org/10.1038/nature01138)
49. Mobbs D, Petrovic P, Marchant JL, et al. (2007). When fear is near: threat imminence elicits prefrontal–periaqueductal gray shifts in humans. *Science* 317:1079–1083. [doi:10.1126/science.1144298](https://doi.org/10.1126/science.1144298)
50. Murphy SE, Norbury R, O'Sullivan U, Cowen PJ, Harmer CJ (2009). Effect of a single dose of citalopram on amygdala response to emotional faces. *Br J Psychiatry* 194:535–540. [doi:10.1192/bjp.bp.108.056093](https://doi.org/10.1192/bjp.bp.108.056093)
51. Nashold BS, Wilson WP, Slaughter DG (1969). Sensations evoked by stimulation in the midbrain of man. *J Neurosurg* 30:14–24. [doi:10.3171/jns.1969.30.1.0014](https://doi.org/10.3171/jns.1969.30.1.0014)
52. Pabba M (2013). Evolutionary development of the amygdaloid complex. *Front Neuroanat* 7:27. [doi:10.3389/fnana.2013.00027](https://doi.org/10.3389/fnana.2013.00027)
53. Papp LA, Klein DF, Martinez J, et al. (1997). Respiratory psychophysiology of panic disorder: three respiratory challenges in 98 subjects. *Am J Psychiatry* 154:1557–1565. [doi:10.1176/ajp.154.11.1557](https://doi.org/10.1176/ajp.154.11.1557)
54. Paul ED, Johnson PL, Shekhar A, Lowry CA (2014). The Deakin/Graeff hypothesis: focus on serotonergic inhibition of panic. *Neurosci Biobehav Rev* 46:379–396. [PMC4170046](https://pmc.ncbi.nlm.nih.gov/articles/PMC4170046)
55. Paulus MP, Feinstein JS, Castillo G, Simmons AN, Stein MB (2005). Dose-dependent decrease of activation in bilateral amygdala and insula by lorazepam during emotion processing. *Arch Gen Psychiatry* 62:282–288. [doi:10.1001/archpsyc.62.3.282](https://doi.org/10.1001/archpsyc.62.3.282)
56. Paulus MP, Stein MB (2006). An insular view of anxiety. *Biol Psychiatry* 60:383–387. [doi:10.1016/j.biopsych.2006.03.042](https://doi.org/10.1016/j.biopsych.2006.03.042)
57. Paulus MP, Feinstein JS, Khalsa SS (2019). An active inference approach to interoceptive psychopathology. *Annu Rev Clin Psychol* 15:97–122. [doi:10.1146/annurev-clinpsy-050718-095617](https://doi.org/10.1146/annurev-clinpsy-050718-095617)
58. Pitts FN, McClure JN (1967). Lactate metabolism in anxiety neurosis. *N Engl J Med* 277:1329–1336. [doi:10.1056/NEJM196712212772502](https://doi.org/10.1056/NEJM196712212772502)
59. Reinecke A, Thilo KV, Croft A, Harmer CJ (2018). Early effects of exposure-based cognitive behaviour therapy on the neural correlates of anxiety. *Transl Psychiatry* 8:225. [doi:10.1038/s41398-018-0277-5](https://doi.org/10.1038/s41398-018-0277-5)
60. Robinaugh DJ, Brown ML, Losiewicz OM, et al. (2020). Towards a precision psychiatry approach to anxiety disorders with ecological momentary assessment: the example of panic disorder. *Gen Psychiatry* 33:e100161. [doi:10.1136/gpsych-2019-100161](https://doi.org/10.1136/gpsych-2019-100161)
61. Robinaugh DJ, Haslbeck JMB, Waldorp LJ, Kossakowski JJ, Fried EI, Millner AJ, McNally RJ, Ryan O, de Ron J, van der Maas HLJ, van Nes EH, Scheffer M, Kendler KS, Borsboom D (2024). Advancing the network theory of mental disorders: a computational model of panic disorder. *Psychol Rev* 131(6):1482–1508. [doi:10.1037/rev0000515](https://doi.org/10.1037/rev0000515); code: [github.com/jmbh/PanicModel](https://github.com/jmbh/PanicModel)
62. Salkovskis PM, Clark DM, Gelder MG (1996). Cognition–behaviour links in the persistence of panic. *Behav Res Ther* 34:453–458. [doi:10.1016/0005-7967(95)00083-6](<https://doi.org/10.1016/0005-7967(95)00083-6>)
63. Scheffer M, Bascompte J, Brock WA, et al. (2009). Early-warning signals for critical transitions. *Nature* 461:53–59. [doi:10.1038/nature08227](https://doi.org/10.1038/nature08227)
64. Schreuder MJ, Hartman CA, George SV, et al. (2020). Early warning signals in psychopathology: what do they tell? *BMC Med* 18:269. [doi:10.1186/s12916-020-01742-3](https://doi.org/10.1186/s12916-020-01742-3)
65. Scoville WB, Milner B (1957). Loss of recent memory after bilateral hippocampal lesions. *J Neurol Neurosurg Psychiatry* 20:11–21. [doi:10.1136/jnnp.20.1.11](https://doi.org/10.1136/jnnp.20.1.11)
66. Seeley WW, Menon V, Schatzberg AF, et al. (2007). Dissociable intrinsic connectivity networks for salience processing and executive control. *J Neurosci* 27:2349–2356. [doi:10.1523/JNEUROSCI.5587-06.2007](https://doi.org/10.1523/JNEUROSCI.5587-06.2007)
67. Shackman AJ, Fox AS (2016). Contributions of the central extended amygdala to fear and anxiety. *J Neurosci* 36:8050–8063. [doi:10.1523/JNEUROSCI.0982-16.2016](https://doi.org/10.1523/JNEUROSCI.0982-16.2016)
68. Sladky R, Höflich A, Küblböck M, et al. (2015). Disrupted effective connectivity between the amygdala and orbitofrontal cortex in social anxiety disorder during emotion discrimination revealed by dynamic causal modeling for fMRI. *Cereb Cortex* 25:895–903. [PMC4379995](https://pmc.ncbi.nlm.nih.gov/articles/PMC4379995)
69. Sobanski T, Wagner G (2017). Functional neuroanatomy in panic disorder: status quo of the research. *World J Psychiatry* 7(1):12–33. [doi:10.5498/wjp.v7.i1.12](https://doi.org/10.5498/wjp.v7.i1.12)
70. Stephan KE, Weiskopf N, Drysdale PM, Robinson PA, Friston KJ (2007). Comparing hemodynamic models with DCM. *NeuroImage* 38:387–401. [doi:10.1016/j.neuroimage.2007.07.040](https://doi.org/10.1016/j.neuroimage.2007.07.040)
71. Sylvester CM, Corbetta M, Raichle ME, Rodebaugh TL, Schlaggar BL, Sheline YI, Zorumski CF, Lenze EJ (2012). Functional network dysfunction in anxiety and anxiety disorders. *Trends Neurosci* 35:527–535. [doi:10.1016/j.tins.2012.04.012](https://doi.org/10.1016/j.tins.2012.04.012)
72. Taugher RJ, Lu Y, Wang Y, et al. (2014). The bed nucleus of the stria terminalis is critical for anxiety-related behavior evoked by CO2 and acidosis. *J Neurosci* 34:10247–10255. [PMC4115136](https://pmc.ncbi.nlm.nih.gov/articles/PMC4115136)
73. Vidaurre D, Smith SM, Woolrich MW (2017). Brain network dynamics are hierarchically organized in time. *PNAS* 114:12827–12832. [doi:10.1073/pnas.1705120114](https://doi.org/10.1073/pnas.1705120114)
74. Walker DL, Miles LA, Davis M (2009). Selective participation of the bed nucleus of the stria terminalis and CRF in sustained anxiety-like versus phasic fear-like responses. *Prog Neuropsychopharmacol Biol Psychiatry* 33:1291–1308. [PMC2783512](https://pmc.ncbi.nlm.nih.gov/articles/PMC2783512)
75. Weiskrantz L (1956). Behavioral changes associated with ablation of the amygdaloid complex in monkeys. *J Comp Physiol Psychol* 49:381–391. [doi:10.1037/h0088009](https://doi.org/10.1037/h0088009)
76. Wilson HR, Cowan JD (1972). Excitatory and inhibitory interactions in localized populations of model neurons. *Biophys J* 12:1–24. [doi:10.1016/S0006-3495(72)86068-5](<https://doi.org/10.1016/S0006-3495(72)86068-5>)
77. Xu J, Van Dam NT, Feng C, Luo Y, Ai H (2019). Anxious brain networks: a coordinate-based activation likelihood estimation meta-analysis of resting-state functional connectivity studies in anxiety. *Neurosci Biobehav Rev* 96:21–30. [doi:10.1016/j.neubiorev.2018.11.005](https://doi.org/10.1016/j.neubiorev.2018.11.005)
78. Ziemann AE, Allen JE, Dahdaleh NS, et al. (2009). The amygdala is a chemosensor that detects carbon dioxide and acidosis to elicit fear behavior. *Cell* 139:1012–1021. [doi:10.1016/j.cell.2009.10.029](https://doi.org/10.1016/j.cell.2009.10.029)

**Other sources consulted** (linked in the text): [connectome-based predictive modelling of anxiety, Cerebral Cortex 2021](https://pubmed.ncbi.nlm.nih.gov/33511990/); [brain activation states in youth anxiety, JAMA Psychiatry 2025](https://jamanetwork.com/journals/jamapsychiatry/fullarticle/2827795); [hidden semi-Markov models for dynamic connectivity](https://pmc.ncbi.nlm.nih.gov/articles/PMC6504179); [stochastic DCM of the IFG–vmPFC–amygdala circuit, J Neurosci 2016](https://doi.org/10.1523%2FJNEUROSCI.1092-15.2016); [top-down effective connectivity and somatic anxiety, Transl Psychiatry 2022](https://pmc.ncbi.nlm.nih.gov/articles/PMC9314421/); [Slow down and be critical before using early warning signals in psychopathology](https://research.tilburguniversity.edu/en/publications/slow-down-and-be-critical-before-using-early-warning-signals-in-p/); [NIMH panic disorder statistics](https://www.nimh.nih.gov/sites/default/files/documents/health/statistics/prevalence/file_6.pdf); [MSD Manual, panic attacks and panic disorder](https://www.msdmanuals.com/professional/psychiatric-disorders/anxiety-and-stressor-related-disorders/panic-attacks-and-panic-disorder).
