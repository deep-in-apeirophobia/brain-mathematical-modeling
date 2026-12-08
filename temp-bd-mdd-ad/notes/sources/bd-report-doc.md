# Bipolar Disorder Through Neuroscience and Dynamical Systems: A Research Report

Nov 14, 2026 · @Atrin

## Abstract

Bipolar disorder (BD) is best described as a failure of mood regulation: a highly heritable vulnerability (60–80%) acting on circuits for emotion regulation, reward and circadian timing lets mood leave its normal range and switch between depressive, manic and mixed states. About 1% of adults have bipolar I or II, 2.4% fall on the wider spectrum, and the illness shortens life by roughly 13 years.

The most replicated brain findings are weak prefrontal (especially ventrolateral) regulation of an over-reactive amygdala, an over-sensitive ventral striatal–orbitofrontal reward system, thinner frontal and temporal cortex, smaller hippocampus and thalamus, and lower white-matter integrity in the corpus callosum and cingulum. Each effect is small (Cohen's d about 0.1–0.3), so no single region is diagnostic.

Lithium, the oldest specific treatment, inhibits GSK-3 and inositol monophosphatase and is associated with larger hippocampal, thalamic and cortical grey matter in patients; antipsychotics act mainly by blocking D2/3 receptors in a hyperdopaminergic manic state.

Mathematically, BD has been modelled as a limit-cycle oscillator, a bistable switch with slow negative feedback, a noisy multistable system, and a reward-learning loop in which mood biases perceived reward. Each class reproduces part of the clinical picture; none yet predicts individual episodes from real data. Section 7 implements nine models in Python: seven mood- and circuit-level models, and two brain-network models that predict the behaviour of the DMN, salience and central executive networks and of regions such as sgACC, dACC and dlPFC across mood states. Treatment is represented as a parameter change that moves the system across a bifurcation.

## 1. Clinical picture

BD is defined by at least one manic or hypomanic episode, usually against a background of recurrent depression. Depression, not mania, dominates the long-term course: in the NIMH Collaborative Depression Study, people with bipolar I were symptomatic in about 47% of weeks, with depressive symptoms (31.9% of weeks) more than three times as common as manic or hypomanic ones (8.9%) over a mean of 12.8 years (Judd et al., 2002).

### 1.1 How the concept developed

| Year | Who | Contribution |
| --- | --- | --- |
| 2013 (TR 2022) | American Psychiatric Association, DSM-5 | Gave bipolar disorders their own chapter; made increased activity or energy a core criterion of mania; replaced the "mixed episode" with a mixed-features specifier |
| 1980 | DSM-III | Introduced "bipolar disorder" into official nomenclature |
| 1966 | Jules Angst; Carlo Perris | Independent family and course studies that validated the bipolar–unipolar split |
| 1957 | Karl Leonhard | Proposed separating bipolar from "monopolar" (unipolar) mood disorders |
| 1949 | John Cade | Reported that lithium salts calm manic excitement, the first specific treatment |
| 1899 | Emil Kraepelin | Unified recurrent mood disorders as "manic-depressive insanity" and separated them from dementia praecox |
| 1854 | Jean-Pierre Falret; Jules Baillarger | Described alternating mania and melancholia as one illness ("folie circulaire"; "folie à double forme") |
| 1st–2nd c. CE | Aretaeus of Cappadocia | Described mania and melancholia occurring in the same patients |

### 1.2 Episodes and diagnostic criteria (DSM-5-TR; ICD-11 is closely aligned)

| Episode | Minimum duration | Core feature | Other symptoms required | Severity |
| --- | --- | --- | --- | --- |
| Mania | 7 days (any duration if hospitalised) | Abnormally elevated, expansive or irritable mood **and** increased activity or energy | 3 of 7 (4 if mood is only irritable): grandiosity; decreased need for sleep; pressured speech; flight of ideas or racing thoughts; distractibility; increased goal-directed activity or psychomotor agitation; risky activities | Marked impairment, hospitalisation or psychosis |
| Hypomania | 4 consecutive days | Same as mania | Same as mania | Observable change, but no marked impairment, psychosis or hospitalisation |
| Major depression | 2 weeks | Depressed mood or loss of interest or pleasure | 5 of 9 in total: also weight or appetite change, insomnia or hypersomnia, psychomotor change, fatigue, worthlessness or guilt, poor concentration, thoughts of death or suicide | Clinically significant distress or impairment |
| Mixed features (specifier) | During any episode above | Episode of one pole | At least 3 symptoms of the opposite pole | As for the main episode |

### 1.3 Subtypes and specifiers

- **Bipolar I** (ICD-11 6A60): at least one manic episode; depression is common but not required.
- **Bipolar II** (6A61): at least one hypomanic and one major depressive episode, never mania.
- **Cyclothymic disorder** (6A62): two years of fluctuating subthreshold hypomanic and depressive symptoms.
- **Specifiers** with mechanistic interest: rapid cycling (4 or more episodes in 12 months), mixed features, psychotic features, seasonal pattern, and peripartum onset.

### 1.4 Epidemiology and course

- **Prevalence.** In 61,392 adults across 11 countries, lifetime prevalence was 0.6% for bipolar I, 0.4% for bipolar II and 1.4% for subthreshold forms, 2.4% in total ([Merikangas et al., 2011](https://doi.org/10.1001/archgenpsychiatry.2011.12)).
- **Onset.** Mean onset was 18 years for bipolar I and 20 for bipolar II; three quarters of people also met criteria for another disorder, most often an anxiety disorder (same survey).
- **Diagnostic delay.** Diagnosis takes about eight years on average, because the first episodes are usually depressive ([University of Oslo summary of O'Connell et al., 2025](https://www.uio.no/english/research/research-news/articles/2025/the-genetic-key-to-bipolar-disorder.html)).
- **Mortality.** Pooled life expectancy is 66.9 years and about 12.9 years of potential life are lost, split almost evenly between natural causes (mainly cardiovascular) and unnatural causes such as suicide ([Chan et al., 2022](https://doi.org/10.1192/bjp.2022.19)).
- **Course.** Episodes tend to recur, and inter-episode mood is often unstable rather than flat, a feature that dynamical models must explain (Section 6).

## 2. How the syndrome arises

No single lesion or molecule causes BD. The best-supported account is polygenic risk converging on a few systems: dopaminergic reward signalling, GABAergic and glutamatergic balance, circadian timing and cellular resilience. Environmental triggers such as sleep loss, stress and stimulants then push a vulnerable system across a threshold. The mechanisms below are the ones the circuit and dynamical models in Sections 3 and 6 try to formalise.

### 2.1 Genetics

- **Heritability** is 60–80% in twin and family studies, among the highest in psychiatry ([O'Connell et al., 2025](https://doi.org/10.1038/s41586-024-08468-9)).
- **Common variants.** The largest GWAS to date (158,036 cases, 2.8 million controls, four ancestries) found 298 genome-wide significant loci and 36 credible genes. Gene sets point to **GABAergic interneurons and striatal medium spiny neurons**, the cell types of the reward and inhibitory circuits discussed below (same study). The previous PGC wave had 41,917 cases and 64 loci (Mullins et al., 2021).
- **Architecture differs by subtype.** Bipolar I and II, and clinically versus self-reported cases, have partly different genetic profiles (O'Connell et al., 2025).
- **Lithium response** is itself partly heritable; a GWAS of lithium-treated patients implicated a locus on chromosome 21 (Hou et al., 2016).

### 2.2 Dopamine and reward

The oldest neurochemical model holds that mania is a hyperdopaminergic state and depression a hypodopaminergic one. A 2017 review found converging evidence that mania involves elevated D2/3 receptor availability and a hyperactive reward-processing network, while bipolar depression shows raised dopamine transporter levels ([Ashok et al., 2017](https://doi.org/10.1038/mp.2017.16)). Faulty homeostasis is proposed to overcorrect each state into the other, which is a dynamical claim in itself. Amphetamine reproduces mania-like behaviour, and every antimanic antipsychotic blocks D2 receptors.

At the behavioural level, the **behavioural approach system (BAS) hypersensitivity** theory proposes that people with BD over-respond to goal and reward cues, so that goal attainment events can trigger hypomania and failures can trigger depression (Urošević et al., 2008; Alloy et al., 2016). Computational work makes this concrete: mood biases how rewards are perceived, and that bias feeds back on mood ([Eldar & Niv, 2015](https://doi.org/10.1038/ncomms7149); [Mason, Eldar & Rutledge, 2017](https://doi.org/10.1001/jamapsychiatry.2017.3163)). In fMRI, people with BD (n = 21) showed striatal tracking of these momentum-biased prediction errors beyond standard ones, plus lower insula–striatal coupling that scaled with manic symptoms (Moningka & Mason, 2024).

### 2.3 Circadian rhythms and sleep

- **Sleep loss triggers mania.** Many precipitants of mania may act by causing sleep loss, and because mania itself reduces sleep, the process can become self-reinforcing ([Wehr, Sack & Rosenthal, 1987](https://doi.org/10.1176/ajp.144.2.201)). This is a positive-feedback loop in dynamical terms.
- **Clock genes.** Mice with a *Clock* Δ19 mutation show hyperactivity, less sleep, less depression-like behaviour and higher reward value of cocaine, sucrose and brain stimulation; lithium normalises much of this, and restoring CLOCK in the ventral tegmental area (VTA) rescues it ([Roybal et al., 2007](https://doi.org/10.1073/pnas.0609625104)). This ties the circadian clock directly to midbrain dopamine.
- **Internal desynchronisation.** In 5 of 7 rapid-cycling patients, a circadian rhythm appeared to free-run faster than 24 h, and lithium slowed it (Kripke et al., 1978). Later studies generally did not find free-running rhythms, so this is best treated as a hypothesis that Model 6 makes testable.

### 2.4 Intracellular signalling, mitochondria and inflammation

- **Signalling cascades** targeted by mood stabilisers include glycogen synthase kinase-3 (GSK-3), the phosphoinositide cycle and protein kinase C (Section 5).
- **Mitochondrial dysfunction and oxidative stress** are repeatedly reported in BD, including altered brain energy metabolism on magnetic resonance spectroscopy (Kato, 2007).
- **Inflammation and neurotrophic factors.** Pro-inflammatory cytokines rise and BDNF falls during episodes. These are proposed drivers of "neuroprogression", the worsening of cognition and treatment response with repeated episodes (Berk et al., 2011).

### 2.5 Kindling and sensitisation

Early episodes tend to follow stressful life events, but later episodes arise more spontaneously and more often. Post (1992) likened this to electrophysiological kindling: each episode lowers the threshold for the next. Huber, Braun and Krieg (1999, 2000) turned this into a dynamical model in which sensitisation moves the system from noise-driven episodes towards autonomous rhythmic and then chaotic cycling.

### 2.6 One integrative picture

Genetic risk sets the gain of dopaminergic and GABAergic circuits and the robustness of the clock. Sleep loss, stress and reward events perturb the system. Weak prefrontal regulation and positive feedback (mood biasing reward, mania suppressing sleep) amplify perturbations, while slower homeostatic processes eventually reverse them. That combination of fast positive feedback and slow negative feedback is exactly what generates switching and oscillation in the models of Section 6.

## 3. Brain regions and networks

BD can be summarised as parallel dysfunction in two systems: a prefrontal (especially ventrolateral)–hippocampal–amygdala system for processing and regulating emotion, and an over-active, mainly left-sided ventral striatal–ventrolateral and orbitofrontal system for reward ([Phillips & Swartz, 2014](https://doi.org/10.1176/appi.ajp.2014.13081008); Strakowski et al., 2012). Circadian structures and large-scale networks (default mode, salience, central executive and sensorimotor) set the context in which these circuits operate. Figure B1 shows where the regions sit.

&#91;image: Figure B1. Regions implicated in bipolar disorder on a glass brain, coloured by circuit\]

### 3.1 Structure: what the largest samples show

The ENIGMA Bipolar Disorder Working Group pooled scans from dozens of sites; Figure B2 maps its effect sizes.

- **Cortex.** Grey matter was thinner across frontal, temporal and parietal cortex in 1,837 adults with BD versus 2,582 controls. The largest effects were in the left pars opercularis (d = −0.293), left fusiform gyrus (d = −0.288) and left rostral middle frontal cortex (d = −0.276). Longer illness predicted thinner cortex, and lithium use was associated with thicker cortex ([Hibar et al., 2018](https://doi.org/10.1038/mp.2017.73)).
- **Subcortex.** In 1,710 patients and 2,594 controls, the hippocampus (d = −0.232) and thalamus (d = −0.148) were smaller and the lateral ventricles larger. Patients taking lithium had larger thalamic volumes than those not taking it ([Hibar et al., 2016](https://doi.org/10.1038/mp.2015.227)).
- **White matter.** Across 1,482 patients and 1,551 controls, fractional anisotropy was lower in 29 of 43 regions, most strongly in the corpus callosum and cingulum (R² = 0.041); lithium, later onset and shorter illness were linked to higher FA ([Favre et al., 2019](https://doi.org/10.1038/s41386-019-0485-6)).
- **Interpretation.** These are small, widespread effects. They argue against a single focal lesion and for a distributed network disorder, partly modified by illness course and medication.

&#91;image: Figure B2. ENIGMA effect sizes: cortical thickness on the brain surface and subcortical volumes\]

### 3.2 Function: the fronto-limbic and reward circuit model

| Region | Most consistent finding in BD | State dependence | Key sources |
| --- | --- | --- | --- |
| Amygdala | Heightened response to emotional faces, positive and negative; slightly smaller volume in bipolar I (d = −0.12) | Present in mania, depression and euthymia | Phillips & Swartz, 2014; Hibar et al., 2016 |
| Ventrolateral PFC (inferior frontal gyrus) | Reduced activation during emotion regulation and response inhibition; thinnest cortex in ENIGMA | Most marked in mania | Strakowski et al., 2012; Townsend & Altshuler, 2012; Hibar et al., 2018 |
| Dorsolateral PFC | Reduced activation during working memory and regulation; rostral middle frontal thinning | Most marked in depression | Phillips & Swartz, 2014; Hibar et al., 2018 |
| Subgenual ACC (sgACC) | Grey matter about 39% lower in familial BD; after correcting for volume, activity is raised in depression | Depression | [Drevets et al., 1997](https://doi.org/10.1038/386824a0); Drevets, Savitz & Trimble, 2008 |
| Dorsal ACC | Abnormal activation during cognitive control and error monitoring; salience-network hub | Both poles | Strakowski et al., 2012 |
| Ventral striatum and OFC | Heightened activity during reward anticipation, mainly left-sided | Mania and euthymia; blunted in depression | Phillips & Swartz, 2014 |
| Anterior insula | Over-reactivity to emotional stimuli; weaker insula–striatal coupling during reward learning | Scales with manic symptoms | Moningka & Mason, 2024 |
| Hippocampus | Smaller volume (d = −0.23); larger in lithium users | Trait-like | Hibar et al., 2016; Hallahan et al., 2011 |
| Thalamus | Smaller volume (d = −0.15); larger in lithium users | Trait-like | Hibar et al., 2016 |
| Hypothalamus and SCN | Circadian and neuroendocrine (HPA axis) dysregulation | Sleep loss precedes mania | Wehr et al., 1987; Roybal et al., 2007 |

### 3.3 Large-scale networks

- **Default mode network (DMN)** (PCC, precuneus, mPFC, angular gyrus) supports self-referential thought and is most active at rest.
- **Salience network (SN)** (dorsal ACC, anterior insula) detects relevant events and switches the brain between the DMN and the central executive network ([Seeley et al., 2007](https://doi.org/10.1523/JNEUROSCI.5587-06.2007); Menon, 2011).
- **Central executive network (CEN)** (dlPFC, posterior parietal cortex) supports working memory and goal-directed control.
- **Sensorimotor network (SMN)** carries psychomotor drive.

The clearest state marker comes from resting-state signal variability. In 20 depressed, 20 manic and 20 euthymic patients versus 40 controls, the slow-band DMN/SMN variability ratio rose in depression and fell in mania; it correlated positively with depressive and negatively with manic scores, and replicated in a second sample ([Martino et al., 2016](https://doi.org/10.1073/pnas.1517558113)). Psychomotor retardation and agitation therefore map onto opposite tilts of the same network balance. Models 8 and 9 (Section 7) are built to reproduce and extend this result.

### 3.4 Lesions that cause mania

Mania can follow strokes, tumours and injuries. In 41 published cases plus 15 clinical cases, lesion sites were scattered and no single region was damaged in most of them. Yet the lesions shared functional connectivity, through a normative connectome of 1,000 people, to the right orbitofrontal cortex, right inferior temporal gyrus and right frontal pole. This network matched stimulation sites known to relieve mania (high-frequency rTMS of right dlPFC) or to induce it (left dlPFC) ([Cotovio et al., 2020](https://doi.org/10.1172/JCI136096)). Mania is a property of a network, not a place.

### 3.5 From symptoms to circuits (working hypotheses)

| Symptom domain | Circuit most often implicated | Evidence type |
| --- | --- | --- |
| Emotional lability, mood-congruent bias | Amygdala with weak vlPFC regulation | fMRI, structure |
| Elevated mood, goal drive, risk-taking | Ventral striatum, OFC, VTA dopamine | fMRI, PET, pharmacology, mouse models |
| Decreased need for sleep | SCN and clock genes interacting with VTA | Sleep deprivation studies, *Clock* mice |
| Psychomotor agitation or retardation | DMN versus SMN balance | Resting-state variability |
| Racing thoughts, distractibility | Salience and executive networks (dACC, dlPFC) | Task fMRI |
| Rumination and anhedonia in depression | DMN with sgACC | PET, resting-state connectivity |
|  |  |  |

Figure B3 shows the 74-region connectome, coloured by these networks, that the network models in Section 7 run on.

&#91;image: Figure B3. The 74-region connectome coloured by large-scale network\]

## 4. How each region was discovered and what it does

Most of these structures were named by anatomists between the 16th and 19th centuries, given functions by lesion cases and animal experiments in the 20th, and linked to mood only after PET and MRI arrived in the 1990s. The table runs from limbic structures through prefrontal and subcortical regions to large-scale networks.

| Region or network | How it was identified | Normal function | Why it matters in BD |
| --- | --- | --- | --- |
| Amygdala | Named the "almond nucleus" by Karl Friedrich Burdach (1819–1822). Klüver and Bucy (1937–1939) found that temporal-lobe removal made monkeys tame and fearless; Weiskrantz (1956) traced this to the amygdala; LeDoux mapped its fear-conditioning circuits in the 1980s–90s | Rapid appraisal of emotional salience, threat and reward value; fear learning | Over-reactive in all mood states; target of vlPFC regulation |
| Hippocampus | Described and named (seahorse, also "silkworm") by Giulio Cesare Aranzi, published 1587. Patient H.M. (Scoville & Milner, 1957) revealed its role in memory; place cells (O'Keefe & Dostrovsky, 1971); long-term potentiation (Bliss & Lømo, 1973) | Episodic memory, context, stress-hormone feedback; site of adult neurogenesis | Smaller in BD; larger with lithium; sensitive to stress and illness burden |
| Prefrontal cortex: dlPFC, vlPFC, OFC | Phineas Gage's personality change after frontal injury (Harlow, 1848, 1868); Broca's speech area in the inferior frontal gyrus (1861); Brodmann's cytoarchitectonic map (1909); delayed-response deficits after frontal lesions in monkeys (Jacobsen, 1935); Damasio's somatic-marker theory of ventromedial and orbital PFC (1994) | dlPFC: working memory and cognitive control. vlPFC: response inhibition and reappraisal. OFC: value of outcomes and reversal learning | vlPFC hypoactivation in mania; dlPFC hypoactivation in depression; left pars opercularis (part of Broca's area) shows the largest ENIGMA thinning; OFC is the hub of the mania lesion network |
| Anterior cingulate: dACC and sgACC | Part of Broca's "limbic lobe" (1878) and of Papez's emotion circuit (1937); Brodmann areas 24, 25 and 32. Bush, Luu and Posner (2000) separated a dorsal cognitive from a ventral affective division | dACC: conflict and error monitoring, salience. sgACC (area 25): autonomic and neuroendocrine responses to emotion, links to monoamine nuclei | Drevets et al. (1997) found reduced sgACC grey matter in familial mood disorders; sgACC is the deep brain stimulation target for depression (Mayberg et al., 2005) |
| Insula | Described by Johann Christian Reil (1809), hence "island of Reil". Penfield's stimulation studies evoked visceral sensations; Craig (2009) framed the anterior insula as the seat of interoceptive awareness | Interoception, awareness of bodily and emotional states; salience-network hub with dACC | Over-reactive to emotion; altered coupling with striatum during reward learning |
| Striatum, VTA and dopamine | Thomas Willis named the corpus striatum (1664). Arvid Carlsson showed dopamine is a transmitter (1957–58). Olds and Milner (1954) discovered rewarding brain self-stimulation. Schultz, Dayan and Montague (1997) showed dopamine neurons encode reward prediction errors. Alexander, DeLong and Strick (1986) described parallel cortico-basal ganglia loops | Learning from reward, motivation, action selection | Hyperdopaminergic mania; reward hypersensitivity; GWAS implicates medium spiny neurons |
| Thalamus | Named by Galen; mapped as the relay to cortex by lesion and tract-tracing work in the 19th and 20th centuries | Relays and gates information between subcortex and cortex; regulates arousal and sleep spindles | Smaller in BD; larger with lithium |
| Hypothalamus and suprachiasmatic nucleus (SCN) | In 1972 Moore and Eichler, and separately Stephan and Zucker, showed that SCN lesions abolish circadian rhythms; Ralph et al. (1990) restored rhythms with SCN transplants carrying the donor's period. The mammalian *Clock* gene was cloned in 1997 | Master circadian clock; sleep–wake timing; HPA-axis regulation | Sleep loss triggers mania; *Clock* mutant mice are mania-like; lithium lengthens circadian period |
| Cerebellum | Long seen as purely motor; Schmahmann and Sherman (1998) described a cerebellar cognitive affective syndrome, with the vermis as a "limbic cerebellum" | Timing and prediction for movement, cognition and emotion | Less consistent findings; part of cerebello-thalamo-cortical loops |
| Limbic system (concept) | Broca's limbic lobe (1878) became Papez's circuit (1937) and MacLean's "limbic system" (1952) | Historic umbrella for emotion circuitry | Framework behind the fronto-limbic model of BD |
| Default mode network | Consistent task-induced deactivations (Shulman et al., 1997) led Raichle et al. (2001) to propose a "default mode" of brain function; Greicius et al. (2003) showed it as a resting-state network | Self-referential thought, autobiographical memory, mind-wandering | Variability up in depression, down in mania; coupled to sgACC in rumination |
| Salience and central executive networks | Seeley et al. (2007) separated a salience network (dACC, frontoinsula) from an executive-control network (dlPFC, parietal) in resting-state data; Sridharan, Levitin and Menon (2008) showed the right frontoinsula drives switching between DMN and CEN | SN: detect what matters and reallocate resources. CEN: hold and manipulate goals | Triple-network model of psychopathology (Menon, 2011); basis of Model 9 |
| Sensorimotor network | The first resting-state network found: Biswal et al. (1995) saw slow BOLD fluctuations correlated across left and right motor cortex | Movement planning and execution, psychomotor tempo | Variability up in mania, down in depression (Martino et al., 2016) |

## 5. Treatment and its effects on the brain

Current guidelines (CANMAT/ISBD 2018) recommend lithium, quetiapine, divalproex, asenapine, aripiprazole, paliperidone, risperidone and cariprazine as first-line options for acute mania, and quetiapine, lurasidone (with lithium or divalproex, or alone), lithium and lamotrigine for bipolar I depression; antidepressant monotherapy is not recommended in bipolar I ([Yatham et al., 2018](https://doi.org/10.1111/bdi.12609)). The table links each treatment to what it does at the molecular level and what it changes in the brain.

| Treatment | Main mechanism | Effect on brain regions and networks | Clinical role |
| --- | --- | --- | --- |
| Lithium | Inhibits GSK-3, directly by competing with magnesium and indirectly via Akt (Klein & Melton, 1996); inhibits inositol monophosphatase, depleting inositol (Berridge et al., 1989); reduces PKC/MARCKS signalling; raises BDNF and Bcl-2; damps glutamate and dopamine, enhances GABA; lengthens circadian period | Larger hippocampus (Hallahan et al., 2011), thicker cortex and larger thalamus (Hibar et al., 2016, 2018), higher white-matter FA (Favre et al., 2019); grey matter increases within weeks in a small study (Moore et al., 2000); normal sgACC volume in treated patients (Drevets et al., 1997). Read as neuroprotection or reversal of illness-related loss ([Malhi et al., 2013](https://doi.org/10.1007/s40263-013-0039-0)) | First-line for mania and maintenance; better relapse prevention than valproate alone (BALANCE, Geddes et al., 2010); reduces suicide (Cipriani et al., 2013) |
| Valproate (divalproex) | Enhances GABA, blocks voltage-gated sodium channels, inhibits histone deacetylases (Phiel et al., 2001) | Anticonvulsant use was associated with thinner cortex in ENIGMA, which is hard to separate from illness severity (Hibar et al., 2018) | First-line for mania; teratogenic, so avoided in people who may become pregnant |
| Lamotrigine | Blocks voltage-gated sodium channels and reduces glutamate release | Few consistent imaging findings | Prevents depressive more than manic relapse; first-line in bipolar depression |
| Second-generation antipsychotics | D2/3 antagonism or partial agonism (cariprazine prefers D3), 5-HT2A antagonism; quetiapine's metabolite inhibits noradrenaline reuptake | Damp hyperactive striatal dopamine and reward signalling in mania (Ashok et al., 2017); associated with cortical differences in ENIGMA | Mania and, for quetiapine, lurasidone, cariprazine and lumateperone, bipolar depression |
| Antidepressants | Monoamine reuptake inhibition | Can push the system into mania or faster cycling | Not as monotherapy in bipolar I; second line only for "pure" bipolar II depression |
| Electroconvulsive therapy | Generalised seizure; widespread plasticity | Enlarges hippocampus and amygdala, though the size of the change tracks response poorly (Oltedal et al., 2018) | Highly effective in severe mania, depression, mixed states and catatonia |
| Ketamine | NMDA receptor antagonism, glutamate surge, AMPA and mTOR signalling, rapid synaptogenesis | Rapid change in prefrontal and cingulate activity | Antidepressant effect within hours in bipolar depression (Diazgranados et al., 2010); still investigational |
| Brain stimulation | rTMS changes excitability of the targeted cortex and its connected network; deep brain stimulation works like a functional lesion | High-frequency rTMS of right dlPFC can relieve mania, left dlPFC stimulation can induce it (Cotovio et al., 2020); sgACC deep brain stimulation for resistant depression, including bipolar II (Holtzheimer et al., 2012) | Specialist and research settings |
| Psychosocial and chronotherapy | Stabilising social and sleep rhythms; sleep deprivation and bright light; dark or blue-blocking therapy for mania | Acts on the circadian system and the sleep–mood feedback loop | Psychoeducation and family-focused therapy reduce recurrence (Miklowitz et al., 2021); interpersonal and social rhythm therapy (Frank et al., 2005); chronotherapy recommendations from the ISBD task force (Gottlieb et al., 2019) |

**What this means for modelling.** Every treatment can be read as a change of parameter or a perturbation. Lithium lowers excitability, strengthens slow homeostatic feedback and lengthens the circadian period; antipsychotics reduce the gain of the dopaminergic reward loop; antidepressants increase the drive towards mania; rTMS and deep brain stimulation change the excitability of single network nodes. Section 7 implements each of these as a parameter change and asks which moves the system out of the bistable or oscillatory regime.

## 6. Mathematical and dynamical-systems models

About two dozen generative models of BD have been published since the first oscillator models appeared on arXiv in 2003. A 2022 appraisal of 26 of them found three clusters: data-driven models with face validity, theory-driven models with some predictive validity, and theory-driven models with neither. Almost none had construct validity, meaning their variables did not correspond to identifiable biological or psychological systems ([Nunes et al., 2022](https://doi.org/10.1038/s41398-022-02194-4)). That gap is why Section 7 adds brain-network models alongside the classic mood-level ones.

### 6.1 What a model of BD has to explain

1. Recurrent episodes with irregular, not clock-like, timing.
2. Abrupt switches between poles, and long stays in one state (bistability, hysteresis).
3. Mixed states, with features of both poles at once.
4. Mood instability between episodes.
5. Sensitisation: episodes become more frequent and more autonomous over time (kindling).
6. Triggers: sleep loss, stress and antidepressants can precipitate mania.
7. Treatment effects: lithium stabilises; antipsychotics end mania; antidepressants can induce switching.
8. Brain signatures: for example, the opposite DMN/SMN variability tilts of depression and mania.

### 6.2 Model classes

| Class | Representative work | Core mechanism | What it explains | Main limitation |
| --- | --- | --- | --- | --- |
| Limit-cycle oscillators | Daugherty et al., 2009 (arXiv 2003); Nana, 2009; Frank, 2013; Hadaeghi et al., 2013 | van der Pol or Liénard oscillator; treatment as an added nonlinear damping term | Regular cycling; treatment as shrinking of the cycle | Real mood is not periodic; variables are abstract |
| Bistable switch with slow feedback | [Goldbeter, 2011](https://doi.org/10.1016/j.pbiomolbio.2010.11.007), 2013; [Pavlidis et al., 2024](https://doi.org/10.1007/s11571-022-09900-4) | Mutual inhibition of mania and depression, each terminated by slow auto-inhibition | Unipolar versus bipolar regimes; antidepressant-induced switching; mixed states as mixed-mode oscillations | Populations are hypothetical; not fitted to data |
| Noisy relaxation oscillators | Bonsall et al., 2012; [Bonsall et al., 2015](https://doi.org/10.1098/rsif.2015.0670) | van der Pol relaxation oscillator plus noise, fitted by maximum likelihood to weekly self-ratings | Instability between episodes; whether a person is stable or oscillating | One measurement scale; weekly sampling |
| Multistable activation models | [Steinacher & Wright, 2013](https://doi.org/10.1371/journal.pone.0063345); Chang & Chou, 2018 | Self-exciting behavioural activation with Hill nonlinearity and negative feedback; asymmetric mood sensitivity | BD as a shift from mono- to multistability; noise jumping between states | Behavioural, not neural, variables |
| Kindling and sensitisation | [Huber et al., 1999](<https://doi.org/10.1016/S0006-3223(98)00311-4>), 2000, 2001 | Neuron-like excitable model with a slowly increasing disease parameter | Progression from triggered to autonomous and chaotic episodes | Hard to fit |
| Reward-learning loops | [Eldar & Niv, 2015](https://doi.org/10.1038/ncomms7149); [Eldar et al., 2016](https://doi.org/10.1016/j.tics.2015.07.010); Mason et al., 2017 | Mood tracks reward prediction errors and biases perceived reward | Cycling without external change; severity scaling with bias; links to striatal fMRI | Short time scales; extrapolation to weeks untested |
| Circadian models | Kripke et al., 1978; Bayani et al., 2017 | Beat between endogenous and 24-h oscillators; circadian activity models | Multi-week cycles; lithium as period lengthening | Free-running rhythms rarely confirmed |
| Critical transitions | Scheffer et al., 2009; van de Leemput et al., 2014; [Bos et al., 2022](https://doi.org/10.1186/s40345-022-00258-4) | Fold bifurcation in a noisy bistable system | Rising autocorrelation and variance before episodes | Many false positives and negatives in individuals |
| Data-driven stochastic models | Moore et al., 2014; Cochran et al., 2016, 2017; Ortiz et al., 2015 | Autoregressive, switching and entropy-based models of longitudinal mood | Forecasting; individual differences in stability | Little mechanism |
| Brain-network models | Whole-brain Hopf and neural-mass models (Deco et al., 2017); triple-network theory (Menon, 2011) | Coupled regional dynamics on a connectome; competition among large-scale networks | Regional and network signatures, stimulation targets | Barely applied to BD yet; this report's Models 8 and 9 are a first step |

### 6.3 Concepts used throughout

- **Limit cycle and Hopf bifurcation.** A stable fixed point loses stability and a self-sustained oscillation appears; the van der Pol, Goldbeter and Hopf-network models all contain one.
- **Bistability, fold (saddle-node) bifurcation and hysteresis.** Two stable states coexist; slowly changing a parameter makes one vanish and forces a jump that does not reverse at the same value.
- **Slow–fast systems.** Fast positive feedback (mood biasing reward, mania suppressing sleep) combined with slow negative feedback (adaptation, homeostasis) gives relaxation oscillations; near special points it gives mixed-mode oscillations, a candidate signature of mixed states (Pavlidis et al., 2024).
- **Noise-induced transitions.** Near a threshold, noise alone can trigger episodes and make their timing irregular (Bonsall et al., 2015).
- **Critical slowing down.** Approaching a fold, recovery from small perturbations slows, so autocorrelation and variance rise. In 20 patients sampled five times a day for four months, early-warning signals raised the probability of an impending manic or depressive transition from about a third to about a half, with wide individual differences (Bos et al., 2022).
- **Discrete-time bifurcations.** Trial-by-trial learning models oscillate through a Neimark–Sacker bifurcation, the discrete analogue of a Hopf bifurcation (Model 5).

### 6.4 Evidence from real mood time series

Early claims of low-dimensional chaos in daily mood ratings (Gottschalk et al., 1995) were contested. Later work favours noisy, mostly linear dynamics with occasional nonlinear structure. In weekly depression scores over 79–233 weeks, autoregressive AR(1) models fitted 57% of series best, and among 19 people fitted with oscillator models, 12 were expected to oscillate on both oscillators (Bonsall et al., 2015). Mood in BD has also been reported to show lower entropy than in controls (Ortiz et al., 2015). Cochran et al. (2016, 2017) compared published models against weekly mood data from the Prechter Longitudinal Study and proposed new stochastic models, concluding that existing oscillator models captured few of its statistical features.

## 7. Simulations

Nine models were implemented in Python: five published mood-level models, two minimal circuit models, and two brain-network models that predict the behaviour of the DMN, salience and central executive networks and of single regions such as sgACC, dACC and dlPFC. Every parameter is in the code (files listed in 7.11); the figures below are its direct output.

| Model | Level | Mechanism | Headline result | Treatment as a parameter change |
| --- | --- | --- | --- | --- |
| 1. Daugherty et al. (2009) | Mood | van der Pol oscillator plus treatment damping | Treatment shrinks the cycle amplitude from 0.120 to 0.067 | Treatment coefficient γ |
| 2. Goldbeter (2011) | Mood | Mutual inhibition plus slow auto-inhibition | Stable depression for V\_M < 0.996, cycling for 0.996–1.128, stable mania above | Antidepressant raises V\_M |
| 3. Bonsall et al. (2015) type | Mood | Noisy relaxation oscillator | Noise alone triggers irregular episodes when the system is just stable | Reduce noise or move a away from 1 |
| 4. Activation switch (after Steinacher & Wright, 2013) | Behaviour | Hill self-excitation, fold bifurcation | Bistable for nonlinearity n ≥ 2; early-warning signals rise before the jump (Kendall τ 0.57 and 0.71) | Lower drive s or nonlinearity n |
| 5. Eldar & Niv (2015); Mason et al. (2017) | Reward learning | Mood biases perceived reward | Oscillation onset at mood bias f\* = 1.209; remission falls from 71% to 5% of trials as f rises to 2.5 | Lower the bias f (dopaminergic gain) |
| 6. Internal desynchronisation (Kripke et al., 1978) | Circadian | Adler phase equation | A 23.5 h clock beats against the day every 47–71 days; lengthening it to 23.8 h restores entrainment | Lithium lengthens period |
| 7. Amygdala–vlPFC circuit | Circuit | Wilson–Cowan excitatory–inhibitory pair | Weak top-down inhibition turns a 3.4-unit response into a 23.6-unit response, then a persistent latch | Lower amygdala excitability |
| 8. Whole-brain network | Brain network, 74 regions | Hopf oscillators on a structural connectome | Reproduces the DMN/SMN tilt (1.134 euthymic, 1.196 depressed, 1.028 manic); predicts network FC, unperturbed-region changes and best stimulation targets | Regional excitability shifts; global stabilisation |
| 9. Triple network | Brain network, SN–CEN–DMN | Competition with adaptation, gated by salience | Depression: DMN dominant 86% of rest, dwell 111 s; mania: 2.4 switches/min | Coupling and threshold changes |

### 7.1 Model 1: van der Pol oscillator with treatment (Daugherty et al., 2009)

```latex
\ddot{x} - \alpha\dot{x} + \omega^2 x - \beta x^2 \dot{x} = \gamma x^4 \dot{x}, \qquad A^2 = -\frac{\beta}{\gamma} \pm \frac{1}{\gamma}\sqrt{\beta^2 - 8\alpha\gamma}
```

Mood x oscillates on a limit cycle. Untreated (α = 0.36, β = −100, ω = 5, γ = 0) the amplitude is 2√(α/|β|) = 0.120. The treatment term (α = 0.10, γ = 5000) creates a small stable cycle (A = 0.067) inside an unstable one (A = 0.188). The simulation matches both analytic amplitudes. The weakness is visible too: any perturbation beyond the unstable cycle grows without bound, so "treatment" is fragile in this model.

&#91;image: Figure M1. van der Pol oscillator with treatment term\]

**Figure M1.** Time series and phase portraits, untreated and treated.

### 7.2 Model 2: mania–depression switch with slow feedback (Goldbeter, 2011)

```latex
\begin{aligned}
\dot M &= V_M \frac{K_{i1}^2}{K_{i1}^2 + D^2}\,\frac{K_{i3}}{K_{i3} + F_M} - k_M \frac{M}{K_2 + M}, &\quad \dot F_M &= k_{c1}\frac{M}{K_{f1}+M} - k_{c2} F_M\\
\dot D &= V_D \frac{K_{i2}^2}{K_{i2}^2 + M^2}\,\frac{K_{i4}}{K_{i4} + F_D} - k_D \frac{D}{K_4 + D}, &\quad \dot F_D &= k_{c3}\frac{D}{K_{f2}+D} - k_{c4} F_D
\end{aligned}
```

Parameters follow Goldbeter's bipolar regime as reported by Pavlidis et al. (2024): V\_D = 1.2, K\_i1 = 0.33, K\_i2 = 0.35, K\_i3 = 0.6, K\_i4 = 0.4, K\_2 = K\_4 = 0.5, k\_M = k\_D = 1, k\_c1 = k\_c2 = 0.04, k\_c3 = k\_c4 = 0.01, K\_f1 = K\_f2 = 0.8. With the slow variables frozen, the M–D pair is a bistable switch; the slow inhibitors then erase whichever state is occupied, producing alternation.

- At V\_M = 1.0 the model produces one manic and one depressive episode every \~310 time units, with a small-amplitude oscillation between episodes: a mixed-mode pattern that Pavlidis et al. relate to mixed states.
- Sweeping V\_M (the drive to mania; an antidepressant-like increase) gives stable depression below 0.996, cycling from 0.996 to 1.128, and stable mania above. The share of time with M > D climbs from 0% to 100% across the cycling window, reproducing antidepressant-induced switching.

&#91;image: Figure M2. Goldbeter model: episodes, slow feedback, orbit diagram and share of manic time\]

&#91;image: Figure M2b. Nullclines of the fast mania-depression subsystem\]

**Figure M2.** Episode time series, slow variables, orbit diagram and share of manic time. **Figure M2b.** Nullclines of the fast M–D subsystem with the slow inhibitors held fixed.

### 7.3 Model 3: noisy relaxation oscillator (after Bonsall et al., 2015)

```latex
dx = b\left(y + x - \tfrac{x^3}{3}\right)dt + \sigma\, dW_t, \qquad dy = -\frac{x - a}{b}\,dt
```

The fixed point x = a is stable when |a| > 1 and oscillates when |a| < 1. With b = 8: a = 0.7 cycles regularly; a = 1.15 without noise sits at euthymia; a = 1.15 with σ = 0.25 shows irregular, noise-triggered episodes. Bonsall et al. fitted this structure by maximum likelihood to weekly QIDS-SR scores and classified people as stable or oscillating, which this simulation illustrates.

&#91;image: Figure M3. Noisy relaxation oscillator\]

**Figure M3.** Regular cycling, stability, and noise-triggered episodes.

### 7.4 Model 4: activation switch and critical slowing down

```latex
dx = \left(s + \frac{x^n}{1 + x^n} - d\,x\right)dt + \sigma\, dW_t, \qquad d = 0.5,\ \sigma = 0.035
```

This simplified version of the Steinacher and Wright (2013) behavioural-activation model keeps their central result. With n = 1 there is a single equilibrium; with n = 2 or 4 a fold bifurcation creates bistability and hysteresis (for n = 4 the low state disappears at s\* = 0.192). A slow rise in drive (sleep loss, stress, reward cues) pushes the system through the fold. Before the jump, lag-1 autocorrelation and standard deviation rise (Kendall τ = 0.57 and 0.71): the early-warning signals that Bos et al. (2022) tested in patient diaries.

&#91;image: Figure M4. Activation switch, bistability and early-warning signals\]

**Figure M4.** Bifurcation diagram, potentials, critical transition and early-warning signals.

### 7.5 Model 5: mood-biased reward learning (Eldar & Niv, 2015; Mason et al., 2017)

```latex
p_t = r_t f^{m_t},\quad \delta_t = p_t - v_t,\quad v_{t+1} = v_t + \eta_v \delta_t,\quad h_{t+1} = h_t + \eta_h(\delta_t - h_t),\quad m_t = \tanh h_t
```

Linearising around v = r, h = 0 gives a closed-form onset of oscillation (a Neimark–Sacker bifurcation):

```latex
\ln f^{*} = \frac{1 - (1-\eta_v)(1-\eta_h)}{\eta_h\, r} \;\Rightarrow\; f^{*} = e^{0.19} = 1.209 \quad (\eta_v = \eta_h = 0.1,\ r = 10)
```

- With constant reward, f = 1 settles, f = 1.2 rings slowly just below onset (Eldar and Niv reported oscillation at 1.2 with the same learning rates), and f = 1.5 swings between the bounds.
- With noisy rewards (sd 3), the share of trials in remission (|m| < 0.5) falls from 71% at f = 1 to 5% at f = 2.5, while severe states (|m| > 0.9) rise from 0% to 84%. This reproduces Mason et al.'s claim that stronger mood bias gives more severe episodes and less remission.

&#91;image: Figure M5. Mood-biased reward learning\]

**Figure M5.** Mood trajectories, bifurcation in f, remission versus severity, and example runs.

### 7.6 Model 6: circadian beat hypothesis (after Kripke et al., 1978)

```latex
\dot\varphi = \Delta\omega - K\sin\varphi, \qquad T_{\text{slip}} = \frac{2\pi}{\sqrt{\Delta\omega^2 - K^2}}\ \ (|\Delta\omega| > K)
```

φ is the phase difference between an endogenous clock of period τ and the 24-h zeitgeber; K is the strength of entrainment (light, social rhythms). With τ = 23.5 h, misalignment recurs every 47 days without coupling and every 71 days with K = 0.10. Above τ = 23.62 h the clock locks to the day. Lengthening τ to 23.8 h, as lithium does, abolishes the slow cycle; so does stronger coupling, the logic of social rhythm therapy.

&#91;image: Figure M6. Circadian beat model\]

**Figure M6.** Phase-slip cycles and slip period as a function of clock period and coupling.

### 7.7 Model 7: amygdala–vlPFC circuit

```latex
\tau_A \dot A = -A + (1-A)\,S(w_{AA}A - w_{PA}P + I(t)), \qquad \tau_P \dot P = -P + (1-P)\,S(w_{AP}A)
```

The amygdala population A excites the vlPFC population P, which inhibits A. A brief emotional stimulus (amplitude 2.5 for 2 time units) produces a response lasting 3.4 time units with intact control (w\_PA = 12), 5.7 at w\_PA = 5 and 23.6 at w\_PA = 3; below w\_PA = 3.0 the circuit latches into a persistent high state. Lowering amygdala self-excitation from 12 to 10 (a lithium-like reduction in excitability) moves the latch threshold down to w\_PA = 1.2. This is the fronto-limbic model of Section 3 written as dynamics: weak regulation first prolongs emotion, then makes it bistable.

&#91;image: Figure M7. Amygdala-vlPFC circuit\]

**Figure M7.** Amygdala responses for four levels of prefrontal control, and response duration versus top-down weight.

### 7.8 Model 8: whole-brain network model

Each of 74 regions of the Regional-Map connectome distributed with The Virtual Brain (CoCoMac-derived weights, symmetrised, mean degree 1) is a Stuart–Landau oscillator near its Hopf bifurcation, the standard whole-brain model of resting fMRI (Deco et al., 2017). Regions are grouped into DMN (PCC, retrosplenial, precuneus, mPFC, dmPFC, inferior parietal, hippocampus, parahippocampal), SN (dACC, anterior insula), CEN (dlPFC, vlPFC, centrolateral PFC, intraparietal, superior parietal, FEF), SMN (M1, S1, S2, premotor, SMA, posterior insula) and limbic (sgACC, amygdala, OFC, temporal pole).

```latex
\dot z_j = (a_j + i\omega_j) z_j - |z_j|^2 z_j + G\sum_k C_{jk}(z_k - z_j) + \beta\,\eta_j(t), \qquad a_j = a_0 + \kappa\,[\,D\,u^{\text{dep}}_j + M\,u^{\text{man}}_j\,]
```

With G = 0.7, a₀ = −0.02, β = 0.02 and κ = 0.1, mean functional connectivity (FC) is 0.224, in the empirical range. The mood signatures u (inputs) come from the literature: in depression sgACC, amygdala and DMN core up, dlPFC and SMN down; in mania OFC, amygdala, SMN and SN up, vlPFC and DMN down. Everything else is output. Covariances come from the exact linear approximation (a Lyapunov equation); time series from stochastic simulation.

- **Martino tilt reproduced.** The DMN/SMN variability ratio is 1.134 euthymic, 1.196 depressed and 1.028 manic.
- **Propagation to unperturbed regions.** In mania, dACC variability rises 16%, dlPFC 11% and intraparietal cortex 11.5%, although none was perturbed directly. The connectome carries the change.
- **Network FC prediction.** Depression raises FC slightly everywhere, most for limbic–DMN coupling (+0.025). Mania raises FC by 0.07–0.10 across all networks: a testable prediction of global hypersynchrony in mania.
- **Multiscale coupling.** Driving a(t) with the Goldbeter cycle (Model 2) makes the DMN/SMN ratio swing between 1.04 and 1.19 and sgACC–dlPFC FC between 0.30 and 0.36, peaking at manic onset.
- **Virtual stimulation screen.** Shifting each bilateral region's excitability by ±0.08 and scoring restoration of the euthymic FC and variability pattern: in depression the best single targets are inhibition of amygdala (51%), sgACC (43%) and mPFC (42%), consistent with sgACC deep brain stimulation. In mania, global stabilisation (lithium-like) is best (43%), followed by inhibiting sensorimotor cortex or OFC (29–31%). Exciting dlPFC worsens the depressed pattern (−64%), because the model has no long-range inhibitory projections: it cannot capture how left-dlPFC rTMS suppresses sgACC. That is the most important extension for a next version (Section 8).

&#91;image: Figure M8a. Whole-brain model: network variability, DMN/SMN ratio, FC changes and region-level predictions\]

&#91;image: Figure M8b. Simulated BOLD-like signals in each mood state\]

&#91;image: Figure M8c. Network markers across a mood cycle driven by the Goldbeter model\]

&#91;image: Figure M8d. Virtual stimulation screen\]

**Figure M8a.** Network variability, DMN/SMN ratio, network FC changes and region-level predictions. **Figure M8b.** Simulated BOLD-like signals of sgACC, dACC, dlPFC, PCC and M1 in each state. **Figure M8c.** Network markers across a mood cycle driven by Model 2. **Figure M8d.** Virtual stimulation screen.

### 7.9 Model 9: triple-network switching model

```latex
\begin{aligned}
\tau \dot C &= -C + F\!\left(I_C + I_{\text{task}} - \beta D + w_{SC} S - g\,a_C + \xi_C\right), &\quad \tau_a \dot a_C &= -a_C + C\\
\tau \dot D &= -D + F\!\left(I_D - \beta C - w_{SD} S + w_{GD}\, G - g\,a_D + \xi_D\right), &\quad \tau_a \dot a_D &= -a_D + D
\end{aligned}
```

CEN (C) and DMN (D) inhibit each other and slowly adapt, so noise makes them alternate. The salience network S responds to salient events above a threshold and pushes the brain towards CEN; sgACC (G) is driven by and drives the DMN. Depression is modelled as stronger sgACC→DMN drive (w\_GD 0.3 → 0.5), more sgACC input and weaker SN→DMN suppression; mania as a lower salience threshold (0.8 → 0.45), higher salience gain (1.0 → 1.4), stronger SN→CEN drive (0.6 → 0.8) and faster adaptation (τ\_a 20 → 10 s).

| State | DMN-dominant share of rest | Switches per minute | Median DMN dwell (s) | DMN intrusions during a task |
| --- | --- | --- | --- | --- |
| Euthymic | 53% | 1.4 | 42 | 0.1% of task time |
| Depressed | 86% | 0.5 | 111 | 20.5% |
| Manic | 50% | 2.4 | 26 | 0.0% |

Depression locks the brain into long DMN states and lets the DMN intrude on tasks, matching rumination and the failure to suppress the DMN reported in depression. Mania keeps the balance but makes switching nearly twice as fast, a network account of distractibility and racing thoughts.

&#91;image: Figure M9. Triple-network switching model\]

**Figure M9.** Network activity in each state, dwell-time distributions, switching rate and task intrusions.

### 7.10 Testable predictions

1. Resting-state DMN/SMN variability should follow the slow mood trajectory within individuals scanned repeatedly, not just differ between groups (Models 8 + 2).
2. Global functional connectivity and dACC and dlPFC variability should rise in mania even where task activation is reduced (Model 8).
3. Dynamic-FC analyses should show longer DMN-state dwell times in bipolar depression and faster state switching in mania (Model 9).
4. Rising autocorrelation in daily activation or mood ratings should precede manic switches more reliably in patients whose dynamics are bistable rather than oscillatory (Models 3 and 4).
5. Individual mood-bias estimates from reward tasks should predict time in remission (Model 5).
6. Lithium response should be larger in people whose circadian period is short or poorly entrained (Model 6).

### 7.11 Code and data

- **bd\_models.py**: Models 1–7 and their figures (about 1 minute on a laptop).
- **bd\_network\_models.py**: Models 8–9, the multiscale coupling and the stimulation screen (about 20 seconds).
- **bd\_brain\_figures.py**: Figures B1–B3.
- **Data**: the connectome is The Virtual Brain's connectivity\_76 dataset (tvb-data repository); ENIGMA effect sizes come from the ENIGMA Toolbox summary statistics (Larivière et al., 2021).
- Requirements: Python 3 with numpy, scipy, matplotlib and nilearn.

## 8. Open problems and research directions

The central gap is between models with mechanism and data with dynamics: the network models here have identifiable brain variables but are not yet fitted to any individual, while the data-driven models fit individuals but have no brain variables. Closing it needs the following.

1. **Add inhibition between regions.** Replace the Hopf nodes with excitatory–inhibitory neural masses whose long-range input reaches inhibitory populations, so that prefrontal regions can suppress amygdala and sgACC. Without this, no model can explain why left-dlPFC rTMS helps depression (Model 8's main failure).
2. **Use a human connectome with the missing nodes.** The 74-region connectome lacks striatum, VTA, thalamus and SCN. A diffusion-MRI connectome (for example from the Human Connectome Project) with these subcortical nodes would let the reward and circadian circuits enter the network model directly.
3. **Fit individuals.** Combine dense mood and activity sampling (smartphone diaries, actigraphy) with repeated resting-state fMRI across mood states, and invert the models with Bayesian methods to obtain personal parameters: a "digital twin" of each patient's mood system.
4. **Estimate the slow–fast coupling.** Model 8 + 2 assumes that mood state changes regional excitability linearly. Whether that is true, and on what time scale, is unknown and measurable with repeated scanning.
5. **Use genetics to set microcircuit parameters.** GWAS points to GABAergic interneurons and medium spiny neurons; neurons derived from patients' stem cells are hyperexcitable, and lithium normalises this only in lithium responders (Mertens et al., 2015). Such data could constrain excitation–inhibition parameters in the network models.
6. **Make early warnings specific.** Univariate early-warning signals give many false alarms. Multivariate and network-based indicators (for example rising synchrony between DMN and limbic regions predicted by Model 8) are untested.
7. **Model the subtypes.** Bipolar I versus II, rapid cycling and mixed states may correspond to different regions of one parameter space, which can be mapped with the bifurcation tools used here.
8. **Adopt validity standards.** Report face, predictive and construct validity for every model, as proposed by Nunes et al. (2022).

## 9. Reading list

A path through the field in roughly the order to read it; full details are in Section 10.

**Overviews**

- Vieta et al. (2018), *Bipolar disorders*, Nature Reviews Disease Primers: the standard primer on clinical features, epidemiology, biology and treatment.
- McIntyre et al. (2020), *Bipolar disorders*, The Lancet: a clinical update that complements the primer.
- Harrison, Geddes & Tunbridge (2018), *The emerging neurobiology of bipolar disorder*, Trends in Neurosciences: how genetics, cell biology and imaging fit together.

**Circuits and imaging**

- [Phillips & Swartz (2014)](https://doi.org/10.1176/appi.ajp.2014.13081008): the emotion-regulation and reward circuit model, with a research road map.
- Strakowski et al. (2012): consensus functional neuroanatomy, focused on the ventrolateral prefrontal–amygdala network.
- [Hibar et al. (2016)](https://doi.org/10.1038/mp.2015.227) and [Hibar et al. (2018)](https://doi.org/10.1038/mp.2017.73): ENIGMA subcortical and cortical mega-analyses; [Favre et al. (2019)](https://doi.org/10.1038/s41386-019-0485-6) for white matter.
- [Martino et al. (2016)](https://doi.org/10.1073/pnas.1517558113): DMN versus sensorimotor variability as a state marker; the target for network models.
- [Cotovio et al. (2020)](https://doi.org/10.1172/JCI136096): lesion network mapping of mania; a model of how to locate a symptom in a network.

**Genes, molecules and rhythms**

- [O'Connell et al. (2025)](https://doi.org/10.1038/s41586-024-08468-9): 298 risk loci and the cell types they implicate.
- [Ashok et al. (2017)](https://doi.org/10.1038/mp.2017.16): the dopamine hypothesis reviewed against PET, post-mortem and pharmacology.
- [Malhi et al. (2013)](https://doi.org/10.1007/s40263-013-0039-0): how lithium might work, from ions to brain structure.
- [Roybal et al. (2007)](https://doi.org/10.1073/pnas.0609625104) and McClung (2007): the clock–dopamine link in mania.
- [Wehr, Sack & Rosenthal (1987)](https://doi.org/10.1176/ajp.144.2.201): sleep loss as a final common pathway to mania.

**Dynamical and computational models**

- [Nunes et al. (2022)](https://doi.org/10.1038/s41398-022-02194-4): critical appraisal of 26 dynamical models; read first.
- [Goldbeter (2011)](https://doi.org/10.1016/j.pbiomolbio.2010.11.007) with [Pavlidis et al. (2024)](https://doi.org/10.1007/s11571-022-09900-4): the switch-with-feedback model and its multiple-time-scale analysis.
- [Bonsall et al. (2015)](https://doi.org/10.1098/rsif.2015.0670): fitting noisy relaxation oscillators to patient mood data.
- [Steinacher & Wright (2013)](https://doi.org/10.1371/journal.pone.0063345): bipolarity as multistability of behavioural activation.
- [Eldar & Niv (2015)](https://doi.org/10.1038/ncomms7149), [Eldar et al. (2016)](https://doi.org/10.1016/j.tics.2015.07.010) and [Mason et al. (2017)](https://doi.org/10.1001/jamapsychiatry.2017.3163): mood and reward learning as a feedback loop.
- [Huber et al. (1999)](<https://doi.org/10.1016/S0006-3223(98)00311-4>): kindling as a dynamical process.
- [Bos et al. (2022)](https://doi.org/10.1186/s40345-022-00258-4) with Scheffer et al. (2009): early-warning signals, theory and a first test in BD.
- Daugherty et al. (2009; [arXiv nlin/0311032](https://arxiv.org/abs/nlin/0311032)): the first oscillator models; short and readable.

**Network neuroscience methods**

- Deco et al. (2017): the Hopf whole-brain model used in Model 8.
- Menon (2011) and [Seeley et al. (2007)](https://doi.org/10.1523/JNEUROSCI.5587-06.2007): the triple-network model behind Model 9.
- Sanz Leon et al. (2013) and Larivière et al. (2021): The Virtual Brain and the ENIGMA Toolbox, the two resources this report's code draws on.

**Treatment**

- [Yatham et al. (2018)](https://doi.org/10.1111/bdi.12609): CANMAT/ISBD guidelines.
- Geddes et al. (2010), BALANCE: lithium versus valproate for relapse prevention.
- Gottlieb et al. (2019): chronotherapy recommendations.

## 10. References

Links go to the publisher DOI where available. Sources opened while preparing this report are marked †.

- Alexander GE, DeLong MR, Strick PL (1986). Parallel organization of functionally segregated circuits linking basal ganglia and cortex. *Annu Rev Neurosci* 9:357–381.
- Alloy LB, Olino T, Freed RD, Nusslock R (2016). Role of reward sensitivity and processing in major depressive and bipolar spectrum disorders. *Behav Ther* 47:600–621.
- † Ashok AH, Marques TR, Jauhar S, Nour MM, Goodwin GM, Young AH, Howes OD (2017). The dopamine hypothesis of bipolar affective disorder: the state of the art and implications for treatment. *Mol Psychiatry* 22:666–679. [doi:10.1038/mp.2017.16](https://doi.org/10.1038/mp.2017.16)
- Bayani A, Hadaeghi F, Jafari S, Murray G (2017). Critical slowing down as an early warning of transitions in episodes of bipolar disorder: a simulation study based on a computational model of circadian activity rhythms. *Chronobiol Int* 34:235–245.
- Berk M, Kapczinski F, Andreazza AC, et al. (2011). Pathways underlying neuroprogression in bipolar disorder: focus on inflammation, oxidative stress and neurotrophic factors. *Neurosci Biobehav Rev* 35:804–817.
- Berridge MJ, Downes CP, Hanley MR (1989). Neural and developmental actions of lithium: a unifying hypothesis. *Cell* 59:411–419.
- Biswal B, Yetkin FZ, Haughton VM, Hyde JS (1995). Functional connectivity in the motor cortex of resting human brain using echo-planar MRI. *Magn Reson Med* 34:537–541.
- Bonsall MB, Wallace-Hadrill SMA, Geddes JR, Goodwin GM, Holmes EA (2012). Nonlinear time-series approaches in characterizing mood stability and mood instability in bipolar disorder. *Proc R Soc B* 279:916–924.
- † Bonsall MB, Geddes JR, Goodwin GM, Holmes EA (2015). Bipolar disorder dynamics: affective instabilities, relaxation oscillations and noise. *J R Soc Interface* 12:20150670. [doi:10.1098/rsif.2015.0670](https://doi.org/10.1098/rsif.2015.0670)
- † Bos FM, Schreuder MJ, George SV, Doornbos B, Bruggeman R, van der Krieke L, Haarman BCM, Wichers M, Snippe E (2022). Anticipating manic and depressive transitions in patients with bipolar disorder using early warning signals. *Int J Bipolar Disord* 10:12. [doi:10.1186/s40345-022-00258-4](https://doi.org/10.1186/s40345-022-00258-4)
- Bush G, Luu P, Posner MI (2000). Cognitive and emotional influences in anterior cingulate cortex. *Trends Cogn Sci* 4:215–222.
- Cade JFJ (1949). Lithium salts in the treatment of psychotic excitement. *Med J Aust* 2:349–352.
- † Chan JKN, Tong CHY, Wong CSM, Chen EYH, Chang WC (2022). Life expectancy and years of potential life lost in bipolar disorder: systematic review and meta-analysis. *Br J Psychiatry* 221. [doi:10.1192/bjp.2022.19](https://doi.org/10.1192/bjp.2022.19)
- Chang SS, Chou T (2018). A dynamical bifurcation model of bipolar disorder based on learned expectation and asymmetry in mood sensitivity. *Comput Psychiatry* 2:205–222.
- Cipriani A, Hawton K, Stockton S, Geddes JR (2013). Lithium in the prevention of suicide in mood disorders: updated systematic review and meta-analysis. *BMJ* 346:f3646.
- Cochran AL, McInnis MG, Forger DB (2016). Data-driven classification of bipolar I disorder from longitudinal course of mood. *Transl Psychiatry* 6:e912.
- Cochran AL, Schultz A, McInnis MG, Forger DB (2017). A comparison of mathematical models of mood in bipolar disorder. In Érdi P, Sen Bhattacharya B, Cochran AL (eds), *Computational Neurology and Psychiatry*. Springer, 315–341.
- † Cotovio G, Talmasov D, Barahona-Corrêa JB, Hsu J, Senova S, Ribeiro R, et al., Fox MD (2020). Mapping mania symptoms based on focal brain damage. *J Clin Invest* 130:5209–5222. [doi:10.1172/JCI136096](https://doi.org/10.1172/JCI136096)
- Craig AD (2009). How do you feel — now? The anterior insula and human awareness. *Nat Rev Neurosci* 10:59–70.
- † Daugherty D, Roque-Urrea T, Urrea-Roque J, Snyder J, Wirkus S, Porter MA (2009). Mathematical models of bipolar disorder. *Commun Nonlinear Sci Numer Simul* 14:2897–2908. [arXiv:nlin/0311032](https://arxiv.org/abs/nlin/0311032)
- Deco G, Kringelbach ML, Jirsa VK, Ritter P (2017). The dynamics of resting fluctuations in the brain: metastability and its dynamical cortical core. *Sci Rep* 7:3095.
- Diazgranados N, Ibrahim L, Brutsche NE, et al. (2010). A randomized add-on trial of an N-methyl-D-aspartate antagonist in treatment-resistant bipolar depression. *Arch Gen Psychiatry* 67:793–802.
- † Drevets WC, Price JL, Simpson JR, Todd RD, Reich T, Vannier M, Raichle ME (1997). Subgenual prefrontal cortex abnormalities in mood disorders. *Nature* 386:824–827. [doi:10.1038/386824a0](https://doi.org/10.1038/386824a0)
- † Drevets WC, Savitz J, Trimble M (2008). The subgenual anterior cingulate cortex in mood disorders. *CNS Spectr* 13:663–681.
- † Eldar E, Niv Y (2015). Interaction between emotional state and learning underlies mood instability. *Nat Commun* 6:6149. [doi:10.1038/ncomms7149](https://doi.org/10.1038/ncomms7149)
- † Eldar E, Rutledge RB, Dolan RJ, Niv Y (2016). Mood as representation of momentum. *Trends Cogn Sci* 20:15–24. [doi:10.1016/j.tics.2015.07.010](https://doi.org/10.1016/j.tics.2015.07.010)
- † Favre P, Pauling M, Stout J, et al. (2019). Widespread white matter microstructural abnormalities in bipolar disorder: evidence from mega- and meta-analyses across 3033 individuals. *Neuropsychopharmacology* 44:2285–2293. [doi:10.1038/s41386-019-0485-6](https://doi.org/10.1038/s41386-019-0485-6)
- Frank E, Kupfer DJ, Thase ME, et al. (2005). Two-year outcomes for interpersonal and social rhythm therapy in individuals with bipolar I disorder. *Arch Gen Psychiatry* 62:996–1004.
- Frank TD (2013). A limit cycle oscillator model for cycling mood variations of bipolar disorder patients derived from cellular biochemical reaction equations. *Commun Nonlinear Sci Numer Simul* 18:2107–2119. [doi:10.1016/j.cnsns.2012.12.037](https://doi.org/10.1016/j.cnsns.2012.12.037)
- Geddes JR, Goodwin GM, Rendell J, et al. (BALANCE investigators) (2010). Lithium plus valproate combination therapy versus monotherapy for relapse prevention in bipolar I disorder (BALANCE): a randomised open-label trial. *Lancet* 375:385–395.
- Goldbeter A (2011). A model for the dynamics of bipolar disorders. *Prog Biophys Mol Biol* 105:119–127. [doi:10.1016/j.pbiomolbio.2010.11.007](https://doi.org/10.1016/j.pbiomolbio.2010.11.007)
- Goldbeter A (2013). Origin of cyclicity in bipolar disorders: a computational approach. *Pharmacopsychiatry* 46(Suppl 1):S44–S52. [doi:10.1055/s-0033-1341502](https://doi.org/10.1055/s-0033-1341502)
- Gottlieb JF, Benedetti F, Geoffroy PA, et al. (2019). The chronotherapeutic treatment of bipolar disorders: a systematic review and practice recommendations from the ISBD task force on chronotherapy and chronobiology. *Bipolar Disord* 21:741–773.
- Gottschalk A, Bauer MS, Whybrow PC (1995). Evidence of chaotic mood variation in bipolar disorder. *Arch Gen Psychiatry* 52:947–959.
- Greicius MD, Krasnow B, Reiss AL, Menon V (2003). Functional connectivity in the resting brain: a network analysis of the default mode hypothesis. *PNAS* 100:253–258.
- Hadaeghi F, Hashemi Golpayegani MR, Gharibzadeh S (2013). What is the mathematical description of the treated mood pattern in bipolar disorder? *Front Comput Neurosci* 7:106. [doi:10.3389/fncom.2013.00106](https://doi.org/10.3389/fncom.2013.00106)
- Hallahan B, Newell J, Soares JC, et al. (2011). Structural magnetic resonance imaging in bipolar disorder: an international collaborative mega-analysis of individual adult patient data. *Biol Psychiatry* 69:326–335.
- Harrison PJ, Geddes JR, Tunbridge EM (2018). The emerging neurobiology of bipolar disorder. *Trends Neurosci* 41:18–30.
- † Hibar DP, Westlye LT, van Erp TGM, et al. (2016). Subcortical volumetric abnormalities in bipolar disorder. *Mol Psychiatry* 21:1710–1716. [doi:10.1038/mp.2015.227](https://doi.org/10.1038/mp.2015.227)
- † Hibar DP, Westlye LT, Doan NT, et al. (2018). Cortical abnormalities in bipolar disorder: an MRI analysis of 6503 individuals from the ENIGMA Bipolar Disorder Working Group. *Mol Psychiatry* 23:932–942. [doi:10.1038/mp.2017.73](https://doi.org/10.1038/mp.2017.73)
- Holtzheimer PE, Kelley ME, Gross RE, et al. (2012). Subcallosal cingulate deep brain stimulation for treatment-resistant unipolar and bipolar depression. *Arch Gen Psychiatry* 69:150–158.
- Hou L, Heilbronner U, Degenhardt F, et al. (2016). Genetic variants associated with response to lithium treatment in bipolar disorder: a genome-wide association study. *Lancet* 387:1085–1093.
- Huber MT, Braun HA, Krieg JC (1999). Consequences of deterministic and random dynamics for the course of affective disorders. *Biol Psychiatry* 46:256–262. [doi:10.1016/S0006-3223(98)00311-4](<https://doi.org/10.1016/S0006-3223(98)00311-4>)
- Huber MT, Braun HA, Krieg JC (2000). Effects of noise on different disease states of recurrent affective disorders. *Biol Psychiatry* 47:634–642.
- Judd LL, Akiskal HS, Schettler PJ, et al. (2002). The long-term natural history of the weekly symptomatic status of bipolar I disorder. *Arch Gen Psychiatry* 59:530–537.
- Kato T (2007). Mitochondrial dysfunction as the molecular basis of bipolar disorder: therapeutic implications. *CNS Drugs* 21:1–11.
- Klein PS, Melton DA (1996). A molecular mechanism for the effect of lithium on development. *PNAS* 93:8455–8459.
- Kötter R, Wanke E (2005). Mapping brains without coordinates. *Phil Trans R Soc B* 360:751–766.
- † Kripke DF, Mullaney DJ, Atkinson M, Wolf S (1978). Circadian rhythm disorders in manic-depressives. *Biol Psychiatry* 13:335–351.
- Larivière S, Paquola C, Park B-y, et al. (2021). The ENIGMA Toolbox: multiscale neural contextualization of multisite neuroimaging datasets. *Nat Methods* 18:698–700.
- † Malhi GS, Tanious M, Das P, Coulston CM, Berk M (2013). Potential mechanisms of action of lithium in bipolar disorder: current understanding. *CNS Drugs* 27:135–153. [doi:10.1007/s40263-013-0039-0](https://doi.org/10.1007/s40263-013-0039-0)
- † Martino M, Magioncalda P, Huang Z, Conio B, Piaggio N, Duncan NW, et al., Northoff G (2016). Contrasting variability patterns in the default mode and sensorimotor networks balance in bipolar depression and mania. *PNAS* 113:4824–4829. [doi:10.1073/pnas.1517558113](https://doi.org/10.1073/pnas.1517558113)
- † Mason L, Eldar E, Rutledge RB (2017). Mood instability and reward dysregulation — a neurocomputational model of bipolar disorder. *JAMA Psychiatry* 74:1275–1276. [doi:10.1001/jamapsychiatry.2017.3163](https://doi.org/10.1001/jamapsychiatry.2017.3163)
- Mayberg HS, Lozano AM, Voon V, et al. (2005). Deep brain stimulation for treatment-resistant depression. *Neuron* 45:651–660.
- McClung CA (2007). Circadian genes, rhythms and the biology of mood disorders. *Pharmacol Ther* 114:222–232.
- McIntyre RS, Berk M, Brietzke E, et al. (2020). Bipolar disorders. *Lancet* 396:1841–1856.
- Menon V (2011). Large-scale brain networks and psychopathology: a unifying triple network model. *Trends Cogn Sci* 15:483–506.
- † Merikangas KR, Jin R, He J-P, et al. (2011). Prevalence and correlates of bipolar spectrum disorder in the World Mental Health Survey Initiative. *Arch Gen Psychiatry* 68:241–251. [doi:10.1001/archgenpsychiatry.2011.12](https://doi.org/10.1001/archgenpsychiatry.2011.12)
- Mertens J, Wang Q-W, Kim Y, et al. (2015). Differential responses to lithium in hyperexcitable neurons from patients with bipolar disorder. *Nature* 527:95–99.
- Miklowitz DJ, Efthimiou O, Furukawa TA, et al. (2021). Adjunctive psychotherapy for bipolar disorder: a systematic review and component network meta-analysis. *JAMA Psychiatry* 78:141–150.
- † Moningka H, Mason L (2024). Misperceiving momentum: computational mechanisms of biased striatal reward prediction errors in bipolar disorder. *Biol Psychiatry Glob Open Sci* 4:100330.
- Moore GJ, Bebchuk JM, Wilds IB, Chen G, Manji HK (2000). Lithium-induced increase in human brain grey matter. *Lancet* 356:1241–1242.
- Moore PJ, Little MA, McSharry PE, Goodwin GM, Geddes JR (2014). Mood dynamics in bipolar disorder. *Int J Bipolar Disord* 2:11.
- Mullins N, Forstner AJ, O'Connell KS, et al. (2021). Genome-wide association study of more than 40,000 bipolar disorder cases provides new insights into the underlying biology. *Nat Genet* 53:817–829.
- Nana L (2009). Bifurcation analysis of parametrically excited bipolar disorder model. *Commun Nonlinear Sci Numer Simul* 14:351–360.
- † Nunes A, Singh S, Allman J, Becker S, Ortiz A, Trappenberg T, Alda M (2022). A critical evaluation of dynamical systems models of bipolar disorder. *Transl Psychiatry* 12:416. [doi:10.1038/s41398-022-02194-4](https://doi.org/10.1038/s41398-022-02194-4)
- † O'Connell KS, Koromina M, van der Veen T, et al. (2025). Genomics yields biological and phenotypic insights into bipolar disorder. *Nature* 639:968–975. [doi:10.1038/s41586-024-08468-9](https://doi.org/10.1038/s41586-024-08468-9)
- Oltedal L, Narr KL, Abbott C, et al. (2018). Volume of the human hippocampus and clinical response following electroconvulsive therapy. *Biol Psychiatry* 84:574–581.
- Ortiz A, Bradler K, Garnham J, Slaney C, Alda M (2015). Nonlinear dynamics of mood regulation in bipolar disorder. *Bipolar Disord* 17:139–149. [doi:10.1111/bdi.12246](https://doi.org/10.1111/bdi.12246)
- † Pavlidis E, Campillo F, Goldbeter A, Desroches M (2024). Multiple-timescale dynamics, mixed mode oscillations and mixed affective states in a model of bipolar disorder. *Cogn Neurodyn* 18:3239–3257. [doi:10.1007/s11571-022-09900-4](https://doi.org/10.1007/s11571-022-09900-4)
- Phiel CJ, Zhang F, Huang EY, Guenther MG, Lazar MA, Klein PS (2001). Histone deacetylase is a direct target of valproic acid, a potent anticonvulsant, mood stabilizer, and teratogen. *J Biol Chem* 276:36734–36741.
- † Phillips ML, Swartz HA (2014). A critical appraisal of neuroimaging studies of bipolar disorder: toward a new conceptualization of underlying neural circuitry and a road map for future research. *Am J Psychiatry* 171:829–843. [doi:10.1176/appi.ajp.2014.13081008](https://doi.org/10.1176/appi.ajp.2014.13081008)
- Post RM (1992). Transduction of psychosocial stress into the neurobiology of recurrent affective disorder. *Am J Psychiatry* 149:999–1010.
- Raichle ME, MacLeod AM, Snyder AZ, Powers WJ, Gusnard DA, Shulman GL (2001). A default mode of brain function. *PNAS* 98:676–682.
- † Roybal K, Theobold D, Graham A, et al., McClung CA (2007). Mania-like behavior induced by disruption of CLOCK. *PNAS* 104:6406–6411. [doi:10.1073/pnas.0609625104](https://doi.org/10.1073/pnas.0609625104)
- Sanz Leon P, Knock SA, Woodman MM, et al. (2013). The Virtual Brain: a simulator of primate brain network dynamics. *Front Neuroinform* 7:10.
- Scheffer M, Bascompte J, Brock WA, et al. (2009). Early-warning signals for critical transitions. *Nature* 461:53–59.
- Schmahmann JD, Sherman JC (1998). The cerebellar cognitive affective syndrome. *Brain* 121:561–579.
- Schultz W, Dayan P, Montague PR (1997). A neural substrate of prediction and reward. *Science* 275:1593–1599.
- Seeley WW, Menon V, Schatzberg AF, et al. (2007). Dissociable intrinsic connectivity networks for salience processing and executive control. *J Neurosci* 27:2349–2356. [doi:10.1523/JNEUROSCI.5587-06.2007](https://doi.org/10.1523/JNEUROSCI.5587-06.2007)
- Sridharan D, Levitin DJ, Menon V (2008). A critical role for the right fronto-insular cortex in switching between central-executive and default-mode networks. *PNAS* 105:12569–12574.
- † Steinacher A, Wright KA (2013). Relating the bipolar spectrum to dysregulation of behavioural activation: a perspective from dynamical modelling. *PLoS One* 8:e63345. [doi:10.1371/journal.pone.0063345](https://doi.org/10.1371/journal.pone.0063345)
- Strakowski SM, Adler CM, Almeida J, et al. (2012). The functional neuroanatomy of bipolar disorder: a consensus model. *Bipolar Disord* 14:313–325.
- Townsend J, Altshuler LL (2012). Emotion processing and regulation in bipolar disorder: a review. *Bipolar Disord* 14:326–339.
- Urošević S, Abramson LY, Harmon-Jones E, Alloy LB (2008). Dysregulation of the behavioral approach system (BAS) in bipolar spectrum disorders: review of theory and evidence. *Clin Psychol Rev* 28:1188–1205. [doi:10.1016/j.cpr.2008.04.004](https://doi.org/10.1016/j.cpr.2008.04.004)
- van de Leemput IA, Wichers M, Cramer AOJ, et al. (2014). Critical slowing down as early warning for the onset and termination of depression. *PNAS* 111:87–92.
- Vieta E, Berk M, Schulze TG, et al. (2018). Bipolar disorders. *Nat Rev Dis Primers* 4:18008.
- † Wehr TA, Sack DA, Rosenthal NE (1987). Sleep reduction as a final common pathway in the genesis of mania. *Am J Psychiatry* 144:201–204. [doi:10.1176/ajp.144.2.201](https://doi.org/10.1176/ajp.144.2.201)
- † Yatham LN, Kennedy SH, Parikh SV, et al. (2018). Canadian Network for Mood and Anxiety Treatments (CANMAT) and International Society for Bipolar Disorders (ISBD) 2018 guidelines for the management of patients with bipolar disorder. *Bipolar Disord* 20:97–170. [doi:10.1111/bdi.12609](https://doi.org/10.1111/bdi.12609)

**Historical sources cited in Sections 1 and 4** (primary works, not re-checked here): Aranzi GC, *De humano foetu* (1587 edition); Reil JC (1809); Burdach KF, *Vom Baue und Leben des Gehirns* (1819–1822); Falret JP (1854) and Baillarger J (1854) on circular insanity; Harlow JM (1848, 1868) on Phineas Gage; Broca P (1861, 1878); Kraepelin E, *Psychiatrie*, 6th ed. (1899); Brodmann K (1909); Jacobsen CF (1935); Papez JW (1937); Klüver H, Bucy PC (1939); MacLean PD (1952); Olds J, Milner P (1954); Weiskrantz L (1956); Leonhard K (1957); Scoville WB, Milner B (1957); Angst J (1966); Perris C (1966); O'Keefe J, Dostrovsky J (1971); Moore RY, Eichler VB (1972); Stephan FK, Zucker I (1972); Bliss TVP, Lømo T (1973); Ralph MR et al. (1990); Damasio AR (1994); Shulman GL et al. (1997); King DP et al. (1997).

**Data and software:** The Virtual Brain connectivity\_76 dataset (tvb-data repository on GitHub); ENIGMA Toolbox bipolar summary statistics and the fsaverage5 Desikan–Killiany mapping (MICA-MNI/ENIGMA on GitHub); nilearn for brain rendering.
