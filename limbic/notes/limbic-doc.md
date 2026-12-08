# The Limbic System Through a Network Lens: Research Overview

Nov 26, 2026 · @Atrin

## Purpose and scope

Research no longer treats the limbic system as one emotional circuit. It now describes a set of overlapping, distributed networks built around medial temporal, cingulate, insular, orbitofrontal and subcortical hubs. Each network supports memory, affect, motivation and bodily regulation together, rather than any one of them alone. This overview traces that shift, focusing on work from 2020 to 2026. Each section is written so it can shrink to one or two paragraphs of an appendix.

- **Covered:** human structural and functional connectivity, network-level accounts of what limbic regions do, dynamics and gradients, computational modeling, and clinical network findings.
- **Covered lightly:** cellular and rodent circuit work, included only where it constrains network models.
- **Using it:** the "Draft appendix text" section gives a ready paragraph and modeling hooks. "Key references" lists the papers worth citing.

## From "limbic system" to limbic networks

The current consensus replaces one "limbic system" with several partially overlapping limbic networks. These are defined by connectivity, not by a fixed anatomical boundary.

The classical account runs from Broca's limbic lobe (1878) to Papez's 1937 circuit, which linked the hippocampus, mammillary bodies, anterior thalamus and cingulate cortex into a loop for emotion. MacLean (1949, 1952) then coined "limbic system" and added the amygdala, septum and orbitofrontal cortex ([Kamali et al., 2023](https://link.springer.com/article/10.1007/s10548-023-00955-y)). Critics have argued for decades that no agreed criteria decide which areas count as limbic, and that the regions involved are not specific to emotion ([LeDoux, 2003](https://rcweb.dartmouth.edu/CANlab/brainstemwiki/lib/exe/fetch.php/ledoux2003emotionalbrainfearamygdalacellularmolecularneurobiology.pdf_%3b)).

The frameworks that replaced it, newest first:

| Framework | Year | Core network claim |
| --- | --- | --- |
| [Dual limbic divisions under active inference](https://www.pubmed.gov/36958794/) (Tucker, Luu et al.) | 2023 | Limbic networks sit at the top of the cortical hierarchy and hold the most general predictions. A dorsal (archicortical) division drives endogenous, feedforward control. A ventral (paleocortical) division imposes feedback constraint tied to external events. |
| [Cortico-limbo-thalamo-cortical circuits](https://link.springer.com/article/10.1007/s10548-023-00955-y) (Kamali et al.) | 2023 | Diffusion tractography adds several circuits to Papez's loop, making it a complex limbic network rather than one ring. |
| [The Entangled Brain](https://pmc.ncbi.nlm.nih.gov/articles/PMC11019915) (Pessoa) | 2022 | Regions assemble into context-dependent coalitions, so function belongs to the coalition, not the part. |
| [A network model of the emotional brain](https://pmc.ncbi.nlm.nih.gov/articles/5534266) (Pessoa) | 2017 | Emotion arises from cortical-subcortical "functionally integrated systems" spanning the whole neuroaxis, with the thalamus as a key relay. |
| [Limbic systems for emotion and for memory](https://insight.jci.org/references/scholar/2964/B71) (Rolls) | 2015 | There are two systems, not one. Orbitofrontal cortex, amygdala and anterior cingulate handle value and emotion. The hippocampal system handles memory. |
| [Revised limbic model](https://ricerca.unich.it/handle/11564/855441) (Catani et al.) | 2013 | Three overlapping networks: hippocampal-diencephalic and parahippocampal-retrosplenial (memory, navigation), temporo-amygdala-orbitofrontal (emotion and behavior), and dorsomedial default-mode (self-referential thought). They share cortical hubs. |

The practical consequence for modeling is that "limbic" must be operationalized. A model should state which network it means, which nodes it includes, and why.

## Structural architecture

Structurally, limbic regions sit at the top of the cortical hierarchy. A handful of long association tracts wire them together, and new atlases can now resolve their subdivisions as separate network nodes.

**Hierarchy.** Mesulam's "sensory-fugal" axis runs from primary sensory cortex to paralimbic and limbic cortex. MRI work recovers it: microstructure changes in a gradient from primary sensory areas toward limbic regions, tracking laminar differentiation ([Paquola et al., 2019](https://pmc.ncbi.nlm.nih.gov/articles/6544318)). The medial temporal lobe sits at the apex of several such gradients ([Paquola et al., 2020](https://elifesciences.org/articles/60673.pdf)). Network control analyses of the connectome also find that activity spreads up this cytoarchitectural hierarchy more cheaply than down it ([Parkes et al., 2022](https://pmc.ncbi.nlm.nih.gov/articles/PMC9750154)).

**Pathways.** Most limbic network models rest on six tracts:

| Tract | Connects | Network it carries |
| --- | --- | --- |
| Fornix | Hippocampus to mammillary bodies, septum, anterior thalamus | Hippocampal-diencephalic memory route |
| Mammillothalamic tract | Mammillary bodies to anterior thalamus | Papez loop |
| Cingulum bundle | Cingulate to parahippocampal, retrosplenial and prefrontal cortex | Dorsal limbic and default-mode backbone |
| Uncinate fasciculus | Temporal pole and amygdala to orbitofrontal cortex | Ventral temporo-amygdala-orbitofrontal network |
| Stria terminalis, ventral amygdalofugal pathway | Amygdala to hypothalamus, BNST, basal forebrain | Autonomic and endocrine output |
| Medial forebrain bundle | Hypothalamus and VTA to ventral striatum and prefrontal cortex | Reward and motivation |

Hippocampal output reaches cortex by two routes: a subcortical one through the fornix and a cortical one through retrosplenial cortex ([Bubb et al., 2017](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC5608081/)). Catani's three limbic networks share cortical nodes that emerge as hubs in connectome analyses ([Catani et al., 2013](https://peeref.com/works/13946745)).

**Hubs beyond the cortex.** A 2025 preprint built a whole-brain connectome with 360 cortical, 233 subcortical and 125 cerebellar regions. Its rich club was dominated by subcortical hubs drawn from every subcortical structure, not just the thalamus ([arXiv 2505.22893](https://arxiv.org/html/2505.22893v3)). Cortex-only parcellations can therefore misplace limbic hubs. A 7T study used hippocampal and amygdala subregions as separate nodes and found that their altered network roles tracked depression severity ([Jacob et al., 2022](https://pmc.ncbi.nlm.nih.gov/articles/PMC9120054)).

**Atlases that resolve limbic subdivisions:**

- **[Melbourne Subcortex Atlas](https://www.nitrc.org/projects/msa/biosite.rdf)** ([Tian et al., 2020](https://findanexpert.unimelb.edu.au/scholarlywork/1467863-topographic-organization-of-the-human-subcortex-unveiled-with-functional-connectivity-gradients)): built from more than 1,000 HCP subjects, with four nested scales. It subdivides the hippocampus, amygdala, thalamus and striatum and plugs directly into the Schaefer, Glasser and Gordon cortical parcellations.
- **Hypothalamus at 7T:** resting-state data split it into four functional subregions. All four couple most strongly to a frontal, midline and limbic cortical network ([Lee et al., 2025](https://arxiv.org/abs/2506.06191v1)). Separately, nucleus-specific hypothalamic networks predicted a dimensional stress marker ([Jensen et al., 2024](https://pure.mpg.de/pubman/item/item_3579975_2/component/file_3579977/Jensen_2024_Suppl.pdf)).

## Functional networks

In resting-state fMRI, limbic regions do not form one network. They are spread across at least five large-scale networks. Precision mapping of individuals shows those memberships are sharper and more specific than group atlases suggest.

**Treat the atlas "limbic" network with caution.** In the widely used Yeo 7-network atlas, the "limbic" network is orbitofrontal cortex plus temporal pole. These sit near the sinuses, where standard gradient-echo BOLD loses signal. Spin-echo fMRI is markedly more sensitive and reproducible across those limbic and frontal regions ([Khatamian et al., 2016](https://pmc.ncbi.nlm.nih.gov/articles/PMC5167563)). Multi-echo fMRI suggests this "limbic network" is really part of an extended default network ([Girn et al., 2024](https://doi.org/10.1162/netn_a_00385)). If your model uses Schaefer or Yeo labels, its "limbic" nodes are cortical and signal-limited, and they exclude the amygdala and hippocampus.

**Where limbic nodes sit in individual-level maps:**

| Limbic node | Network it joins | Evidence |
| --- | --- | --- |
| Anterior hippocampus | Default network (medial temporal / episodic remembering) | Anterior hippocampus couples preferentially to the default network ([Zheng et al., 2021](https://pmc.ncbi.nlm.nih.gov/articles/PMC8403906)). Network-anchored precision fMRI ties it to a network for remembering ([Angeli et al., 2025](https://academicnewsletter.sufe.edu.cn/info/259290)). |
| Posterior hippocampus (tail) | Parietal memory network | The tail couples to the parietal memory network, a goal-oriented recognition system ([Zheng et al., 2021](https://escholarship.org/content/qt7pr7t1wj/qt7pr7t1wj.pdf)). |
| Amygdala (basolateral, medial) | Default network B (social cognition) | DN-B, a theory-of-mind network, connects to the amygdala at rest. DN-A does not ([Edmonds et al., 2024 preprint](https://pmc.ncbi.nlm.nih.gov/articles/PMC10723387/)). |
| Amygdala subdivisions | Default, dorsal attention/frontoparietal, and none | In 10 people scanned for 5 hours each, three amygdala subdivisions each linked to a different network ([Sylvester et al., 2020](https://pmc.ncbi.nlm.nih.gov/articles/PMC7035483)). |
| Anterior insula, subgenual/pregenual ACC, dorsal amygdala | Salience and default networks (allostatic-interoceptive system) | Both networks overlap in visceromotor hubs that are also rich-club nodes ([Kleckner et al., 2017](https://pmc.ncbi.nlm.nih.gov/articles/PMC5624222)). |
| Ventral striatum | Frontostriatal salience network | Cortical extent of this network is nearly doubled in most people with depression ([Lynch et al., 2024](https://addi.ehu.es/handle/10810/69575)). |

&#91;embedded content: limbic node to network membership · 6 nodes, 5 networks\]

Only the hippocampal segments map one-to-one. The cingulate hubs join two networks and the amygdala's subdivisions join three, so a single "limbic" community label hides most of this structure.

**The allostatic-interoceptive system at 7T.** This is the strongest recent case for a limbic-centered network. Zhang and colleagues scanned 90 adults at 7T (1.1 mm) and seeded 21 regions: 7 cortical and 14 subcortical or brainstem, including the hypothalamus, amygdala, hippocampus, PAG and locus coeruleus. Their functional connectivity reproduced all cortico-cortical monosynaptic links known from tract tracing in animals, and about 96% of subcortical links ([Zhang et al., 2025](https://pmc.ncbi.nlm.nih.gov/articles/PMC12586188)).

**Precision tools.** Open resources now support individual-level limbic modeling. The MIDB Precision Brain Atlas provides probabilistic network maps ([Hermosillo et al., 2024](https://pmc.ncbi.nlm.nih.gov/articles/PMC11089006)). Networks can also be estimated from task data alone ([Neuron, 2025](https://cbs.fas.harvard.edu/2025/09/26/within-individual-precision-mapping-of-brain-networks-exclusively-using-task-data)).

## Functions from a network perspective

The network view's central claim is many-to-many mapping. Each classic limbic function is spread across several networks, and each limbic hub serves several functions. Pessoa warns that this mapping eases but does not disappear when we move from regions to networks ([Pessoa, 2014](https://pmc.ncbi.nlm.nih.gov/articles/PMC4157099)).

| Function | Network substrate | Key network-level evidence |
| --- | --- | --- |
| Episodic memory and navigation | Hippocampus as a convergence hub for a posterior medial (PM) network and an anterior temporal (AT) network | PM (parahippocampal, retrosplenial, posterior cingulate) carries context and schemas. AT (perirhinal, temporal pole, amygdala, OFC) carries people and objects ([Ritchey, Libby & Ranganath](https://typeset.io/pdf/cortico-hippocampal-systems-involved-in-memory-and-cognition-5ddpp3cauc.pdf), 2015; [Cooper & Ritchey, 2019](https://elifesciences.org/articles/45591.pdf)). |
| Emotion | Configurations across many networks, not a dedicated circuit | Across 148 studies (2,159 participants), five emotion categories were decodable only as patterns spanning multiple networks ([Wager et al., 2015](https://pmc.ncbi.nlm.nih.gov/articles/PMC4390279)). An earlier meta-analysis found little support for one region per emotion ([Lindquist et al., 2012](https://pmc.ncbi.nlm.nih.gov/articles/PMC4329228)). |
| Threat and defense | Amygdala, hippocampus, insula and medial PFC, plus sensory and cognitive cortex | Threat-versus-safety decoders worked across datasets and drew on regions well beyond the classic threat circuit ([Wen et al., 2024](https://pmc.ncbi.nlm.nih.gov/articles/PMC10933283/)). Conditioning and extinction recruit a default-like network (hippocampus, vmPFC, PCC) and a salience-like one ([Imaging Neuroscience, 2024](https://pubmed.ncbi.nlm.nih.gov/40800357/)). |
| Reward and value | Ventromedial PFC, ventral striatum, posterior cingulate | A meta-analysis of 206 fMRI studies found a domain-general "valuation system" ([Bartra et al., 2013](https://pmc.ncbi.nlm.nih.gov/articles/3756836)). VMPFC, ventral striatum and PCC compute value across tasks and reward types ([Clithero & Rangel, 2014](https://pmc.ncbi.nlm.nih.gov/articles/PMC4158359)). |
| Interoception and allostasis | Overlap of salience and default networks in cingulate, insula and dorsal amygdala, extending to hypothalamus and brainstem | Stronger connectivity between system hubs predicted better implicit interoception ([Kleckner et al., 2017](https://www.affective-science.org/pubs/2017/kleckner-et-al-nature-2017.pdf)). Allostasis has been proposed as a core feature of the brain's hierarchical gradients ([Katsumi et al., 2022](https://pmc.ncbi.nlm.nih.gov/articles/PMC11117115/)). |
| Social cognition | Default network B coupled to basolateral and medial amygdala | See Functional networks ([Edmonds et al., 2024 preprint](https://pmc.ncbi.nlm.nih.gov/articles/PMC10723387/)). |
| Stress and endocrine control | Hypothalamic nuclei networks with amygdala, hippocampus and PAG | Nucleus-specific hypothalamic connectivity predicted a stress marker out of sample ([Jensen et al., 2024](https://pure.mpg.de/pubman/item/item_3579975_2/component/file_3579977/Jensen_2024_Suppl.pdf)). |

**A sharp test of the network view.** Three patients with bilateral amygdala damage, normally unusually fearless, all had panic attacks after inhaling 35% CO2 ([Feinstein et al., 2013](https://pmc.ncbi.nlm.nih.gov/articles/PMC3739474)). The amygdala is therefore not required for fear when the trigger is interoceptive. That implies parallel routes through brainstem and insular pathways, as distributed-network accounts predict.

**The emotion debate in one line.** Basic-emotion views posit a dedicated circuit per emotion. Constructionist views treat emotions as built from domain-general networks for interoception, conceptualization and attention. Network-level meta-analyses have mostly favored the second, though the debate is not settled ([Lindquist et al., 2012](https://pmc.ncbi.nlm.nih.gov/articles/PMC4329228); [Celeghin et al., 2017](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC5573709/)).

## Dynamics and gradients

Recent work treats limbic organization as graded and time-varying, not as fixed boxes. Hippocampal connectivity changes smoothly along continuous axes. Brief events such as ripples transiently reorganize connectivity across the whole brain.

**Gradients inside limbic structures.**

- **Hippocampal long axis.** The main connectivity gradient runs anterior to posterior along known anatomical landmarks. Meta-analytic decoding links anterior segments to memory and emotional reactivity. A second, medial-lateral gradient follows hippocampal infolding and correlates with myelin proxies ([Vos de Wael et al., 2018](https://pmc.ncbi.nlm.nih.gov/articles/PMC6176604)).
- **Gradual, not discrete.** Connectopic mapping finds long-axis organization is gradual and predicts recollection ([Przeździk et al., 2019](https://core.ac.uk/download/237385935.pdf)). Two long-axis connectivity modes each relate to memory across the adult lifespan ([Nordin et al., 2025](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC11925452/)).
- **Subcortex.** The Melbourne atlas was itself derived from connectivity gradients, which reveal large-scale topography inside the subcortex ([Tian et al., 2020](https://findanexpert.unimelb.edu.au/scholarlywork/1467863-topographic-organization-of-the-human-subcortex-unveiled-with-functional-connectivity-gradients)).

**Fast events that couple the network.**

- **Sharp-wave ripples.** In rodents, ripples coincide with a transient brain-wide rise in functional connectivity ([Nitzan et al., 2022](https://pmc.ncbi.nlm.nih.gov/articles/PMC9171920)). In human intracranial recordings, coupling between hippocampal ripples and cortical slow waves recruits distributed populations in amygdala, temporal and frontal cortex during sleep ([Skelin et al., 2021](https://pmc.ncbi.nlm.nih.gov/articles/PMC8166184)).
- **Recall.** Hippocampal ripples coordinate with the default network during autobiographical recall ([Norman et al., 2021](https://pmc.ncbi.nlm.nih.gov/articles/PMC8693710)). Cortical ripples of about 90 Hz co-occur and phase-synchronize across lobes and both hemispheres, especially during recall ([Dickey et al., 2022](https://pmc.ncbi.nlm.nih.gov/articles/PMC9282280)).

**Time-varying connectivity in fMRI.**

- Basolateral and centromedial amygdala circuits alternate between integrated and segregated states. Those states track spontaneous autonomic arousal ([NeuroImage, 2021](https://pesquisa.bvsalud.org/ses/resource/pt/mdl-34087364)).
- In bipolar disorder, patients scanned repeatedly across mood states showed distinct amygdala co-activation patterns. A default-mode pattern appeared more often during depression and scaled with severity ([Rey et al., 2021](https://infoscience.epfl.ch/record/286964?ln=fr)).
- Emotion during naturalistic movies unfolds as shifting large-scale network states ([eLife, 2025](https://elifesciences.org/articles/106070)).

For modeling, this suggests three choices: gradient coordinates instead of hard parcel borders, state-based or sliding-window connectivity instead of one static matrix, and, where intracranial data exist, event-locked analyses around ripples.

## Modeling approaches

Seven modeling families dominate recent limbic network work. They range from descriptive graph metrics to patient-specific simulations now in clinical trials. Each answers a different question, so the choice should follow the claim your exercise makes.

| Approach | Question it answers for limbic networks | Recent example |
| --- | --- | --- |
| Graph theory | Which limbic nodes are hubs, and which modules do they bridge? | 7T connectomes with hippocampal and amygdala subregions as nodes showed altered hub roles in depression ([Jacob et al., 2022](https://pmc.ncbi.nlm.nih.gov/articles/PMC9120054)). |
| Network control theory | How easily can a limbic node steer the whole-brain state through its wiring? | Fronto-limbic dysconnectivity lowered controllability in bipolar disorder and in relatives at high genetic risk ([Jeganathan et al., 2018](https://pmc.ncbi.nlm.nih.gov/articles/PMC6051310)). Controllability in a 214-region connectome related to daily swings in negative affect ([McGowan et al.](https://www.asc.upenn.edu/sites/default/files/2021-06/McGowan_2021_Controllability_Preprint.pdf)). |
| Effective connectivity (DCM, spectral DCM) | Which direction does influence flow between amygdala and prefrontal cortex, and when? | Valence modulates two-way prefrontal-amygdala coupling ([eNeuro, 2019](https://pmc.ncbi.nlm.nih.gov/articles/PMC6658918)). Resting spectral DCM predicted reappraisal success ([HBM, 2024](https://pubmed.ncbi.nlm.nih.gov/38544432/)). A systematic review found context-dependent loops, not simple top-down prefrontal control ([Underwood et al., 2021](https://pmc.ncbi.nlm.nih.gov/articles/PMC8905299)). |
| Whole-brain neural mass models (virtual brain twins) | How does activity spread from a limbic focus through a patient's own connectome? | The Virtual Epileptic Patient pairs each patient's connectome with seizure dynamics, tested retrospectively in 53 patients. It is now in the EPINOV trial with an expected 356 patients ([Wang et al., 2023](https://searchworks.jioinstitute.edu.in/articles/cmedm__36696482)). |
| Predictive processing and active inference | Why would limbic cortex sit at the hierarchy's top, issuing predictions? | The EPIC model has agranular visceromotor (limbic) cortices issue interoceptive predictions ([Barrett & Simmons, 2015](https://www.nmr.mgh.harvard.edu/publications/journal_articles/7266)). This grounds constructed emotion ([Barrett, 2017](https://pmc.ncbi.nlm.nih.gov/articles/PMC5390700)) and the dual limbic division model ([Luu, Tucker & Friston, 2024](https://discovery-pp.ucl.ac.uk/id/eprint/10185438)). |
| Hippocampal computational models | What does hippocampal-entorhinal circuitry compute? | The Tolman-Eichenbaum Machine treats entorhinal cells as a basis for structural knowledge that the hippocampus binds to sensory content. It reproduces grid and place cells and predicts non-random remapping ([Whittington et al., 2020](https://pmc.ncbi.nlm.nih.gov/articles/PMC7707106)). |
| Multimodal annotation | How do receptors and microstructure shape limbic connectivity and dynamics? | A PET atlas of 19 receptors and transporters across 9 neurotransmitter systems, from more than 1,200 people, can constrain regional heterogeneity in models ([Hansen et al., 2022](https://pmc.ncbi.nlm.nih.gov/articles/PMC9630096)). |

**A minimal model to start from.** Network control theory is the easiest of these to add to a limbic exercise. It needs only a structural connectivity matrix A and a choice of control nodes B, here limbic regions:

```latex
\dot{x}(t) = A\,x(t) + B\,u(t), \qquad W_T = \int_0^T e^{A\tau} B B^{\top} e^{A^{\top}\tau}\, d\tau
```

Average controllability of a node is the trace of the controllability Gramian W\_T when that node alone is the control input. It measures how far a unit impulse there spreads through the network. Normalize A first, so the system is stable ([Parkes et al., 2023 tutorial](https://www.biorxiv.org/content/10.1101/2023.08.23.554519.full.pdf)).

## Clinical network perspectives

The clinical field has moved from "a faulty region" to "a faulty circuit you can target." Limbic network maps now pick stimulation sites, track recovery, and predict how pathology spreads.

| Condition | Network finding | Network-targeted use |
| --- | --- | --- |
| Major depression | Precision mapping found the frontostriatal salience network nearly twice as large in the cortex of most depressed individuals. The expansion was stable over time, independent of mood state, and visible in children before onset ([Lynch et al., 2024](https://experts.umn.edu/en/publications/frontostriatal-salience-network-expansion-in-individuals-in-depre/)). | TMS sites on left DLPFC work better the more they are anticorrelated with the subgenual cingulate ([Fox et al., 2012](https://pmc.ncbi.nlm.nih.gov/articles/PMC4120275)). Stanford Neuromodulation Therapy targets that spot per patient and beat sham in a double-blind trial ([Cole et al., 2022](https://ajp.psychiatryonline.org/doi/10.1176/appi.ajp.2021.20101429)). In a JAMA Psychiatry trial of 40 patients, reported in 2026, circuit-based targeting reached 80% response versus 60% for scalp targeting ([BBRF summary](https://bbrfoundation.org/node/14847)). |
| Depression (deep brain stimulation) | Recordings from subcallosal cingulate DBS in 10 patients gave a neural biomarker that tracked recovery. Slower recovery was linked to preoperative damage in the targeted white-matter network ([Alagapan et al., 2023](https://pmc.ncbi.nlm.nih.gov/articles/PMC10550829)). | Tractography-defined target networks and closed-loop biomarkers for adjusting stimulation. |
| PTSD | In 193 veterans with penetrating brain injury, lesions that lowered PTSD risk mapped to a circuit of medial PFC, amygdala and anterolateral temporal lobe. Uninjured veterans with PTSD showed higher connectivity within that circuit ([Siddiqi et al., 2024](https://scholars.duke.edu/publication/1648085)). | Proposed TMS target, distinct from the depression circuit. |
| Lesion-induced depression | Lesion network mapping of 461 lesions found a shared depression circuit, which overlaps with effective TMS and DBS sites ([Padmanabhan et al., 2019](https://minerva-access.unimelb.edu.au/server/api/core/bitstreams/865d3d59-888c-4c11-94e4-b65332f1fdfa/content); [Siddiqi et al., 2024 preprint](https://pmc.ncbi.nlm.nih.gov/articles/PMC10984085)). | Unifies lesion, TMS and DBS targets in one circuit. |
| Temporal lobe epilepsy | Hippocampal sclerosis is the hallmark, but connectome studies show large-scale network anomalies beyond the mesial temporal lobe ([Tavakol et al., 2019](https://pmc.ncbi.nlm.nih.gov/articles/PMC6447443)). | Patient-specific virtual brain models estimate epileptogenic networks for surgery (see Modeling approaches). |
| Alzheimer's disease | An epidemic spreading model over the connectome explained up to 70% of variance in tau PET patterns across 312 people ([Vogel et al., 2020](https://pmc.ncbi.nlm.nih.gov/articles/PMC7251068)). The lateral entorhinal cortex, an early tau site, shows connection-mediated amyloid-tau interactions ([Lee et al., 2022](https://pmc.ncbi.nlm.nih.gov/articles/PMC9233123)). | Epicenter-connectivity models cut simulated trial sample sizes by about 40% ([Franzmeier et al., 2020](https://pmc.ncbi.nlm.nih.gov/articles/PMC7695466)). |

Two cautions apply across the table. Most clinical network results use normative group connectomes, not the patient's own. Several key findings also come from small samples, from 10 DBS patients to 40 in the targeting trial, and still need replication.

## Open questions and caveats

The biggest risks in limbic network modeling are methodological, not conceptual. A model's conclusions often depend more on node definition and signal quality than on the dynamics chosen.

- **What counts as limbic.** There is still no agreed node set, so results shift with the definition. State and justify yours.
- **Signal quality.** Orbitofrontal and anterior temporal regions lose BOLD signal near the sinuses. Multi-echo, spin-echo or 7T acquisitions reduce the problem ([Girn et al., 2024](https://doi.org/10.1162/netn_a_00385); [Khatamian et al., 2016](https://pmc.ncbi.nlm.nih.gov/articles/PMC5167563)).
- **Node resolution.** Treating the amygdala or hippocampus as one node merges subdivisions that join different networks ([Sylvester et al., 2020](https://pmc.ncbi.nlm.nih.gov/articles/PMC7035483); [Zheng et al., 2021](https://pmc.ncbi.nlm.nih.gov/articles/PMC8403906)). Subregion atlases help but are noisier.
- **Individual variability.** Group atlases blur person-specific network borders. Precision mapping needs large amounts of data per person, often hours of scanning ([Zheng et al., 2021](https://dosenbachlab.wustl.edu/media/papers/e2101743118.full.pdf)).
- **Missing nodes.** Brainstem, hypothalamus, septum and cerebellum are often left out, although allostatic accounts treat them as core. Even the 7T allostatic map left the septal nuclei, area postrema and cerebellum unmapped ([Zhang et al., 2025](https://pmc.ncbi.nlm.nih.gov/articles/PMC12586188)).
- **Correlation versus causation.** Functional connectivity is not directed. Effective connectivity, lesion network mapping and stimulation studies give more causal leverage.
- **Cross-species translation.** Rodent dorsal and ventral hippocampus map only roughly onto human posterior and anterior hippocampus. Rodent circuit diagrams rarely include human association networks such as DN-A or DN-B.
- **Emotion theory is unsettled.** Basic-emotion and constructionist accounts make different predictions about whether a model should contain emotion-specific circuits.
- **Small clinical samples.** Several headline clinical findings rest on 10 to 40 patients and need replication.

## Draft appendix text and modeling hooks

The paragraph below runs about 280 words and can be dropped into an appendix as is, or trimmed. Citations are author-year and match the references section.

**Appendix: The limbic system from a network perspective**

The "limbic system" was introduced as a single emotional circuit (Papez, 1937; MacLean, 1952). Contemporary network neuroscience instead treats it as a set of partially overlapping networks defined by connectivity (Catani et al., 2013; Rolls, 2015; Pessoa, 2017). Structurally, limbic and paralimbic cortices sit at the top of a sensory-fugal hierarchy (Paquola et al., 2019). They are linked by a few long-range tracts, mainly the fornix, cingulum and uncinate fasciculus, and by hubs that belong to the brain's rich club (Kleckner et al., 2017). Functionally, limbic nodes are spread across several large-scale networks. The anterior hippocampus joins the default network and the posterior hippocampus the parietal memory network, while amygdala subdivisions join default, attention and social-cognitive networks (Sylvester et al., 2020; Zheng et al., 2021; Edmonds et al., 2024). Where the salience and default networks overlap in cingulate, insular and amygdala hubs, they form an allostatic-interoceptive system that extends into the hypothalamus and brainstem (Zhang et al., 2025). On this view, memory, emotion, threat, reward and bodily regulation emerge from interactions among these networks rather than from one structure (Wager et al., 2015; Pessoa, 2022). The networks also matter clinically. Salience network expansion appears to be a trait-like marker of depression risk (Lynch et al., 2024). Connectivity with the subgenual cingulate guides TMS targeting (Fox et al., 2012). Connectome-based spreading models predict how tau propagates in Alzheimer's disease (Vogel et al., 2020). For modeling, these findings argue for three practices: explicit node definitions that include subcortical subdivisions, attention to signal dropout in orbitofrontal and temporal-polar cortex, and dynamic or individualized connectivity where the data allow.

**Modeling hooks for the exercise:**

- [ ] Pick a node set: a cortical parcellation such as Schaefer, plus a Melbourne Subcortex Atlas scale that splits the hippocampus and amygdala.
- [ ] Label limbic subnetworks from a named framework, such as Catani's three networks or the allostatic-interoceptive system, rather than the Yeo "limbic" label.
- [ ] Check temporal-pole and orbitofrontal signal (temporal SNR) before trusting their edges.
- [ ] Report limbic hub metrics: participation coefficient, rich-club membership, average controllability.
- [ ] Compare model fit with and without subcortical limbic nodes.
- [ ] Repeat key results with a second parcellation as a sensitivity check.

## Key references

The first list covers every work cited in the draft appendix. The second adds the recent papers most worth reading for a modeling exercise.

**Cited in the draft appendix**

- Papez (1937) and MacLean (1952), as summarized in Kamali et al. (2023). [The cortico-limbo-thalamo-cortical circuits: an update to the original Papez circuit](https://link.springer.com/article/10.1007/s10548-023-00955-y). *Brain Topography*.
- Catani, Dell'Acqua & Thiebaut de Schotten (2013). [A revised limbic system model for memory, emotion and behaviour](https://ricerca.unich.it/handle/11564/855441). *Neuroscience & Biobehavioral Reviews*.
- Rolls (2015). [Limbic systems for emotion and for memory, but no single limbic system](https://insight.jci.org/references/scholar/2964/B71). *Cortex*.
- Pessoa (2017). [A network model of the emotional brain](https://pmc.ncbi.nlm.nih.gov/articles/5534266). *Trends in Cognitive Sciences*.
- Pessoa (2022). [The Entangled Brain](https://pmc.ncbi.nlm.nih.gov/articles/PMC11019915). MIT Press.
- Paquola et al. (2019). [Microstructural and functional gradients are increasingly dissociated in transmodal cortices](https://pmc.ncbi.nlm.nih.gov/articles/6544318). *PLoS Biology*.
- Kleckner et al. (2017). [Evidence for a large-scale brain system supporting allostasis and interoception in humans](https://pmc.ncbi.nlm.nih.gov/articles/PMC5624222). *Nature Human Behaviour*.
- Sylvester et al. (2020). [Individual-specific functional connectivity of the amygdala: a substrate for precision psychiatry](https://pmc.ncbi.nlm.nih.gov/articles/PMC7035483). *PNAS*.
- Zheng et al. (2021). [Parallel hippocampal-parietal circuits for self- and goal-oriented processing](https://pmc.ncbi.nlm.nih.gov/articles/PMC8403906). *PNAS*.
- Edmonds et al. (2024, preprint). [Social cognitive regions of human association cortex are selectively connected to the amygdala](https://pmc.ncbi.nlm.nih.gov/articles/PMC10723387/). *bioRxiv*.
- Zhang et al. (2025). [Cortical and subcortical mapping of the human allostatic-interoceptive system using 7 Tesla fMRI](https://pmc.ncbi.nlm.nih.gov/articles/PMC12586188). *Nature Neuroscience*.
- Wager et al. (2015). [A Bayesian model of category-specific emotional brain responses](https://pmc.ncbi.nlm.nih.gov/articles/PMC4390279). *PLoS Computational Biology*.
- Lynch et al. (2024). [Frontostriatal salience network expansion in individuals in depression](https://addi.ehu.es/handle/10810/69575). *Nature*.
- Fox et al. (2012). [Efficacy of TMS targets for depression is related to intrinsic functional connectivity with the subgenual cingulate](https://pmc.ncbi.nlm.nih.gov/articles/PMC4120275). *Biological Psychiatry*.
- Vogel et al. (2020). [Spread of pathological tau proteins through communicating neurons in human Alzheimer's disease](https://pmc.ncbi.nlm.nih.gov/articles/PMC7251068). *Nature Communications*.

**Further recent reading**

- Tian et al. (2020). [Topographic organization of the human subcortex unveiled with functional connectivity gradients](https://findanexpert.unimelb.edu.au/scholarlywork/1467863-topographic-organization-of-the-human-subcortex-unveiled-with-functional-connectivity-gradients). *Nature Neuroscience*.
- Girn et al. (2024). [The "limbic network" is part of an extended default network: evidence from multi-echo fMRI](https://doi.org/10.1162/netn_a_00385). *Network Neuroscience*.
- Angeli et al. (2025). [Specialization of the human hippocampal long axis revisited](https://academicnewsletter.sufe.edu.cn/info/259290). *PNAS*.
- Nordin et al. (2025). [Two long-axis dimensions of hippocampal-cortical integration support memory function across the adult lifespan](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC11925452/). *eLife*.
- Luu, Tucker & Friston (2024). [From active affordance to active inference](https://discovery-pp.ucl.ac.uk/id/eprint/10185438). *Cerebral Cortex*.
- Barrett (2017). [The theory of constructed emotion: an active inference account of interoception and categorization](https://pmc.ncbi.nlm.nih.gov/articles/PMC5390700). *Social Cognitive and Affective Neuroscience*.
- Wen et al. (2024). [Distributed neural representations of conditioned threat in the human brain](https://pmc.ncbi.nlm.nih.gov/articles/PMC10933283/). *Nature Communications*.
- Whittington et al. (2020). [The Tolman-Eichenbaum Machine](https://pmc.ncbi.nlm.nih.gov/articles/PMC7707106). *Cell*.
- Wang et al. (2023). [Delineating epileptogenic networks using brain imaging data and personalized modeling](https://searchworks.jioinstitute.edu.in/articles/cmedm__36696482). *Science Translational Medicine*.
- Hansen et al. (2022). [Mapping neurotransmitter systems to the structural and functional organization of the human neocortex](https://pmc.ncbi.nlm.nih.gov/articles/PMC9630096). *Nature Neuroscience*.
- Alagapan et al. (2023). [Cingulate dynamics track depression recovery with deep brain stimulation](https://pmc.ncbi.nlm.nih.gov/articles/PMC10550829). *Nature*.
- Siddiqi et al. (2024). [A potential target for noninvasive neuromodulation of PTSD symptoms derived from focal brain lesions in veterans](https://scholars.duke.edu/publication/1648085). *Nature Neuroscience*.
