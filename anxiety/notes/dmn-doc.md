# The Default Mode Network Beyond Self-Reflection: A Network-Neuroscience Research Overview

Nov 26, 2026 · @Atrin

## Summary for the appendix

Recent research recasts the DMN from a "task-negative" resting network into a transmodal integration system. It sits furthest from sensory input, engages whenever behaviour is guided by stored models of the world, the self or the body, and broadcasts back across the whole cortical hierarchy.

- **From self-reflection to memory-guided cognition.** The DMN is active during demanding external tasks when learned rules, priors or past skills guide behaviour: card-sorting "autopilot", perception of ambiguous images, and transfer of motor learning (sections 4 and 5).
- **Topology explains much of the function.** It anchors the transmodal end of the principal gradient, holds rich-club hubs and acts as an average-controllability hub. 2025 to 2026 work adds a dual architecture: an input-receiving rim, an insulated core, and output balanced across the hierarchy (section 2).
- **It is not one network.** Individual precision mapping splits it into at least DN-A (scenes, episodic memory) and DN-B (social inference), which group atlases blur together (section 1).
- **Its dynamics are directed and partly wave-like.** Salience-network suppression of the DMN now has optogenetic causal support, intracranial recordings confirm fast antagonism with attention networks, and memory replay is timed to DMN states (section 3).
- **Genuinely new functions.** Creative originality (causally), narrative and event integration over long timescales, regulation of the body (allostasis and interoception), and arousal and consciousness (section 4).
- **A benchmark for models.** Whole-brain models can reproduce the DMN's gradient position and hub status, and a 2025 biophysical model links its suppression to a narrow range of excitation–inhibition balance (section 7).

## 1. What the DMN is, as a network

The field now treats the DMN as a family of interleaved networks rather than one unit. That changes what a single "DMN node" in your model actually stands for.

The classic definition comes from two observations: regions that deactivate during attention-demanding tasks, and regions whose slow BOLD fluctuations correlate at rest. The canonical set is medial prefrontal cortex (mPFC), posterior cingulate cortex and precuneus (PCC/PCun), angular gyrus and inferior parietal lobule, lateral temporal cortex and temporal pole, plus links to the medial temporal lobe (MTL). Buckner and DiNicola's 2019 review summarises the shift: high-resolution, single-subject analyses suggest the default network [is several interwoven networks, not one](https://www.doi.org/10.1038/S41583-019-0212-7).

| Level of description | Components | Functional bias | Key source |
| --- | --- | --- | --- |
| Group-average canonical network | mPFC, PCC/PCun, angular gyrus, lateral temporal cortex, MTL links | Internally oriented cognition, broadly | [Buckner & DiNicola 2019](https://www.doi.org/10.1038/S41583-019-0212-7) |
| Group-level subsystems | Midline core (anterior mPFC, PCC); dorsomedial PFC subsystem (dmPFC, TPJ, lateral temporal, temporal pole); MTL subsystem (vmPFC, hippocampal formation, parahippocampal and retrosplenial cortex) | Core: personal relevance. dmPFC: social and conceptual. MTL: memory-based scene construction | Andrews-Hanna et al. 2010 (Neuron) |
| Individual precision maps | DN-A (coupled to parahippocampal cortex) and DN-B sit side by side in every association zone | DN-A tracks scene construction even with little memory demand; DN-B varies with social processing demands | [DiNicola, Ariyo & Buckner 2023](https://pmc.ncbi.nlm.nih.gov/articles/PMC9799157) |
| Finer individual parcellation | 15 networks, including DN-A, DN-B, a separate language network, FPN-A/B and a salience/parietal memory network | Separates neighbours that group atlases merge into "DMN" | [Du et al. 2024, DU15NET](https://surfer.nmr.mgh.harvard.edu/fswiki/CorticalParcellation_DU15NET) |
| Mouse | Retrosplenial-anchored cortical network, preferentially interconnected | Layer 2/3 neurons project almost only within the DMN; layer 5 neurons project in and out | [Whitesell et al. 2021](https://pmc.ncbi.nlm.nih.gov/articles/PMC8150331) |

In the precision-mapping work, a third neighbour, frontoparietal network B, tracked trial difficulty while DN-A and DN-B tracked spatial and social content respectively ([DiNicola et al. 2023](https://pmc.ncbi.nlm.nih.gov/articles/PMC9799157)). Buckner's group argues the canonical DMN looks domain-general partly because group averaging blurs these finer, domain-specialised networks ([precision review](https://pmc.ncbi.nlm.nih.gov/articles/PMC10723387/)).

For modeling, this matters directly. A parcel labelled "Default" in a group atlas (for example Yeo-7) may mix DN-A, DN-B, language and control territory, so its averaged time series is a blend. If your exercise uses a standard parcellation, it is worth saying so explicitly in the appendix.

The mouse work adds a microcircuit angle: in retrosplenial cortex, two layer-5 projection types differ by whether their targets sit inside or outside the DMN ([Whitesell et al. 2021](https://db.cngb.org/stomics/publications/33290731)). That is a concrete anatomical substrate for a network that is both self-contained and broadcasting outward.

## 2. Where the DMN sits in brain topology

The DMN sits at the far end of the brain's principal connectivity gradient, contains rich-club hubs, and, per 2025 work, both receives from and broadcasts across the whole sensory hierarchy. Four network-level findings carry most of the weight.

**The principal gradient.** Diffusion-map decomposition of connectivity shows one dominant axis, anchored by primary sensory and motor cortex at one end and the DMN at the other, in both humans and macaques. DMN regions are the furthest along the cortical surface from primary sensory and motor landmarks, and roughly equidistant from all of them ([Margulies et al. 2016](https://eprints.whiterose.ac.uk/107448)). Smallwood and colleagues build their 2021 account of DMN function on this position: distance from input is what lets the network support cognition not tied to the current stimulus ([Smallwood et al. 2021](https://eprints.whiterose.ac.uk/id/eprint/178071/)).

**Hubs and the rich club.** In diffusion-based connectomes, a set of densely interconnected hubs includes the precuneus, superior frontal and superior parietal cortex, plus hippocampus, putamen and thalamus ([van den Heuvel & Sporns 2011](https://pmc.ncbi.nlm.nih.gov/articles/PMC6623027)). Later replications place cortical rich-club members in the precuneus and anterior and posterior cingulate ([van den Heuvel et al. 2012](https://pmc.ncbi.nlm.nih.gov/articles/PMC3396547)). Several DMN nodes are therefore part of the brain's structural core, and lesioning them in silico costs far more global efficiency than random lesions.

**Control-theoretic role.** Applying linear network control theory to structural connectomes, Gu et al. found that DMN regions are strong average-controllability hubs, while frontoparietal and cingulo-opercular regions are modal-controllability hubs ([Gu et al. 2015](https://pmc.ncbi.nlm.nih.gov/articles/PMC4600713)). In plain terms, input at DMN nodes moves the system easily into many nearby states, whereas control-network input pushes it into hard-to-reach ones ([Gu et al., arXiv](https://arxiv.org/pdf/1406.5197)).

**Cytoarchitecture, wiring and signal flow (2025).** Paquola et al. combined BigBrain histology, diffusion MRI and regression dynamic causal modeling. The DMN is cytoarchitecturally mixed, containing types suited to unimodal, heteromodal and memory-related processing ([Paquola et al. 2025](https://pubmed.ncbi.nlm.nih.gov/39875581/)). Its well-laminated parts act as receivers of sensory-cortex input, while a less-differentiated core, for example anterior cingulate, is relatively insulated from environmental input ([PsyPost summary](https://www.psypost.org/scientists-map-the-hidden-architecture-of-the-brains-default-mode-network/)). In the effective-connectivity models, the DMN was the only cortical network that balanced its output across all levels of the sensory hierarchy ([Paquola et al. 2025](https://eprints.whiterose.ac.uk/id/eprint/223265)).

The Paquola result is probably the single most useful finding for a network-modeling appendix. It reframes the old "task-negative" label: the DMN is not cut off from the world but has a dual architecture, with an input-facing rim and an insulated core that can broadcast back down the hierarchy. The main caveat is that the detailed histology comes from one post-mortem brain, with 7T replication in a small healthy-adult sample.

&#91;embedded content: DMN architecture · sensory hierarchy, receiver rim, insulated core\]

Grey arrows show sensory-hierarchy input reaching the DMN's well-laminated rim; accent arrows show output reaching primary, unimodal and heteromodal levels in balance, which Paquola et al. found for no other cortical network.

## 3. DMN dynamics: from seesaw to directed, wave-like interactions

The simple picture of a task-negative DMN in a seesaw with a task-positive network has been replaced by directed, transient and partly wave-like interactions, mainly with salience and attention networks.

**Anticorrelation and the global-signal problem.** The 2005 papers that introduced anticorrelated networks showed DMN and dorsal attention network (DAN) fluctuations moving in opposite directions at rest. Global signal regression (GSR) mathematically forces some regions to become anticorrelated, so Murphy et al. argued anticorrelations were largely an artefact ([Murphy et al. 2009](https://pmc.ncbi.nlm.nih.gov/articles/PMC2750906)), while Fox et al. showed some are present before GSR ([Fox et al. 2009](https://pmc.ncbi.nlm.nih.gov/articles/PMC2694109)). The later consensus piece concludes there is no single right answer and recommends reporting results with and without GSR ([Murphy & Fox 2017](https://pmc.ncbi.nlm.nih.gov/articles/PMC5489207)).

**Global waves.** Bolt et al. showed that three low-frequency spatiotemporal patterns, mixing standing and travelling waves, account for gradients, the task-positive/task-negative anticorrelation, the global signal, lag structure and quasi-periodic patterns ([Bolt et al. 2022](https://bvbvf1.bib-bvb.de/vufind/PrimoRecord/cdi_proquest_miscellaneous_2696864606)). One reading is that DMN–DAN antagonism is a phase of a propagating, brain-wide pattern rather than a pairwise network property ([bioRxiv version](https://www.biorxiv.org/content/10.1101/2021.06.20.448984v3.full.pdf)). That matters for any model that treats "DMN" and "DAN" as two coupled oscillators.

**Fast electrophysiology.** Intracranial EEG confirms antagonism at timescales fMRI cannot see. Kucyi et al. found dissociable task-evoked profiles in DMN, DAN and salience network, best captured by high-frequency broadband power, and temporally delayed coordination that tracked attentional fluctuations ([Kucyi et al. 2020](https://www.bu.edu/ballab/pubs/Kucyi2020.pdf)). A 2024 study in 25 patients found DMN–DAN antagonism in both high-frequency (above 50 Hz) and low-frequency (below 30 Hz) power during internal–external attention switching ([Communications Biology 2024](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC11385230/)).

**Triple-network switching, now with causal evidence.** Menon's triple-network model proposes that the salience network, anchored in anterior insula, switches the brain between DMN and frontoparietal control network. In rats, optogenetic stimulation of anterior insula neurons suppressed DMN activity and reduced both insula–DMN and within-DMN connectivity ([Menon et al. 2023](https://ideas.repec.org/a/nat/natcom/v14y2023i1d10.1038_s41467-023-36616-8.html)). A companion study showed salient oddball stimuli suppress the rodent DMN and that insula causally inhibits retrosplenial cortex, a core DMN node ([Menon lab, rodent DMN](https://pmc.ncbi.nlm.nih.gov/articles/PMC9931216)).

**Transient states and replay.** Using hidden Markov models on MEG, Higgins et al. found that spontaneous memory replay is packaged into bursts during DMN and parietal-alpha network states ([Higgins et al. 2021](https://www.neuroscience.ox.ac.uk/publications/1146806/modal)). High-frequency power bursts were uniquely tied to DMN activation, and the authors suggest the DMN may time replay to minimise interference with ongoing cognition ([Neuron 2021](https://discovery.ucl.ac.uk/10118422/8/Dolan_1-s2.0-S0896627320309661-main.pdf)).

**Cooperation, not only competition.** DMN subregions can co-fluctuate with task-positive regions ([Paquola et al. 2025, introduction](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC11893468/)). Several of the newer functions in the next section, notably creativity and memory-guided decisions, depend on DMN coupling with control networks rather than on DMN suppression.

## 4. Newer functions beyond self-reflection

The clearest trend since about 2015 is that the DMN engages whenever behaviour is guided by stored representations rather than by immediate input, including during demanding, externally oriented tasks. The table groups the newer functions into four themes; the paragraphs below expand the ones with the strongest network-level evidence.

| Theme | Function | Key finding | Source |
| --- | --- | --- | --- |
| Memory-guided action | "Autopilot" rule use | During card sorting, DMN activity and connectivity rose once learned rules were being applied; its coupling with hippocampal, parahippocampal and visual cortex tracked fast, accurate responses | [Vatansever et al. 2017, PNAS](https://eprints.whiterose.ac.uk/id/eprint/122807/) |
| Memory-guided action | Transfer of learning | When a motor skill moved from the right to the left hand, DMN regions returned to nearly the same position in a connectivity manifold, while motor regions did not | [Rezaei et al. 2025, PLOS Biol](https://journals.plos.org/plosbiology/article?id=10.1371%2Fjournal.pbio.3003310) |
| Memory-guided action | Sender vs receiver subregions | Receiver-like DMN subregions engage in perceptually grounded face decisions; sender-like subregions engage in memory-guided decisions and couple with sensorimotor systems | [Zhang et al. 2026, PNAS](https://www.news-medical.net/news/20260407/Brain-study-reveals-sender-and-receiver-roles-in-default-mode-network.aspx) |
| Memory-guided action | Perception with priors | At 7T, prior knowledge made DMN responses to ambiguous images more distinct and more similar to the matching prior | [González-García et al. 2018, eLife](https://digibug.ugr.es/handle/10481/100020) |
| Integration over time | Narrative sense-making | DMN integrates incoming input with prior knowledge over long timescales to build situation models; shared interpretations produce shared DMN responses | [Yeshurun, Nguyen & Hasson 2021](https://hassonlab.princeton.edu/bibcite/export/bibtex/bibcite_reference/71); [Nguyen et al. 2019](https://pmc.ncbi.nlm.nih.gov/articles/PMC6287615) |
| Integration over time | Event segmentation | Event boundaries in long-timescale regions such as angular gyrus and posterior medial cortex trigger hippocampal encoding that predicts later recall | [Baldassano et al. 2017](https://pmc.ncbi.nlm.nih.gov/articles/PMC5558154) |
| Integration over time | Offline replay | MEG replay bursts occur during DMN and parietal-alpha states | [Higgins et al. 2021](https://www.neuroscience.ox.ac.uk/publications/1146806/modal) |
| Generative cognition | Creativity | sEEG in 13 patients: stimulating DMN sites lowered the originality of alternate-uses answers without changing fluency or mind wandering | [Bartoli et al. 2024, Brain](https://pmc.ncbi.nlm.nih.gov/articles/PMC11449134/) |
| Body and brain state | Allostasis and interoception | DMN and salience network together form an intrinsic allostatic–interoceptive system, replicated at 7T | [Kleckner et al. 2017](https://pmc.ncbi.nlm.nih.gov/articles/PMC5624222); [7T replication 2023](https://pmc.ncbi.nlm.nih.gov/articles/PMC10401932/) |
| Body and brain state | Consciousness | Conscious states show balanced transitions between DMN and dorsal attention network; anaesthesia and disorders of consciousness isolate both from this "temporal circuit" | [Huang et al. 2020](https://pmc.ncbi.nlm.nih.gov/articles/PMC7065875) |
| Body and brain state | Arousal | A subcortical "default ascending arousal network" (brainstem, hypothalamus, thalamus, basal forebrain) is structurally and functionally linked to the DMN | [Edlow et al. 2024](https://scholars.mssm.edu/en/publications/multimodal-mri-reveals-brainstem-connections-that-sustain-wakeful/) |

**Memory-guided cognition is the strongest unifying thread.** Commentators on the autopilot work framed the DMN as important whenever cognition is guided by representations from memory, with frontoparietal regions active during rule acquisition and DMN during rule application ([PNAS commentary](https://pmc.ncbi.nlm.nih.gov/articles/PMC5715795)). The 2025 transfer-of-learning result extends this to motor skill: the authors propose the DMN judges how similar a new context is to an old one and retrieves the relevant strategy ([PLOS Biology primer](https://journals.plos.org/plosbiology/article?id=10.1371%2Fjournal.pbio.3003310)). The 2026 sender–receiver work gives this a directional, network-level form that fits the Paquola anatomy in section 2.

**Perception is not outside the DMN's remit.** The 7T Mooney-image study placed early visual cortex and DMN at the two ends of a stable representational hierarchy, with DMN content shaped by the prior ([González-García et al. 2018](https://digibug.ugr.es/handle/10481/100020)). Its reviewers singled out the point that transmodal cortex helps process meaning from external information ([eLife peer review](https://elifesciences.org/articles/36068/peer-reviews)).

**Long-timescale integration links narrative, memory and language.** Event timescales lengthen from seconds to minutes along the cortical hierarchy, and familiar narratives produce anticipatory reinstatement of event patterns ([Baldassano et al. 2017](https://hassonlab.princeton.edu/sites/g/files/toruqf3591/files/documents/Baldassano_et_al_Neuron_2017.pdf)). Follow-up work suggests the DMN fractionates into fast and slow event-timescale subnetworks ([Geerligs et al., preprint](https://zenodo.org/records/4508142/files/Nested_state_hierarchy.pdf)). A December 2025 preprint using language-model coherence signals reports that slow "drift" predictions dominate in DMN hubs ([arXiv 2512.20481](https://arxiv.org/pdf/2512.20481v1)).

**Creativity now has causal support.** In the Bartoli study, DMN recruitment differed by task: strongest during covert idea search for creativity, but during later recall for mind wandering ([bioRxiv version](https://pmc.ncbi.nlm.nih.gov/articles/PMC10541614/)). Gamma increases came mainly from lateral DMN sites, while theta effects were task-specific ([Brain 2024](https://cris.iucc.ac.il/en/publications/default-mode-network-electrophysiological-dynamics-and-causal-rol/)).

**Body and brain state are the most surprising expansion.** Kleckner et al. argue the DMN's domain generality follows from its role in predicting and regulating the body, noting that many system hubs are rich-club members ([Kleckner et al. 2017, Table 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC5624222/table/T1)). Edlow's group identified the ventral tegmental area as a widely connected hub at the nexus of the arousal network and DMN, and is trialling its stimulation in coma ([MGH press release](https://massgeneral.org/news/brain-imaging-study-connections-critical-human-consciousness)). In anaesthetised macaques, network maps stay intact but their timing changes, with the DMN carrying a consciousness-level signature ([Communications Biology 2024](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC11164921/)).

## 5. Unifying frameworks

Current frameworks converge on one idea: the DMN uses its position far from sensory input to build and broadcast internal models (of situations, the self, the body) that guide behaviour when input is absent, ambiguous or familiar. They differ on what is modelled and on whether the DMN is one system or several.

| Framework | Core claim | Network-level signature to look for | Source |
| --- | --- | --- | --- |
| Topographical, "distant from input" | DMN's location at the transmodal end of the principal gradient lets it support cognition independent of, or beyond, current input | Function scales with gradient position; gradient compression or shifts in disorders | [Smallwood et al. 2021](https://eprints.whiterose.ac.uk/178071/1/Smallwood_V7_final_edits2.docx); [Margulies et al. 2016](https://nac.spl.harvard.edu/publications/situating-default-mode-network-along-principal-gradient-macroscale-cortical) |
| Integrative internal narrative | DMN integrates and broadcasts memory, language and semantic representations into a coherent internal narrative | Connector hubs linking subnetworks; suppression by salience network then rebound | [Menon 2023](https://pmc.ncbi.nlm.nih.gov/articles/PMC10524518/) |
| Sense-making | DMN merges incoming input with prior knowledge over long timescales into context-dependent situation models, shared across people | Long temporal receptive windows; inter-subject correlation that tracks shared interpretation | [Yeshurun et al. 2021](https://pmc.ncbi.nlm.nih.gov/articles/PMC7959111) |
| Allostasis and interoception | DMN and salience network form one system that predicts and regulates the body's needs, which explains why both look domain-general | Visceromotor hubs overlapping rich club; links to brainstem and hypothalamus | [Kleckner et al. 2017](https://www.affective-science.org/pubs/2017/kleckner-et-al-nature-2017.pdf) |
| Dual architecture | DMN has an input-receiving rim, an insulated core, and output balanced across the sensory hierarchy; subregions split into senders and receivers | Directed-connectivity asymmetries; regional heterogeneity in cytoarchitecture | [Paquola et al. 2025](https://www.ndcn.ox.ac.uk/publications/2082626/modal); [Zhang et al. 2026](https://www.news-medical.net/news/20260407/Brain-study-reveals-sender-and-receiver-roles-in-default-mode-network.aspx) |
| Parallel distributed networks | The canonical DMN is a blurred average of domain-specialised networks (DN-A spatial and episodic, DN-B social) | Within-person dissociations that vanish in group averages | [DiNicola & Buckner 2021](https://pmc.ncbi.nlm.nih.gov/articles/PMC8274557) |

Menon's synthesis is the most explicitly network-dynamical. Its unifying model has four themes: salience-driven switching, DMN nodes linking several cognitive functions, integration into an internal narrative, and DMN hubs sustaining frames of thought ([Menon 2023, Figure 7](https://pmc.ncbi.nlm.nih.gov/articles/PMC10524518/figure/F7)). He also stresses that subnetworks are not fully segregated, with convergence zones acting as connector hubs in interdigitated, multiplexed circuits ([reading notes on Menon 2023](https://oook.info/allNotebooks25x25/Neuron_2023_MenonNotebook.html)).

The frameworks are more compatible than they look. The allostasis account assigns body-related predictions to less-laminated limbic cortex, which fits the Paquola insulated core, and the sense-making account's long timescales fit the gradient apex. The live disagreement is granularity: whether there is one integrative DMN with multiplexed subnetworks, as Menon argues, or several parallel networks that only look unified at low resolution, as Buckner's group argues.

## 6. Causal and perturbation evidence

Causal evidence has grown quickly since 2020, but it is patchy: perturbing a single DMN node often does little, while perturbations that act on whole-network synchrony or on the salience–DMN interface have large effects.

| Perturbation | What happened | Source |
| --- | --- | --- |
| Electrical stimulation of human posteromedial cortex | No observable behavioural or subjective effects inside PMC, even at sites responsive during autobiographical recall; adjacent sites gave motor or visual effects | [Foster & Parvizi 2017](https://pmc.ncbi.nlm.nih.gov/articles/PMC5317378) |
| Seizures and 50-Hz stimulation in dorsal PCC (BA 31) | Reproducible altered sense of self (self-dissociation) | [Parvizi et al. 2021, PNAS](https://pmc.ncbi.nlm.nih.gov/articles/PMC8307613) |
| Stimulation of DMN sites during creative tasks | Lower originality, unchanged fluency and mind wandering | [Bartoli et al. 2024](https://pmc.ncbi.nlm.nih.gov/articles/PMC11449134/) |
| Optogenetic stimulation of rat anterior insula | DMN suppressed; insula–DMN and within-DMN connectivity reduced | [Menon et al. 2023](https://pmc.ncbi.nlm.nih.gov/articles/PMC9935890) |
| Optogenetic activation of basal forebrain PV+ neurons in rats | DMN activated; animals shifted to self-directed behaviours | [Lozano-Montes et al. 2020](https://www.epfl.ch/labs/lsym/wp-content/uploads/2021/02/1-s2.0-S2211124720313486-main.pdf) |
| Psilocybin, precision functional mapping (about 18 scans per person) | Over threefold larger acute FC change than methylphenidate, strongest in DMN; persistent drop in anterior hippocampus–DMN connectivity for weeks | [Siegel et al. 2024, Nature](https://profiles.wustl.edu/en/publications/psilocybin-desynchronizes-thehuman-brain/) |
| TMS to dlPFC targets inside default vs salience networks | Network-specific local effects; both raised default–salience connectivity, far more after default-target TMS | [Nature Mental Health 2023](https://www.nature.com/articles/s44220-023-00046-8.pdf) |
| Accelerated iTBS for depression (SAINT/SNT) | Targets the left dlPFC spot most anticorrelated with subgenual ACC, a DMN-linked region | [Cole et al. 2020](https://psychiatryonline.org/doi/10.1176/appi.ajp.2019.19070720); [SNT RCT](https://ajp.psychiatryonline.org/doi/10.1176/appi.ajp.2021.20101429) |

Two lessons stand out for a network write-up. First, the null PMC stimulation result alongside the strong psilocybin and insula effects suggests DMN function lives in its distributed synchrony and its coupling to other networks more than in any one node. Psilocybin's effect, for example, came from desynchronisation that reduced within-network correlations and between-network anticorrelations, dissolving network distinctions ([Siegel et al. 2024](https://profiles.wustl.edu/en/publications/psilocybin-desynchronizes-thehuman-brain/)).

Second, single DMN regions are internally heterogeneous. Intracranial recordings in PMC found separate populations that are suppressed during external attention, active at rest, or active at the transition from task to rest ([Daitch & Parvizi 2018](https://pmc.ncbi.nlm.nih.gov/articles/PMC5939096)). Precision mapping also shows that network topography itself can be a clinical variable: the salience network is expanded nearly twofold in most individuals with depression, a stable trait even before onset ([Lynch et al. 2024](https://experts.umn.edu/en/publications/frontostriatal-salience-network-expansion-in-individuals-in-depre/)). The psilocybin hippocampus–DMN change normalised by six months ([preprint](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC10493007/)).

## 7. Implications for network neuroscience modeling

For a modeling exercise, the DMN is a useful test case because several of its signature properties (gradient apex, hub status, average controllability, salience-driven suppression) can each be reproduced or tested with standard tools. The table lists angles you could cite or try, roughly from simplest to most involved.

| Modeling angle | What to compute | What the literature predicts for the DMN | Anchor paper |
| --- | --- | --- | --- |
| Structure–function prediction | Simulate FC from a structural connectome with a neural-mass or Hopf model; compare with empirical FC | SC used as couplings reproduces much of resting FC, and the DMN is among the most robust functional networks | [Honey et al. 2009](https://pmc.ncbi.nlm.nih.gov/articles/PMC2634800) |
| Regional heterogeneity | Scale local synaptic parameters by T1w/T2w myelin or cytoarchitecture | Hierarchical heterogeneity substantially improves model fit and captures the sensory–association axis | [Demirtaş et al. 2019](https://nottingham-repository.worktribe.com/output/1529307/hierarchical-heterogeneity-across-human-cortex-shapes-large-scale-neural-dynamics) |
| Gradients | Diffusion-map embedding of FC, for example with BrainSpace | DMN at the transmodal apex of gradient 1; note PCA can rank the somatomotor–visual axis first | [Vos de Wael et al. 2020](https://www.nature.com/articles/s42003-020-0794-7) |
| Hubs and rich club | Degree, participation coefficient, rich-club coefficient against null networks | Precuneus/PCC and cingulate among rich-club members; targeted lesions cost more efficiency than random ones | [van den Heuvel & Sporns 2011](https://www.nature.com/articles/nrn3152) |
| Network control | Average and modal controllability per node from the SC matrix | DMN nodes are strong average controllers; frontoparietal and cingulo-opercular nodes are modal controllers | [Gu et al. 2015](https://pdf.arxiv.org/pdf/1406.5197) |
| Directed signal flow | Regression DCM or another effective-connectivity method on resting data | DMN output spread evenly across hierarchy levels; distinct sender and receiver subregions | [Paquola et al. 2025](https://pubmed.ncbi.nlm.nih.gov/39875581/); [Zhang et al. 2026](https://www.news-medical.net/news/20260407/Brain-study-reveals-sender-and-receiver-roles-in-default-mode-network.aspx) |
| Perturbation and E/I balance | Stimulate a salience node (anterior insula) in a whole-brain model; vary inter-regional E/I coupling | In a 426-region mouse model, insula stimulation suppressed retrosplenial, ventral cingulate and prelimbic cortex only within a band of E-to-I vs E-to-E coupling ratios (about 1.2 to 2.8); retrosplenial cortex was the most fragile hub | [Nghiem & Menon 2025, bioRxiv](https://www.biorxiv.org/content/10.1101/2025.04.16.649208v2.full) |
| Preprocessing sensitivity | Run analyses with and without global signal regression; look for travelling waves | DMN–DAN anticorrelation depends partly on GSR and may reflect a global propagating pattern | [Murphy & Fox 2017](https://pmc.ncbi.nlm.nih.gov/articles/PMC5489207); [Bolt et al. 2022](https://www.nature.com/articles/s41593-022-01118-1.pdf) |
| Parcellation sensitivity | Repeat key metrics with a group atlas and an individual-level parcellation | Group "Default" parcels blend DN-A, DN-B and neighbours; effects may sharpen or split | [Du et al. 2024](https://pmc.ncbi.nlm.nih.gov/articles/PMC10441314) |

The Nghiem and Menon preprint deserves a specific mention because it bridges the rat optogenetics in section 6 and whole-brain modeling. It uses The Virtual Brain with adaptive exponential mean-field nodes on the Allen mouse connectome, and finds that inhibitory conductance in retrosplenial cortex is critical: lowering it from 5 to 4.5 nS disrupted suppression ([bioRxiv 2025](https://www.biorxiv.org/content/10.1101/2025.04.16.649208v2.full)). It is unreviewed and omits interneuron subtypes and most neuromodulators, so treat it as a template rather than a result.

A reasonable framing for an appendix is that the DMN is a stringent benchmark for whole-brain models. A model that captures it should reproduce three things together: its position at the gradient apex, its suppression and rebound under salience-network drive, and its cooperative coupling with control networks during memory-guided tasks. Among the work reviewed here, structure–function models address the first, the Nghiem and Menon preprint addresses the second, and none tests the third directly.

## 8. Open questions and controversies

Six open questions recur across the recent literature, and each is a natural "limitations" line for an appendix.

1. **One network or several?** Menon describes one integrative DMN with multiplexed, interdigitated subnetworks linked by connector hubs. Buckner's group argues the canonical DMN is a blur of parallel, domain-specialised networks. The answer decides whether "the DMN" should be one node set in a model or several.
2. **What is being modelled?** Candidate contents include an internal narrative, situation models, the body's future needs, and abstract task states. The frameworks in section 5 rarely make competing predictions that one experiment could separate.
3. **Is anticorrelation neural?** Global signal regression can create anticorrelations, while global-wave accounts treat DMN–DAN antagonism as a phase of a brain-wide pattern. Intracranial data support real antagonism at fast timescales, but its relation to slow BOLD anticorrelation is unsettled.
4. **Where does causal leverage sit?** Stimulating posteromedial cortex alone often has no observable effect, while network-wide manipulations (psilocybin, insula drive) have large ones. Human causal data also come mainly from small epilepsy cohorts, such as the 13 patients in the creativity study.
5. **How good is the animal homology?** Rodent work anchors the DMN in retrosplenial cortex, but subdivisions of retrosplenial and medial prefrontal cortex have been assigned to both salience network and DMN in different studies ([Menon et al. 2023](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC9935890/)).
6. **How general are the new anatomical results?** The Paquola cytoarchitecture rests on one post-mortem brain, and the 2026 sender–receiver subdivision is new and not yet independently replicated.

## 9. Annotated reading list

If you read only three, start with Menon 2023 for the synthesis, Smallwood et al. 2021 for the topographical view, and Paquola et al. 2025 for the network anatomy. The list runs newest first.

| Year | Paper | Why read it |
| --- | --- | --- |
| 2026 | [Zhang et al., PNAS: sender–receiver subdivisions of the DMN](https://www.news-medical.net/news/20260407/Brain-study-reveals-sender-and-receiver-roles-in-default-mode-network.aspx) | Directional split of DMN subregions into perception-linked receivers and memory-linked senders |
| 2025 | [Nghiem & Menon, bioRxiv: biophysical mechanisms of DMN function](https://www.biorxiv.org/content/10.1101/2025.04.16.649208v2.full) | Whole-brain mean-field model of salience-driven DMN suppression and its E/I failure modes |
| 2025 | [Paquola et al., Nature Neuroscience](https://pubmed.ncbi.nlm.nih.gov/39875581/) | Cytoarchitecture, diffusion wiring and effective connectivity of the DMN; receiver rim and insulated core |
| 2025 | [Rezaei et al., PLOS Biology (with primer)](https://journals.plos.org/plosbiology/article?id=10.1371%2Fjournal.pbio.3003310) | DMN connectivity patterns reinstated during transfer of motor learning |
| 2024 | [Bartoli et al., Brain](https://pmc.ncbi.nlm.nih.gov/articles/PMC11449134/) | Intracranial recording and stimulation showing a causal DMN role in original ideas |
| 2024 | [Siegel et al., Nature](https://escholarship.org/uc/item/92g6r539) | Psilocybin desynchronises the DMN; persistent hippocampus–DMN decoupling |
| 2024 | [Edlow et al., Science Translational Medicine](https://scholars.mssm.edu/en/publications/multimodal-mri-reveals-brainstem-connections-that-sustain-wakeful/) | Subcortical default ascending arousal network wired to the DMN |
| 2024 | [Du et al., DU15NET parcellation](https://surfer.nmr.mgh.harvard.edu/fswiki/CorticalParcellation_DU15NET) | Individual-level 15-network atlas separating DN-A, DN-B and neighbours |
| 2023 | [Menon, Neuron: 20 years of the DMN](https://pmc.ncbi.nlm.nih.gov/articles/PMC10524518/) | The main recent synthesis; internal-narrative model and triple-network switching |
| 2023 | [Menon et al., Nature Communications](https://www.nature.com/articles/s41467-023-36616-8.pdf) | Optogenetic causal test of insula-driven DMN suppression in rats |
| 2022 | [Bolt et al., Nature Neuroscience](https://www.nature.com/articles/s41593-022-01118-1.pdf) | Three spatiotemporal patterns that subsume gradients and anticorrelation |
| 2021 | [Smallwood et al., Nature Reviews Neuroscience](https://eprints.whiterose.ac.uk/id/eprint/178071/) | Topographical account: DMN function follows from distance from input |
| 2021 | [Yeshurun, Nguyen & Hasson, Nature Reviews Neuroscience](https://pmc.ncbi.nlm.nih.gov/articles/PMC7959111) | Sense-making account built on long-timescale integration |
| 2021 | [Higgins et al., Neuron](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC7927915/) | Replay bursts timed to DMN states in MEG |
| 2019 | [Buckner & DiNicola, Nature Reviews Neuroscience](https://www.doi.org/10.1038/S41583-019-0212-7) | Updated anatomy and the case for multiple interwoven networks |
| 2016 | [Margulies et al., PNAS](https://eprints.whiterose.ac.uk/107448) | The principal gradient with the DMN at its apex |
| 2015 | [Gu et al., Nature Communications](https://pmc.ncbi.nlm.nih.gov/articles/PMC4600713) | Network control theory; DMN as average-controllability hubs |
