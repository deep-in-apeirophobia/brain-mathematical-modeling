# Large-scale brain networks, how they switch, and what a simulator can take from them

Checked 1 January 2027. Every source below was opened as a PubMed/Europe PMC record or as full text. The table says which. **[F]** means the specific claim was checked in the full text, **[A]** in the abstract only. "Inference" marks my own reasoning.

**Short version.** The networks are well replicated as patterns of correlated activity. Default-mode suppression during external tasks is real neural suppression. How one network suppresses another in humans is not settled: no study reviewed here identifies the pathway. The popular account, in which the salience network throws the switch, rests mainly on lag-based fMRI, one DCM replication, lesion correlations and one rat experiment. No reviewed study predicts a full set of empirical task maps from a diffusion connectome plus neural dynamics. The high accuracies in the literature come from functional connectivity plus the *observed* activity of all other regions.

## 1. The networks

A "network" here means regions whose slow fMRI fluctuations correlate at rest. That definition does not imply one function, a direct wire, or a direction of influence.

### Dorsal attention (DAN)
- **Members:** intraparietal sulcus (IPS) and superior parietal lobule, frontal eye fields (FEF), and the motion-sensitive area MT+. [Fox 2005](https://doi.org/10.1073/pnas.0504136102) used IPS, FEF and MT+ as its three "task-positive" seeds (n = 10) [F].
- **Measured role:** preparing and applying goal-directed selection of stimuli and responses ([Corbetta & Shulman 2002](https://doi.org/10.1038/nrn755), review) [A]. The bilateral system appears in resting data without any task ([Fox 2006](https://doi.org/10.1073/pnas.0604187103)) [A].

### Ventral attention (VAN)
- **Members:** right temporoparietal junction (TPJ) and right ventral frontal cortex [F, Fox 2006].
- **Measured role:** detecting behaviourally relevant, especially unexpected, stimuli. Corbetta & Shulman called it a "circuit breaker" for the dorsal system; that is an interpretation. It is suppressed during focused attention ([Corbetta, Patel & Shulman 2008](https://doi.org/10.1016/j.neuron.2008.04.017), review) [A]. So TPJ should not simply rise with attentional effort.

### Salience and cingulo-opercular: two names, partly two systems
- **Salience** ([Seeley 2007](https://doi.org/10.1523/JNEUROSCI.5587-06.2007); 14 subjects for seed analysis, 21 for ICA): orbital frontoinsula and dorsal anterior cingulate (dACC), coupled to extended amygdala, ventral striatopallidum, dorsomedial thalamus, hypothalamus and midbrain. Its dACC node correlated with pre-scan anxiety [F].
- **Cingulo-opercular** ([Dosenbach 2006](https://doi.org/10.1016/j.neuron.2006.04.031), ten tasks, 183 subjects; [2007](https://doi.org/10.1073/pnas.0704320104); [2008](https://doi.org/10.1016/j.tics.2008.01.001)): dACC/medial superior frontal cortex, anterior insula/frontal operculum and anterior prefrontal cortex. It carried start cues and activity sustained over whole task blocks, so it was read as holding the task set [A].
- **Relation:** [Power 2011](https://doi.org/10.1016/j.neuron.2011.09.006) found two neighbouring subgraphs. The likely control one is more dorsal in the insula and more anterior and ventral in cingulate cortex. The authors called the labels "provisional" [F].
- The same group now calls cingulo-opercular the **action-mode network** ([Dosenbach 2025](https://doi.org/10.1038/s41583-024-00895-x)) [A]. That is a proposed reinterpretation, not a consensus.

### Frontoparietal control (FPN, "central executive")
- **Members:** dorsolateral prefrontal cortex, anterior prefrontal cortex, inferior parietal lobule and part of anterior cingulate. [Vincent 2008](https://doi.org/10.1152/jn.90355.2008) (three datasets, n = 105) found it physically interposed between the DAN and the default/hippocampal system [A].
- **Measured role:** start-cue and error signals, consistent with trial-by-trial adjustment ([Dosenbach 2007](https://doi.org/10.1073/pnas.0704320104)) [A].
- **Overlap with multiple-demand cortex:** [Duncan 2010](https://doi.org/10.1016/j.tics.2010.01.004) reviews a frontoparietal pattern common to many hard tasks. [Fedorenko 2013](https://doi.org/10.1073/pnas.1315235110) confirmed it within individuals, in the same voxels across tasks (40 on the localizer, 13–16 on each other task) [F]. Multiple-demand is defined by task activation, so it need not match one resting network.

### Default mode (DMN)
- **Members:** posterior cingulate/precuneus, medial prefrontal cortex, angular gyrus/inferior parietal lobule, lateral temporal cortex and the medial temporal lobe (regions listed in Andrews-Hanna 2010, below) [F].
- **Measured role:** activity falls in many externally directed tasks. [Raichle 2001](https://doi.org/10.1073/pnas.98.2.676) used PET oxygen extraction to argue that rest is a baseline, not a hidden activation [A]. The network is active in autobiographical memory, imagining the future and thinking about others ([Buckner 2008](https://doi.org/10.1196/annals.1440.011), review) [A].
- **Subsystems** ([Andrews-Hanna 2010](https://doi.org/10.1016/j.neuron.2010.02.005); discovery n = 28, test n = 45) [F]:
  - Core: posterior cingulate and anterior medial prefrontal cortex.
  - Dorsomedial prefrontal: dorsomedial prefrontal cortex, TPJ, lateral temporal cortex, temporal pole.
  - Medial temporal: hippocampal formation, parahippocampal and retrosplenial cortex, posterior inferior parietal lobule, ventromedial prefrontal cortex.
- **It is not purely "task-negative".** It rose during large, demanding task switches ([Crittenden 2015](https://doi.org/10.7554/eLife.06481)) [A].

### Visual, somatomotor, limbic
- **Visual and somatomotor** networks are local and follow topographic maps ([Yeo 2011](https://doi.org/10.1152/jn.00338.2011), 1,000 subjects) [A]. Motor cortex also contains inter-effector zones coupled to the cingulo-opercular network ([Gordon 2023](https://doi.org/10.1038/s41586-023-05964-2)) [A].
- **Limbic** in this scheme means only orbitofrontal cortex and temporal pole. Yeo and colleagues flag both as regions of fMRI signal loss and distortion, leaving the network uncertain [F]. It does not include amygdala or hippocampus.

### What the Yeo/Schaefer labels merge
[Schaefer 2018](https://doi.org/10.1093/cercor/bhx179) built parcels from 1,489 people and gave each the Yeo network it overlapped most [F]. The consequences:

| Label | What it hides |
|---|---|
| `SalVentAttn` | Yeo says this is "likely an aggregate" of salience and cingulo-opercular networks, as well as ventral attention [F]. |
| `Default` | All three subsystems. |
| `SomMot` | Includes auditory and posterior insular cortex. Yeo could not exclude signal blurring as the cause [F]. |
| `DorsAttn_Post` | IPS, superior parietal and MT+-like territory share one label. Use coordinates to separate them. |
| `Limbic` | Orbitofrontal and temporal-pole cortex, not the classical limbic system. |

These are cortical parcels only. [Uddin 2019](https://doi.org/10.1007/s10548-019-00744-6) documents how the anterior insula alone is assigned to three differently named networks [F].

In this project's `connectome.npz` (100 cortical parcels plus 14 subcortical and cerebellar regions), `SalVentAttn` has 12 parcels. By name, `TempOccPar` ×2 (right) is the best TPJ candidate, `FrOperIns` ×3 is insula/operculum, and `Med` ×5 is medial frontal/cingulate. I read the labels, not the anatomy: check centroids first.

## 2. Switching and suppression

### Resting anticorrelation: the sign depends on processing
[Fox 2005](https://doi.org/10.1073/pnas.0504136102) reported opposed task-positive and task-negative systems at rest. [Murphy 2009](https://doi.org/10.1016/j.neuroimage.2008.09.036) proved that after global signal regression, correlations with a seed must sum to a negative value, and concluded that the step most likely caused the anticorrelations [A]. In reply, [Fox 2009](https://doi.org/10.1152/jn.90777.2008) found features that the step does not explain [A]. [Chai 2012](https://doi.org/10.1016/j.neuroimage.2011.08.048) recovered anticorrelations without it, using another noise correction (n = 15) [F]. A later paper by authors from both sides concludes there is no single right pipeline ([Murphy & Fox 2017](https://doi.org/10.1016/j.neuroimage.2016.11.052)) [A].

**Use:** low or negative DMN–DAN coupling is a reasonable target. Its exact value is not a biological constant.

### Suppression during tasks: established
- **It scales with difficulty.** Deactivation grew as targets became harder to tell apart, came faster or loaded memory more ([McKiernan 2003](https://doi.org/10.1162/089892903321593117)) [A]. It was transient and linearly graded with visual-motion difficulty, and absent in the easiest condition ([Singh & Fawcett 2008](https://doi.org/10.1016/j.neuroimage.2008.01.051)) [A].
- **It is neural.** Three patients showed more high-frequency power (76–200 Hz) in default areas at rest than in tasks ([Miller 2009](https://doi.org/10.1073/pnas.0902071106)) [A]. In 14 patients, 60–140 Hz suppression tracked task complexity and performance ([Ossandón 2011](https://doi.org/10.1523/JNEUROSCI.2483-11.2011)) [F]. Posteromedial sites were suppressed during arithmetic but differed in what activated them ([Dastjerdi 2011](https://doi.org/10.1073/pnas.1017098108)) [A].
- **It comes late.** In six patients, DMN deactivation lagged DAN activation by about 200 ms ([Raccah 2018](https://doi.org/10.1523/JNEUROSCI.0079-18.2018)) [A]. In 31 patients, responses peaked first in the DAN, then salience, then the DMN. Stronger lagged negative DAN–DMN coupling went with better sustained attention; salience–DMN coupling did not ([Kucyi 2020](https://doi.org/10.1038/s41467-019-14166-2)) [F].

### Lapses: more default activity is not always worse
Slower responses came with less DMN deactivation, and with reduced pre-stimulus cingulate and right prefrontal activity ([Weissman 2006](https://doi.org/10.1038/nn1727)) [A]. But [Esterman 2013](https://doi.org/10.1093/cercor/bhs261) found *higher* DMN activity in the stable, less error-prone state, with errors likelier when it rose too far [A]. The earlier project notes also cite an ABCD analysis in which slow trials showed *more* DMN suppression; I did not recheck it. A rule of "DMN up, therefore lapse" is too simple.

### The salience-switch hypothesis: influential, causally weak in humans
**For it**
- [Sridharan 2008](https://doi.org/10.1073/pnas.0800005105): right frontoinsula responded earlier than executive and default nodes and was a Granger-causal outflow hub, in three datasets (n = 18, 13, 22) [F]. [Menon & Uddin 2010](https://doi.org/10.1007/s00429-010-0262-0) turned this into a theory [A].
- [Goulden 2014](https://doi.org/10.1016/j.neuroimage.2014.05.052): dynamic causal modelling of resting data agreed in two datasets [A].
- [Bonnelle 2012](https://doi.org/10.1073/pnas.1113455109): in 57 patients with brain injury, lower integrity of the right insula–dACC/preSMA tract predicted less DMN deactivation during stopping (r = −0.47 between integrity and precuneus/posterior cingulate activity) [F].
- [Menon 2023](https://doi.org/10.1038/s41467-023-36616-8): optogenetic stimulation of anterior insula suppressed the DMN in male rats (9 stimulated, 7 controls) [F]. This is the strongest causal evidence, but in rats and under artificial drive.

**Against it, or limiting it**
- Granger causality depends on timing, and blood-flow delays vary. In simulated fMRI, lag-based methods "perform very poorly" ([Smith 2011](https://doi.org/10.1016/j.neuroimage.2010.08.063)) [A].
- [Chen 2013](https://doi.org/10.1073/pnas.1311772110) combined TMS with fMRI (n = 22). Exciting the *executive* node (posterior middle frontal gyrus) produced negative DMN coupling, mainly with medial prefrontal cortex. Exciting the chosen *salience* node did not. That node was anterior middle frontal gyrus, because insula is not accessible to TMS, and there was no sham for the repetitive TMS [F]. The result supports executive-to-DMN control and leaves the insula untested.
- Kucyi's order (DAN, then salience, then DMN) does not fit a model where the insula always fires first. Inference: peak order is weak evidence about cause.

### Circuit mechanism: plausible parts, unproven whole

| Step | Status |
|---|---|
| Long-range excitation can recruit local inhibition | **Measured in mice.** Cingulate axons activate GABA circuits in visual cortex, facilitating at the focus and suppressing nearby ([Zhang 2014](https://doi.org/10.1126/science.1254126)) [A]. Callosal input drives feedforward inhibition in prefrontal cortex ([Anastasiades 2018](https://doi.org/10.1016/j.celrep.2017.12.073)) [A]. |
| Thalamus can do the same | **Measured in mice.** Mediodorsal thalamus drives parvalbumin-mediated feedforward inhibition in dACC ([Delevich 2015](https://doi.org/10.1523/JNEUROSCI.4565-14.2015)) [A]. |
| Local inhibition matters for human DMN deactivation | **Correlational.** Higher posterior cingulate GABA, and lower glutamate, went with stronger deactivation (n = 24) ([Hu 2013](https://doi.org/10.1523/JNEUROSCI.1973-13.2013)) [F]. |
| Basal forebrain route | **Measured in rodents, and it promotes the DMN state.** Its gamma activity leads cingulate cortex ([Nair 2018](https://doi.org/10.1073/pnas.1712431115), 16 rats) [F]; stimulating its parvalbumin cells drives DMN-like behaviour ([Lozano-Montes 2020](https://doi.org/10.1016/j.celrep.2020.108359)) [A]. Less drive could therefore release the DMN state. That last step is inference. |
| DAN, FPN or salience axons suppress human DMN by exciting its interneurons | **Hypothesis.** I found no direct human measurement. |

## 3. How well structure predicts function

**Resting connectivity: moderately.** In five people, [Honey 2009](https://doi.org/10.1073/pnas.0811168106) found structure–function correlations of r = 0.66 with 66 regions, falling to 0.36 with 998 (0.82 and 0.53 if absent or inconsistent links are excluded). Their dynamical model matched empirical connectivity at r = 0.70 for directly linked low-resolution pairs but only 0.23 for indirectly linked pairs [F]. Strong functional links often lack a direct tract. [Suárez 2020](https://doi.org/10.1016/j.tics.2020.01.008) reviews the link as imperfect and argues that current models lack necessary biological detail [A].

**Activity flow: accurate, but it answers a different question.** It predicts one region's activation as the connectivity-weighted sum of the *measured* activations of all other regions. In [Cole 2016](https://doi.org/10.1038/nn.4406) (100 people, seven tasks) [F]:

| Connectivity estimate | Mean r per person | r after group averaging |
|---|---|---|
| Pearson correlation | 0.48 | 0.66 |
| Multiple regression | 0.69 | 0.91 |

These numbers are not a benchmark for a model that receives only a stimulus. [Ito 2017](https://doi.org/10.1038/s41467-017-01000-w) extended the idea to task-rule information [A]. [Sanchez-Romero 2023](https://doi.org/10.1016/j.neuroimage.2023.120300) (n = 176) reached median r = 0.82 with a causally informed estimate. Its correlation-based version had r = 0.57 but R² = −710: the pattern was right and the amplitude wildly wrong [F]. **Report R² or error alongside r.**

**Empirical neural networks.** [Ito 2022](https://doi.org/10.1038/s41467-022-28323-7) built a task-performing network from fMRI-estimated connectivity. It started from stimulus and rule activations and decoded the correct motor response at 62.7% (right hand, p = 0.03) and 77.6% (left hand) [F]. This is the closest precedent for input-to-output simulation, but it uses functional, not structural, connections.

**Statistical prediction.** [Tavor 2016](https://doi.org/10.1126/science.aad8127) predicted individual task maps from task-free MRI in 98 people [F]. [Ngo 2022](https://doi.org/10.1016/j.neuroimage.2021.118849) reported that "a previously published benchmark" was no better than the group-average map, while their network approached scan–rescan reliability [A]. The abstract does not name the benchmark. **A group-average map is a mandatory baseline.** Diffusion connectivity alone can predict visual category responses voxel by voxel ([Saygin 2011](https://doi.org/10.1038/nn.3001); [Osher 2016](https://doi.org/10.1093/cercor/bhu303)) [A], but through regression trained on activation, not dynamics.

**Mechanistic whole-brain task models: few.**
- [Ulloa & Horwitz 2016](https://doi.org/10.3389/fninf.2016.00032) embedded a hand-built visual short-term-memory model in The Virtual Brain's 998-node connectome [F]. I found no whole-cortex map correlation reported in the parts I checked.
- [Deco 2014](https://doi.org/10.1523/JNEUROSCI.5068-13.2014) is the most useful precedent. Without local tuning of feedback inhibition, stimulating random regions systematically *activated* the DMN, because its nodes are structural hubs. Tuning inhibition prevented that and improved the resting fit. They also tested long-range excitation onto inhibitory pools [F]. The stimulated tasks were hypothetical, and preventing coactivation is not the same as producing deactivation.

My searches were targeted, not systematic, so a recent model could have been missed.

## 4. Testing whether two brain maps match

Neighbouring regions have similar values, so 100 parcels are far fewer than 100 independent points. Ordinary p-values treat them as independent and come out too small.

- **Spin test** ([Alexander-Bloch 2018](https://doi.org/10.1016/j.neuroimage.2018.05.070)): rotate the map randomly on the cortical sphere, keeping its smoothness. It works only on cortical surfaces, not on maps combining cortex and subcortex [F].
- **BrainSMASH** ([Burt 2020](https://doi.org/10.1016/j.neuroimage.2020.117038)): generate random maps with matched spatial autocorrelation. It also handles subcortical and parcellated maps [A].
- **Comparison** ([Markello & Misic 2021](https://doi.org/10.1016/j.neuroimage.2021.118052); figures from the [preprint](https://doi.org/10.1101/2020.08.13.249797)): at a nominal 5%, naive tests approached 100% false positives for very smooth maps. Spatial nulls were far better but not perfect: even the most conservative gave about 13% in the smoothest case. Spin-type methods had fewer false positives than generative ones [F].

**Use:** spin test for cortex, BrainSMASH for subcortex or as a second check, and caution near p = 0.05. These nulls test map alignment. They do not show that the model beats a simpler model or generalises to new people.

## Established versus repeated but weak

| Established | Repeated but weak or oversimplified |
|---|---|
| Networks replicate across large samples | Each network has one function |
| DMN areas are suppressed in many external tasks, with a neural basis | The DMN is "task-negative" |
| Suppression grows with difficulty | More DMN activity always means a lapse |
| Insula and dACC respond across many tasks | The human insula is proven to switch the networks |
| Structure constrains function | A connectome alone predicts task maps |
| Naive map p-values are badly inflated | A spin-test p-value is exact |

## Claim table

Strength refers to the claim as worded. "Yes" means checked in the source; F = full text, A = abstract.

| Claim | Source | Verified | Strength of evidence |
|---|---|---|---|
| DAN selects by goal; VAN detects relevant unexpected events | [Corbetta & Shulman 2002](https://doi.org/10.1038/nrn755) | yes (A) | Strong for the split; "circuit breaker" is interpretive |
| DAN and VAN separate at rest | [Fox 2006](https://doi.org/10.1073/pnas.0604187103) | yes (A) | Strong |
| VAN is suppressed during focused attention | [Corbetta 2008](https://doi.org/10.1016/j.neuron.2008.04.017) | yes (A) | Moderate; review |
| Salience and executive networks dissociate | [Seeley 2007](https://doi.org/10.1523/JNEUROSCI.5587-06.2007) | yes (F) | Strong for the split; small n for the anxiety link |
| dACC and anterior insula carry set signals across ten tasks | [Dosenbach 2006](https://doi.org/10.1016/j.neuron.2006.04.031) | yes (A) | Strong; 183 subjects |
| Fast frontoparietal versus stable cingulo-opercular control | [Dosenbach 2007](https://doi.org/10.1073/pnas.0704320104), [2008](https://doi.org/10.1016/j.tics.2008.01.001) | yes (A) | Moderate; functional reading |
| Salience and cingulo-opercular are adjacent, separate subgraphs | [Power 2011](https://doi.org/10.1016/j.neuron.2011.09.006) | yes (F) | Moderate; labels "provisional" |
| Control network lies between DAN and DMN | [Vincent 2008](https://doi.org/10.1152/jn.90355.2008) | yes (A) | Strong; n = 105 |
| Yeo ventral attention merges several networks | [Yeo 2011](https://doi.org/10.1152/jn.00338.2011) | yes (F) | Strong; authors' statement |
| DMN has a core and two subsystems | [Andrews-Hanna 2010](https://doi.org/10.1016/j.neuron.2010.02.005) | yes (F) | Moderate to strong |
| DMN can rise at demanding task switches | [Crittenden 2015](https://doi.org/10.7554/eLife.06481) | yes (A) | Moderate; one study |
| Same voxels serve many demanding tasks | [Fedorenko 2013](https://doi.org/10.1073/pnas.1315235110) | yes (F) | Strong |
| Global signal regression forces negative correlations | [Murphy 2009](https://doi.org/10.1016/j.neuroimage.2008.09.036) | yes (A) | Strong; mathematical |
| Some anticorrelation survives without it | [Chai 2012](https://doi.org/10.1016/j.neuroimage.2011.08.048) | yes (F) | Moderate; n = 15 |
| DMN suppression scales with difficulty | [McKiernan 2003](https://doi.org/10.1162/089892903321593117), [Singh 2008](https://doi.org/10.1016/j.neuroimage.2008.01.051) | yes (A) | Strong; n not in abstracts |
| DMN suppression is neural | [Miller 2009](https://doi.org/10.1073/pnas.0902071106), [Ossandón 2011](https://doi.org/10.1523/JNEUROSCI.2483-11.2011), [Dastjerdi 2011](https://doi.org/10.1073/pnas.1017098108) | yes (A, F, A) | Strong; small patient samples that agree |
| DMN suppression lags DAN by about 200 ms | [Raccah 2018](https://doi.org/10.1523/JNEUROSCI.0079-18.2018) | yes (A) | Moderate; n = 6, one task |
| Lapses show less DMN deactivation | [Weissman 2006](https://doi.org/10.1038/nn1727) | yes (A) | Moderate; [Esterman 2013](https://doi.org/10.1093/cercor/bhs261) complicates it |
| Right frontoinsula drives switching in humans | [Sridharan 2008](https://doi.org/10.1073/pnas.0800005105), [Goulden 2014](https://doi.org/10.1016/j.neuroimage.2014.05.052) | yes (F, A) | Weak as a causal claim |
| Insula stimulation suppresses the DMN | [Menon 2023](https://doi.org/10.1038/s41467-023-36616-8) | yes (F) | Strong in male rats; untested in humans here |
| Executive-node TMS alters DMN coupling | [Chen 2013](https://doi.org/10.1073/pnas.1311772110) | yes (F) | Moderate; n = 22 |
| Long-range excitation recruits local inhibition | [Zhang 2014](https://doi.org/10.1126/science.1254126), [Anastasiades 2018](https://doi.org/10.1016/j.celrep.2017.12.073) | yes (A) | Strong in mice; extension to human DMN is a hypothesis |
| Posterior cingulate GABA tracks deactivation | [Hu 2013](https://doi.org/10.1523/JNEUROSCI.1973-13.2013) | yes (F) | Weak to moderate; n = 24, correlational |
| Structure–function r = 0.66 (66 regions), 0.36 (998) | [Honey 2009](https://doi.org/10.1073/pnas.0811168106) | yes (F) | Strong qualitatively; n = 5 |
| Activity flow reaches r = 0.48 to 0.69 per person | [Cole 2016](https://doi.org/10.1038/nn.4406) | yes (F) | Strong; uses measured activity elsewhere |
| Balanced local inhibition prevents false DMN activation | [Deco 2014](https://doi.org/10.1523/JNEUROSCI.5068-13.2014) | yes (F) | Moderate; simulation |
| A prior benchmark did not beat the group average | [Ngo 2022](https://doi.org/10.1016/j.neuroimage.2021.118849) | yes (A) | Moderate; one comparison |
| Naive map tests approach 100% false positives; best nulls about 13% | [Markello & Misic 2021](https://doi.org/10.1016/j.neuroimage.2021.118052) | yes (F, preprint) | Strong; worst-case smoothness |

## Structural choices this supports for a simulator

1. **Node sets.** Use Schaefer labels as a starting point, then split `SalVentAttn` into right TPJ/ventral frontal nodes and insula/medial frontal nodes. At 100 parcels, do not claim to separate salience from cingulo-opercular. Split `Default` into its subsystems if the parcels allow.
2. **Keep long-range projections excitatory.** Get net suppression by letting them target inhibitory populations in the receiving region. This is supported in mice and used in Deco 2014. A direct negative long-range weight is a shorthand and should be labelled as one.
3. **Candidate suppressive routes onto DMN:** DAN, control and insula/dACC. None is pinned down in humans. Fit them as competing models and report which one the held-out data prefer. Do not build in the insula switch as fact.
4. **Tune local inhibition first.** Otherwise hub structure alone may activate the DMN. Then test whether real deactivation still needs the extra cross-network inhibition.
5. **Make suppression graded** with task demand, and let DMN regions be driven positively by memory, self-related or major-switch inputs.
6. **Let TPJ fall during focused attention** and rise for relevant unexpected events.
7. **Free parameters:** global coupling; the excitatory-to-inhibitory target ratio for each pathway; the strength and source of DMN suppression; local excitation–inhibition balance; and task-input weights. Biology reviewed here fixes none of these values.
8. **Do not fit to the sign of resting anticorrelation** without fixing and reporting the preprocessing. Repeat with and without global signal regression.
9. **Limit trust in orbitofrontal and temporal-pole parcels,** and report scores with and without them.
10. **Evaluation.** Compare against the group-average map, a task-input-only model and a rewired connectome. Report r and R² on held-out people and tasks, with spatial nulls. Do not compare directly with activity-flow scores unless the model also receives the measured activity of other regions.
