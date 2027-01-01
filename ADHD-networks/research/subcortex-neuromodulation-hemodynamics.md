# Subcortical loops, neuromodulatory gain and the fMRI signal: what the sources support

Written 2027-01-01 for the whole-brain simulator in this folder (`network.py`, `model.py`, `hemo.py`).

**How each citation was checked.** Every DOI below was resolved against Crossref (authors, year, journal, pages) and the PubMed abstract was read. "Full text" means the paper itself was read for the claim: this was done for Friston 2003, Stephan 2007, Wimmer 2015, Poldrack 2016, and the SPM12 and nilearn source files. "Abstract" means the claim is stated in the abstract. "Metadata only" means the paper exists as cited but the specific claim was not confirmed in text I could read. Those claims are marked UNVERIFIED.

Labels used: **Established** (replicated, in textbooks, direct evidence), **Hypothesis** (a proposal or a model result), **Repeated but weak** (often stated, evidence indirect or mixed).

## 1. Cortico-striato-thalamic loops

**Parallel loops. Established as anatomy.** [Alexander, DeLong & Strick 1986][alexander] proposed that cortex, basal ganglia and thalamus form several parallel, functionally segregated circuits. The usual reading is five circuits: motor, oculomotor, dorsolateral prefrontal, lateral orbitofrontal and anterior cingulate (the paper has no abstract; the count of five is UNVERIFIED against the full text). [Haber 2003][haber] keeps the parallel loops but adds two routes that pass information between them, the striato-nigro-striatal and thalamo-cortico-thalamic networks, with flow from limbic to cognitive to motor circuits. So "parallel" is right and "closed and independent" is too strong.

**Signs of the projections. Established.**

| Projection | Transmitter, sign | Source |
|---|---|---|
| cortex to striatum | glutamate, excitatory | [Surmeier 2007][surmeier] (abstract: "cortical and thalamic glutamatergic signals" onto medium spiny neurons) |
| thalamus to striatum | glutamate, excitatory; mainly from intralaminar and ventral motor nuclei | [Smith 2004][smith] (abstract) |
| striatum to pallidum and nigra | GABA, inhibitory | [Albin 1989][albin], [DeLong 1990][delong] (abstracts confirm the model, not the transmitter; transmitter identity is textbook, UNVERIFIED in full text) |
| pallidal/nigral output to thalamus | GABA, inhibitory, tonically active | same; [Nambu 2002][nambu] abstract describes the direct pathway as one that "disinhibits" its targets |
| thalamus to cortex | glutamate, excitatory | [Sherman & Guillery 2002][sg2002] |
| cortex to subthalamic nucleus to pallidum ("hyperdirect") | excitatory at both steps | [Nambu 2002][nambu] (abstract: "powerful excitatory effects" from motor cortex to pallidum, faster than the route through striatum) |

Counting inhibitory steps gives the net effect of each pathway on thalamus and cortex. Direct (cortex, striatum, internal pallidum/nigra, thalamus): two inhibitory steps, net facilitation. Indirect (striatum, external pallidum, subthalamic nucleus, internal pallidum, thalamus): three inhibitory steps, net suppression. Hyperdirect (cortex, subthalamic nucleus, internal pallidum, thalamus): one inhibitory step, net suppression, and the fastest of the three. [Nambu 2002][nambu] proposes the order hyperdirect (broad suppression), direct (focused release), indirect (broad suppression); that "center-surround" timing is a **hypothesis**.

**Dopamine on the two pathways. Established at the receptor level.** [Gerfen 1990][gerfen] showed that striatonigral (direct) neurons express D1 receptors and striatopallidal (indirect) neurons express D2, and that dopamine loss has opposite effects on the two. [Surmeier 2007][surmeier]: D1 signalling enhances dendritic excitability and glutamatergic signalling in direct-pathway neurons; D2 signalling does the opposite in indirect-pathway neurons. Dopamine therefore pushes both pathways toward net facilitation of thalamus.

**The causal test. Established in mice.** [Kravitz 2010][kravitz] excited each population with light. Indirect-pathway excitation produced freezing, slowness and fewer movement initiations; direct-pathway excitation reduced freezing and increased locomotion.

**Revisions.** [Cui 2013][cui] recorded both populations in behaving mice: both increased activity when an action started and neither did when the animal was inactive. That contradicts the simplest reading (direct active during movement, indirect silent). [Calabresi 2014][calabresi] reviews this and argues that the pathways are structurally and functionally intertwined; their alternative model is a **hypothesis**. Fair summary: opposite effects under artificial activation are established; opposite activity during natural behaviour is not.

**Topography by cortical network. Established in resting fMRI.** [Choi, Yeo & Buckner 2012][choi] (1,000 subjects, two groups of 500) assigned each striatal voxel to its best-correlated cortical network. They found at least five zones (sensorimotor, premotor, limbic, two association networks), inverted somatotopy in putamen, and most of the striatum coupled to association networks. This is functional correlation, not tract tracing, but it agrees with the monkey anatomy in [Haber 2003][haber].

## 2. Thalamus

**First-order and higher-order relays. Established anatomy, function partly hypothesis.** [Sherman & Guillery 2002][sg2002]: a first-order relay (lateral geniculate) passes subcortical input to cortex; a higher-order relay (much of pulvinar) receives its driving input from cortical layer 5 and passes it to another cortical area. Only 5 to 10% of synapses on geniculate relay cells come from the retina; the rest are modulatory (local inhibition, layer 6 cortex, brainstem). All relays get layer 6 modulatory input; higher-order relays also get layer 5 drivers. [Sherman 2016][sherman2016] argues that cortico-thalamo-cortical routes often parallel direct cortico-cortical ones. How much cortical communication actually uses them is open.

**Reticular nucleus.** It is a shell of GABAergic neurons around the thalamus that inhibits relay cells ([Pinault 2004][pinault], abstract; [Wimmer 2015][wimmer], full text). Its neurons receive excitatory input from both thalamus and cortex, the cortical input coming from layer 6 of all areas, and their only targets are thalamic relay cells ([Halassa & Acsády 2016][halassa2016], full text). The textbook detail that these inputs are *collaterals* of thalamocortical and corticothalamic axons passing through the nucleus was not confirmed in text I could read: UNVERIFIED (Pinault's full review is the usual source). [Crick 1984][crick] proposed that it steers an attentional "searchlight"; this was speculation, and Pinault's review says so. The direct test is [Wimmer 2015][wimmer]: in mice choosing between a visual and an auditory cue, visual reticular neurons changed firing rate with the modality selected, the change depended on prefrontal cortex, manipulating them in either direction changed performance, and the mechanism was feedforward inhibition that set the gain of the visual thalamus. **Established in mouse; the primate and human version is inference** ([Halassa & Kastner 2017][halassa]).

**Mediodorsal thalamus.** [Schmitt 2017][schmitt]: mediodorsal input sustained prefrontal rule representations without carrying the rule itself, by amplifying local prefrontal connectivity. Raising prefrontal excitability broadly made rule coding and performance worse; raising mediodorsal excitability improved both. For a model this says thalamic input to association cortex acts more like a multiplier on recurrent cortical coupling than like additive drive. One lab, one species: **strong single result**.

**Topography. Established in human fMRI.** [Hwang 2017][hwang]: most thalamic subdivisions connect to several cortical networks (hub-like), and focal thalamic lesions in patients disrupt the modular structure of cortical networks.

## 3. Cerebellum

**Closed loops. Established in monkey.** [Kelly & Strick 2003][kelly] used transneuronal viruses in both directions. Arm motor cortex receives from and projects to Purkinje/granule cells mainly in lobules IV to VI; prefrontal area 46 does the same with Crus II. The cerebellar zone that receives from a cortical area is the one that projects back to it. [Middleton & Strick 2000][middleton] review the same loop principle for basal ganglia and cerebellum. The route is cortex, pons, cerebellar cortex, deep nuclei, thalamus, cortex. Purkinje cells are the only output of the cerebellar cortex and make inhibitory GABAergic synapses on the deep nuclei; large glutamatergic deep-nuclear neurons carry the output to thalamus and brainstem ([Hirono 2021][hirono], a review, full text). The route through the cerebellar cortex therefore contains one inhibitory step.

**Topography. Established.** [Buckner 2011][buckner] (1,000 subjects): most of the human cerebellum maps to association cortex; the share of cerebellum given to each of 17 networks is roughly proportional to that network's share of the cerebrum; primary visual cortex has no cerebellar representation; there are at least two full maps of the cerebrum.

**Cognitive role.** [Schmahmann & Sherman 1998][schmahmann]: 20 patients with disease confined to the cerebellum; posterior-lobe and vermis lesions gave executive, spatial, language and affective changes, anterior-lobe lesions only minor ones. [King 2019][king]: 26 tasks, 47 conditions; functional regions do not follow lobular boundaries, and a task-based parcellation predicted boundaries in new tasks better than resting-state ones. **Established that cerebellum is engaged by cognitive tasks; what it computes is not settled.**

## 4. Neuromodulators as gain

**What gain means.** In a rate model a unit's output is r = S(g·x + b), where x is net input and S is a sigmoid. Gain g is the slope of that curve. Raising g makes the unit respond more to both excitatory and inhibitory input; it is not the same as adding drive (changing b). [Servan-Schreiber, Printz & Cohen 1990][servan] introduced this for catecholamines: a gain increase in one unit does not improve its signal detection, but across a network it does. That paper is a **model**, built on the observation that catecholamines increase responsivity to excitatory and inhibitory inputs.

**Cellular evidence that gain is a real, adjustable quantity.** [Chance, Abbott & Reyes 2002][chance]: in rat cortical slices, balanced background synaptic input changed the slope of the firing-rate curve divisively. [Thurley 2008][thurley]: dopamine, mainly through D1 receptors, increased the slope of the frequency-current curve of rat prefrontal layer 5 pyramidal cells, and also shifted the curve toward lower inputs. So dopamine in cortex changes both gain and threshold. **Established in vitro.** There is no equivalent direct measurement showing that noradrenaline multiplies the slope of population transfer functions across the whole human cortex: that is the **hypothesis** the model encodes.

**Locus coeruleus.** [Aston-Jones & Cohen 2005][astonjones]: two firing modes. Phasic bursts follow task decisions and are proposed to aid exploitation; high tonic firing goes with disengagement and exploration. Adaptive gain theory is a **theory** supported by monkey recordings. Pupil diameter is the usual proxy: [Joshi 2016][joshi] showed locus coeruleus spikes reliably precede pupil changes, and also that the same relation holds in colliculi and cingulate cortex, so pupil is not a specific readout.

**Inverted U in prefrontal cortex. Established.** [Williams & Goldman-Rakic 1995][williams]: D1 receptor antagonists applied locally could selectively strengthen the memory fields of prefrontal neurons. [Vijayraghavan 2007][vijay]: low D1 stimulation improved spatial tuning by suppressing responses to non-preferred directions; high stimulation suppressed delay firing for all directions. [Arnsten 2011][arnsten2011]: dorsolateral prefrontal function is impaired by too little or too much of either catecholamine; noradrenaline acts through postsynaptic α2A receptors to strengthen network connectivity ([Wang 2007][wang]), dopamine through D1 to reduce noise. [Arnsten 2009][arnsten2009] covers the high end (stress).

**Dopamine neurons.** [Schultz, Dayan & Montague 1997][schultz]: phasic firing signals the difference between received and predicted reward. [Grace 1991][grace] separated phasic release (bursts) from tonic background level that sets the system's responsivity; that paper is explicitly a hypothesis, though the tonic/phasic distinction is now standard.

**Human imaging. Repeated but weak, and mixed.** [Eldar 2013][eldar]: pupil measures correlated with global strength and clustering of functional connectivity. [Shine 2016][shine2016]: the brain moves between segregated and integrated network states; integrated states went with faster, more accurate performance and larger pupils. [Shine 2018][shine2018] is a simulation: raising gain in a whole-brain model produced an abrupt transition to integration. Against the simple story, [van den Brink 2016][vandenbrink] raised catecholamine levels pharmacologically (double-blind crossover) and found *reduced* inter-regional correlations at rest, most for connections between different networks. All of these rely on pupil or a drug as a stand-in for gain. None measures gain.

## 5. From neural activity to BOLD

**What BOLD tracks. Established.** [Logothetis 2001][logothetis]: simultaneous recording in monkey visual cortex. Local field potentials predicted BOLD better than multi-unit spiking, and at sites with transient spiking were the only signal that correlated with it. BOLD reflects input and local processing more than spiking output. The impulse response differed between animals and sites.

**Balloon model.** [Buxton, Wong & Frank 1998][buxton]: the venous compartment is a balloon; BOLD depends on deoxyhaemoglobin content q and volume v, which explains the post-stimulus undershoot. [Mandeville 1999][mandeville] supplied the Windkessel volume-flow relation. [Friston 2000][friston2000] added the flow-inducing signal and showed the model reproduces measured nonlinearities.

**Equations and values in [Friston, Harrison & Penny 2003][friston2003], read from the paper (Eqs. 3 and 4, Table 1):**

```
ds/dt     = z - κ s - γ (f - 1)
df/dt     = s
τ dv/dt   = f - v^(1/α)
τ dq/dt   = f E(f,ρ)/ρ - v^(1/α) q/v,     E(f,ρ) = 1 - (1 - ρ)^(1/f)
y         = V0 [ k1 (1 - q) + k2 (1 - q/v) + k3 (1 - v) ]
k1 = 7ρ,  k2 = 2,  k3 = 2ρ - 0.2,  V0 = 0.02
```

| Parameter | Meaning | Prior mean | Prior variance |
|---|---|---|---|
| κ | rate of signal decay | 0.65 per s | 0.015 |
| γ | rate of flow-dependent elimination | 0.41 per s | 0.002 |
| τ | haemodynamic transit time | 0.98 s | 0.0568 |
| α | Grubb's exponent | 0.32 | 0.0015 |
| ρ | resting oxygen extraction fraction | 0.34 | 0.0024 |

**Verdict on the project's values: all confirmed.** κ, γ, τ, α, ρ, V0 and k1 to k3 in `hemo.py` match the paper exactly, and the four state equations in the code match Eq. 3. The attribution to Friston 2003 Table 1 is correct. Three caveats:

1. The k coefficients come from Buxton 1998 and assume 1.5 T and an echo time of 40 ms ([Stephan 2007][stephan], full text). The CNP data were acquired at 3 T with echo time 30 ms ([Poldrack 2016][poldrack], full text).
2. [Stephan 2007][stephan] replaced them with k1 = 4.3 ϑ0 E0 TE, k2 = ε r0 E0 TE, k3 = 1 − ε (ϑ0 = 40.3 per s and r0 = 25 per s at 1.5 T; ε is the intra- to extravascular signal ratio, left free) and showed by Bayesian model comparison in 12 subjects that this nonlinear form wins.
3. Current SPM12 code uses different fixed values: signal decay 0.64, autoregulation 0.32, transit time 2.00 s, exponent 0.32, extraction 0.4 ([spm_fx_fmri.m][spmfx]), V0 = 4%, TE = 0.04 s ([spm_gx_fmri.m][spmgx]). The transit time (2.0 versus 0.98 s) is the difference that changes the response shape.

Because z has arbitrary units, the absolute size of simulated BOLD is not meaningful; only shape and relative size across regions are.

**Canonical double gamma.** SPM's default is a gamma density with shape 6 minus one with shape 16 divided by 6, dispersion 1, length 32 s ([spm_hrf.m][spmhrf], read: `p = [6 16 1 1 6 0 32]`). A gamma with shape 6 and unit scale peaks at 5 s and the undershoot term at 15 s, so the comment in `hemo.py` is right. FSL FEAT offers a "Double-Gamma HRF" option ([FEAT guide][feat], read); its default numbers are UNVERIFIED. [Glover 1999][glover] measured responses in sensorimotor and auditory cortex for stimuli from 167 ms to 16 s, found the response nonlinear for short stimuli, and concluded the filter should be measured per subject. The "Glover" shape in nilearn uses delay 6, undershoot 12, dispersion 0.9, ratio 0.48 ([source][nilearn], read); whether these equal the paper's own fitted values is UNVERIFIED.

**Variability. Established.** [Aguirre 1998][aguirre]: response shape varies substantially between people and less between sessions of one person. [Handwerker 2004][handwerker] (20 subjects, four regions): more variation across subjects than across regions; an onset error of 2.5 s caused false negatives and an error of 1 s biased parameter estimates. One fixed response for every region and person is therefore an approximation with a known cost.

**Negative BOLD. Established that much of it is reduced neural activity.** [Shmuel 2002][shmuel2002]: in human visual cortex a sustained negative response next to the positive one came with reduced blood flow and reduced oxygen consumption. [Shmuel 2006][shmuel2006]: in monkey V1 the negative response coincided with drops in field potentials and multi-unit activity below baseline, 7.15 ± 3.14 mm from the nearest positive region, and the two covaried trial by trial. Both papers leave room for a purely vascular component.

**Does inhibition raise or lower BOLD? It depends on which effect dominates, and no single sign is correct.**

- Activity of inhibitory neurons can raise flow by itself. Single interneurons dilate or constrict nearby vessels depending on type ([Cauli 2004][cauli]). Driving GABA neurons with light cut local spiking yet increased blood flow ([Anenberg 2015][anenberg]). Excitatory and inhibitory cells evoke distinct vascular responses, with constriction through neuropeptide Y ([Uhlirova 2016][uhlirova]).
- The result of inhibition, less activity in the target population, lowers BOLD. Net hyperpolarization went with arteriolar constriction and lower oxygenation in rat cortex ([Devor 2007][devor]), matching Shmuel 2006.
- In people, higher resting GABA in visual cortex went with smaller positive BOLD (R = −0.64, [Muthukumaraswamy 2009][muthu]) and in anterior cingulate with larger negative BOLD ([Northoff 2007][northoff]). These are correlations across individuals in small samples: **repeated but weak**.

For a simulator: driving the balloon model from excitatory activity alone treats inhibition as acting on BOLD only through its effect on excitatory cells. That is defensible and common, but it is a choice, and Logothetis 2001 would equally support driving it from total synaptic input.

## Claim table

| Claim | Source | Verified | Strength |
|---|---|---|---|
| Parallel segregated cortico-basal ganglia-thalamic circuits | [Alexander 1986][alexander] | metadata only (no abstract); "five circuits" UNVERIFIED | established anatomy |
| Loops also exchange information, limbic to cognitive to motor | [Haber 2003][haber] | yes (abstract) | established in monkey |
| Cortical and thalamic input to striatum is glutamatergic | [Surmeier 2007][surmeier], [Smith 2004][smith] | yes (abstract) | established |
| Striatal and pallidal projections are GABAergic | [Albin 1989][albin], [DeLong 1990][delong] | metadata + abstract; transmitter UNVERIFIED in full text | established (textbook) |
| Direct pathway disinhibits thalamus; hyperdirect is excitatory onto pallidum and faster | [Nambu 2002][nambu] | yes (abstract) | established; timing model is hypothesis |
| D1 on striatonigral, D2 on striatopallidal neurons | [Gerfen 1990][gerfen] | yes (abstract) | established |
| D1 raises, D2 lowers excitability of its pathway | [Surmeier 2007][surmeier] | yes (abstract) | established |
| Exciting indirect pathway suppresses movement, direct promotes it | [Kravitz 2010][kravitz] | yes (abstract) | established in mouse |
| Both pathways active together at action start | [Cui 2013][cui] | yes (abstract) | established in mouse |
| Pathways are intertwined; plasticity decides their effect | [Calabresi 2014][calabresi] | yes (abstract) | hypothesis |
| Striatum has at least five cortical-network zones, mostly association | [Choi 2012][choi] | yes (abstract) | established (fMRI, n = 1,000) |
| First-order versus higher-order relays; 5 to 10% driver synapses | [Sherman & Guillery 2002][sg2002], [Sherman 2016][sherman2016] | yes (abstract) | established anatomy |
| Reticular nucleus is GABAergic and inhibits relay cells | [Pinault 2004][pinault], [Wimmer 2015][wimmer] | yes (abstract, full text) | established |
| Reticular nucleus receives excitation from both thalamus and cortex (layer 6); projects only to relay cells | [Halassa & Acsády 2016][halassa2016] | yes (full text) | established |
| Those inputs are axon collaterals | [Pinault 2004][pinault] | UNVERIFIED (full text not read) | established (textbook) |
| Reticular nucleus steers an attentional searchlight | [Crick 1984][crick] | yes (abstract) | hypothesis |
| Prefrontal cortex sets sensory thalamic gain through reticular feedforward inhibition | [Wimmer 2015][wimmer] | yes (full text) | established in mouse |
| Mediodorsal thalamus sustains prefrontal activity by amplifying local connectivity | [Schmitt 2017][schmitt] | yes (abstract) | strong single study, mouse |
| Thalamus shifts and sustains cortical functional interactions | [Halassa & Kastner 2017][halassa] | yes (abstract) | review; inference for humans |
| Thalamic subdivisions are connector hubs across networks | [Hwang 2017][hwang] | yes (abstract) | established (fMRI + lesions) |
| Closed cerebro-cerebellar loops, motor (IV to VI) and prefrontal (Crus II) | [Kelly & Strick 2003][kelly], [Middleton & Strick 2000][middleton] | yes (abstract) | established in monkey |
| Cerebellar topography mirrors cortical networks, mostly association, no V1 | [Buckner 2011][buckner] | yes (abstract) | established (fMRI, n = 1,000) |
| Purkinje cells inhibit deep nuclei; deep nuclei excite thalamus | [Hirono 2021][hirono] (review) | yes (full text; secondary source) | established |
| Posterior cerebellar lesions cause cognitive and affective deficits | [Schmahmann & Sherman 1998][schmahmann] | yes (abstract) | established clinically (n = 20) |
| Cerebellar functional regions cross lobular boundaries | [King 2019][king] | yes (abstract) | established |
| Catecholamines modelled as a change in sigmoid gain | [Servan-Schreiber 1990][servan] | yes (abstract); exact formula UNVERIFIED | model |
| Balanced synaptic background changes neuronal gain | [Chance 2002][chance] | yes (abstract) | established in vitro |
| Dopamine (D1) increases slope and shifts threshold of prefrontal pyramidal cells | [Thurley 2008][thurley] | yes (abstract) | established in vitro |
| Phasic and tonic locus coeruleus modes; adaptive gain | [Aston-Jones & Cohen 2005][astonjones] | yes (abstract) | theory with monkey data |
| Pupil follows locus coeruleus firing, and other regions too | [Joshi 2016][joshi] | yes (abstract) | established |
| Inverted U of D1 action on prefrontal working-memory neurons | [Williams & Goldman-Rakic 1995][williams], [Vijayraghavan 2007][vijay] | yes (abstract) | established in monkey |
| Too little or too much noradrenaline or dopamine impairs prefrontal function | [Arnsten 2011][arnsten2011], [Wang 2007][wang], [Arnsten 2009][arnsten2009] | yes (abstract) | established in animals |
| Dopamine neurons signal reward prediction error | [Schultz 1997][schultz] | yes (abstract) | established |
| Tonic versus phasic dopamine release | [Grace 1991][grace] | yes (abstract) | hypothesis, now standard |
| Pupil-linked states go with integrated networks and better performance | [Shine 2016][shine2016], [Eldar 2013][eldar] | yes (abstract) | repeated but weak (indirect) |
| Raising gain in a whole-brain model gives integration | [Shine 2018][shine2018] | yes (abstract) | model result |
| Raising catecholamines reduces resting correlations | [van den Brink 2016][vandenbrink] | yes (abstract) | single study; conflicts with simple gain story |
| BOLD follows field potentials more than spiking | [Logothetis 2001][logothetis] | yes (abstract) | established |
| Balloon model and Windkessel | [Buxton 1998][buxton], [Mandeville 1999][mandeville], [Friston 2000][friston2000] | yes (abstract) | established model |
| κ 0.65, γ 0.41, τ 0.98, α 0.32, ρ 0.34, V0 0.02, k1 = 7ρ, k2 = 2, k3 = 2ρ − 0.2 | [Friston 2003][friston2003] | yes (full text, Eqs. 3 to 4, Table 1) | exact |
| Classical k values assume 1.5 T, TE 40 ms; revised nonlinear form fits better | [Stephan 2007][stephan] | yes (full text) | established (n = 12) |
| CNP scans: 3 T, TR 2 s, TE 30 ms | [Poldrack 2016][poldrack] | yes (full text) | exact |
| SPM canonical response: shapes 6 and 16, ratio 1/6, 32 s | [spm_hrf.m][spmhrf] | yes (source code) | exact |
| Response is nonlinear for short stimuli; measure per subject | [Glover 1999][glover] | yes (abstract); parameter values UNVERIFIED | established |
| Response shape varies more between people than within person or between regions | [Aguirre 1998][aguirre], [Handwerker 2004][handwerker] | yes (abstract) | established |
| Negative BOLD goes with reduced neural activity, flow and oxygen use | [Shmuel 2002][shmuel2002], [Shmuel 2006][shmuel2006] | yes (abstract) | established |
| Interneuron activity can raise flow while spiking falls | [Cauli 2004][cauli], [Anenberg 2015][anenberg], [Uhlirova 2016][uhlirova] | yes (abstract) | established in rodent |
| Net hyperpolarization goes with constriction and lower oxygenation | [Devor 2007][devor] | yes (abstract) | established in rat |
| Higher GABA, smaller positive or larger negative BOLD | [Muthukumaraswamy 2009][muthu], [Northoff 2007][northoff] | yes (abstract) | repeated but weak |

## Structural choices this supports for a simulator

**Signs.**
- Excitatory: cortex to striatum; thalamus to striatum; thalamus to cortex; cortex to thalamus; cortex to subthalamic nucleus; subthalamic nucleus to pallidum.
- Inhibitory: striatum to pallidum; pallidum to thalamus; reticular nucleus to thalamic relay cells.
- Striatum sends nothing directly to cortex. `network.py` already follows these rules.
- With one pallidal node and no subthalamic nucleus, the model contains only the direct pathway (net facilitation). The indirect and hyperdirect pathways, both net suppressive, are absent. State this as a limitation, or split pallidum into external and internal parts and add a subthalamic node.
- Cerebellum as a lumped excitatory loop per cortical network matches Buckner 2011 and Kelly & Strick 2003 in topography. The internal inhibitory step (Purkinje cells onto deep nuclei) is not represented. Counting signs along cortex, Purkinje cell, deep nuclei, thalamus gives a net suppressive route, so a positive lumped weight is an assumption that the sources here do not support or refute; test the model with the cerebellar weight at zero and with its sign flipped.

**Where the two gain parameters enter.**
- Global gain g (noradrenaline): as the slope of every unit's transfer function, S(g·x), with the bias adjusted so rest does not move. This is the Servan-Schreiber form and what `model.py` does. It is a hypothesis about noradrenaline, not a measured fact.
- Striatal gain g_str (dopamine): slope of striatal units. In a direct-pathway-only model this stands for the D1 effect. The D2 effect (lower excitability of indirect-pathway neurons) cannot be expressed by one striatal gain; it would need two striatal populations with opposite dependence on dopamine.
- Dopamine in cortex changes threshold as well as slope (Thurley 2008), so a pure slope change is a simplification.

**Reticular nucleus.** Model it as inhibition of thalamic relay units that scales with the excitatory input they receive (feedforward inhibition), with a strength parameter that sets thalamic gain. That is the mechanism shown in Wimmer 2015 and what `lam_thal` does. Schmitt 2017 suggests a further option the model does not have: thalamic input multiplying cortical recurrent coupling.

**What the biology does not pin down.**
- The numerical value of g or g_str, and the mapping from catecholamine level to gain. The inverted U says the mapping to performance is not monotonic; a single slope parameter cannot show that by itself.
- Relative weights of corticostriatal, thalamostriatal, pallidothalamic and cerebellar coupling (`w_sub`, `w_cs`, `w_cb`), and the strength of reticular inhibition.
- Whether the opponent direct/indirect rate picture holds during natural behaviour (Cui 2013).
- Whether BOLD should be driven by excitatory activity, total synaptic input, or a mix that includes interneuron activity. The sign of inhibition's contribution is unresolved.
- Haemodynamic parameters per region and per person. The Friston 2003 values are population priors with stated variances, fixed here by hand; the transit time in particular differs twofold from current SPM code.
- The BOLD output coefficients for 3 T and TE 30 ms. The classical k values are for 1.5 T and TE 40 ms. This changes scale and the weighting of q against v, not the qualitative response.

[alexander]: https://doi.org/10.1146/annurev.ne.09.030186.002041
[haber]: https://doi.org/10.1016/j.jchemneu.2003.10.003
[surmeier]: https://doi.org/10.1016/j.tins.2007.03.008
[smith]: https://doi.org/10.1016/j.tins.2004.07.004
[albin]: <https://doi.org/10.1016/0166-2236(89)90074-X>
[delong]: <https://doi.org/10.1016/0166-2236(90)90110-V>
[nambu]: <https://doi.org/10.1016/S0168-0102(02)00027-5>
[gerfen]: https://doi.org/10.1126/science.2147780
[kravitz]: https://doi.org/10.1038/nature09159
[cui]: https://doi.org/10.1038/nature11846
[calabresi]: https://doi.org/10.1038/nn.3743
[choi]: https://doi.org/10.1152/jn.00270.2012
[sg2002]: https://doi.org/10.1098/rstb.2002.1161
[sherman2016]: https://doi.org/10.1038/nn.4269
[crick]: https://doi.org/10.1073/pnas.81.14.4586
[pinault]: https://doi.org/10.1016/j.brainresrev.2004.04.008
[halassa]: https://doi.org/10.1038/s41593-017-0020-1
[wimmer]: https://doi.org/10.1038/nature15398
[schmitt]: https://doi.org/10.1038/nature22073
[hwang]: https://doi.org/10.1523/JNEUROSCI.0067-17.2017
[kelly]: https://doi.org/10.1523/JNEUROSCI.23-23-08432.2003
[middleton]: <https://doi.org/10.1016/S0165-0173(99)00040-5>
[buckner]: https://doi.org/10.1152/jn.00339.2011
[schmahmann]: https://doi.org/10.1093/brain/121.4.561
[king]: https://doi.org/10.1038/s41593-019-0436-x
[astonjones]: https://doi.org/10.1146/annurev.neuro.28.061604.135709
[servan]: https://doi.org/10.1126/science.2392679
[arnsten2009]: https://doi.org/10.1038/nrn2648
[arnsten2011]: https://doi.org/10.1016/j.biopsych.2011.01.027
[wang]: https://doi.org/10.1016/j.cell.2007.03.015
[joshi]: https://doi.org/10.1016/j.neuron.2015.11.028
[schultz]: https://doi.org/10.1126/science.275.5306.1593
[williams]: https://doi.org/10.1038/376572a0
[vijay]: https://doi.org/10.1038/nn1846
[grace]: <https://doi.org/10.1016/0306-4522(91)90196-U>
[shine2016]: https://doi.org/10.1016/j.neuron.2016.09.018
[shine2018]: https://doi.org/10.7554/eLife.31130
[vandenbrink]: https://doi.org/10.1523/JNEUROSCI.0744-16.2016
[eldar]: https://doi.org/10.1038/nn.3428
[chance]: <https://doi.org/10.1016/S0896-6273(02)00820-6>
[thurley]: https://doi.org/10.1152/jn.01098.2007
[logothetis]: https://doi.org/10.1038/35084005
[buxton]: https://doi.org/10.1002/mrm.1910390602
[mandeville]: https://doi.org/10.1097/00004647-199906000-00012
[friston2000]: https://doi.org/10.1006/nimg.2000.0630
[friston2003]: <https://doi.org/10.1016/S1053-8119(03)00202-7>
[stephan]: https://doi.org/10.1016/j.neuroimage.2007.07.040
[poldrack]: https://doi.org/10.1038/sdata.2016.110
[glover]: https://doi.org/10.1006/nimg.1998.0419
[aguirre]: https://doi.org/10.1006/nimg.1998.0369
[handwerker]: https://doi.org/10.1016/j.neuroimage.2003.11.029
[shmuel2002]: <https://doi.org/10.1016/S0896-6273(02)01061-9>
[shmuel2006]: https://doi.org/10.1038/nn1675
[devor]: https://doi.org/10.1523/JNEUROSCI.0134-07.2007
[anenberg]: https://doi.org/10.1038/jcbfm.2015.140
[uhlirova]: https://doi.org/10.7554/eLife.14315
[cauli]: https://doi.org/10.1523/JNEUROSCI.3065-04.2004
[muthu]: https://doi.org/10.1073/pnas.0900728106
[northoff]: https://doi.org/10.1038/nn2001
[halassa2016]: https://doi.org/10.1016/j.tins.2016.08.001
[hirono]: https://doi.org/10.3389/fncir.2021.661899
[spmhrf]: https://github.com/spm/spm12/blob/main/spm_hrf.m
[spmfx]: https://github.com/spm/spm12/blob/main/spm_fx_fmri.m
[spmgx]: https://github.com/spm/spm12/blob/main/spm_gx_fmri.m
[nilearn]: https://github.com/nilearn/nilearn/blob/main/nilearn/glm/first_level/hemodynamic_models.py
[feat]: https://fsl.fmrib.ox.ac.uk/fsl/docs/task_fmri/feat/user_guide.html
