# Decision-Making in the Brain: A Mathematical Neuroscience Review

Nov 28, 2026 · @Atrin

## Overview

The leading account in mathematical neuroscience holds that a decision forms when noisy evidence, or value, builds up over time until it reaches a commitment threshold. Many recurrently connected areas carry this out together, through low-dimensional population dynamics spread across parietal, frontal, subcortical and neuromodulatory systems. Some of the mathematics is shared across species and tasks: sequential sampling, bounded accumulation, competition by mutual inhibition, and attractor dynamics.

The field works at three of Marr's levels, and this review keeps them separate:

- **Computational:** what an ideal observer should do. This covers signal detection theory, the sequential probability ratio test (SPRT), and Bayesian or POMDP policies with time costs.
- **Algorithmic:** the process models fitted to choices and reaction times. These are the drift-diffusion, race, linear ballistic accumulator and leaky competing accumulator models, plus urgency and attention-weighted variants.
- **Implementation:** circuit models made of spiking or rate neurons, which produce accumulation and choice from synaptic dynamics. Recurrent neural networks and latent dynamical systems fitted to population recordings also belong here.

The review covers three kinds of decision: *perceptual* choices (which way are the dots moving?), *value-based* choices (which snack do I prefer?), and *sequential or foraging* choices (stay or leave?). It moves from anatomy, to the experiments that link anatomy to computation, to the existing models, then to five new modelling proposals, and finally to five neural models that simulate brain activity and were run in code. Each one comes with a formalism and predictions that can be tested.

## 1. Brain regions and networks

No single area makes decisions. Sensory areas supply momentary evidence, while parietal, frontal and striatal circuits hold the accumulated total. The superior colliculus and basal ganglia apply the stopping rule, and value, control and arousal systems tune each stage. The table lists the main nodes, the computation proposed for each, and the evidence behind it.

| Region or network | Proposed computation | Key evidence | Main caveat |
| --- | --- | --- | --- |
| MT/MST (primate visual cortex) | Momentary sensory evidence, e.g. motion direction | Inactivation strongly impairs motion discrimination ([Katz et al. 2016](https://www.cnbc.cmu.edu/braingroup/papers/katz_etal_2016.pdf)) | Supplies the evidence but does not integrate it |
| LIP (posterior parietal cortex) | Accumulated evidence for a saccadic choice, i.e. the decision variable (DV) | A weighted sum of hundreds of neurons follows drift plus diffusion on single trials and predicts choice and RT ([Steinemann et al. 2024](https://elifesciences.org/articles/90859)) | Muscimol inactivation left choices intact ([Katz et al. 2016](https://www.cnbc.cmu.edu/braingroup/papers/katz_etal_2016.pdf)) or caused biases that faded ([Jeurissen et al. 2022](https://pmc.ncbi.nlm.nih.gov/articles/PMC9233071)) |
| FEF and dlPFC (primate); FOF/M2 (rat) | Accumulation tied to an action plan, then commitment | Rat FOF inactivation impairs auditory accumulation, while PPC inactivation barely does ([Erlich et al. 2015](https://elifesciences.org/articles/05457)). Frontal-striatal dynamics switch from input-driven to autonomous flow at commitment ([Luo et al. 2025](https://postlab.psych.wisc.edu/wp-content/uploads/sites/2238/2025/09/Luoetal2025.pdf)) | Signals mix choice, motor preparation and elapsed time |
| Superior colliculus (SC) | Decision threshold and termination | With similar averages, LIP shows diffusion while SC shows bursts; SC inactivation alters termination ([Stine et al. 2023](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC10565788/)) | Shown so far for eye-movement reports |
| Anterior dorsal striatum | An accumulation node within the cortico-basal ganglia loop | Inactivation shortened the integration window, added noise and added lapses; neurons encode accumulated evidence in a graded way ([Yartsev et al. 2018](https://elifesciences.org/articles/34929)) | Shown in rats; the primate role is less settled |
| Subthalamic nucleus (STN) and basal ganglia output | Raises the threshold under conflict; supplies urgency | Midfrontal theta predicted higher DDM thresholds under conflict, and STN stimulation reversed this ([Cavanagh et al. 2011](https://link.springer.com/article/10.1038/nn.2925)). Basal ganglia are proposed as the source of urgency ([Carland et al. 2019](https://www.uni-marburg.de/en/irtg1901/study-program/seminars/carlandthuracisek2019-the-urge-to-decide-and-act.pdf)) | Human data come from Parkinson's patients with DBS |
| PMd and M1 | Competition between reach plans, gated by urgency | Activity moves on a 2-D manifold of evidence × urgency and leaves it at commitment ([Thura et al. 2022](https://doaj.org/article/7cb1aa2640da4edcb57893f936903f37)) | Studied mainly in reaching tasks |
| Orbitofrontal cortex (OFC) | Values of goods: offer value, chosen value, chosen identity | These cell classes do not depend on spatial layout or motor response ([Padoa-Schioppa & Assad 2006](https://pmc.ncbi.nlm.nih.gov/articles/PMC2630027)) | Still debated whether the comparison itself happens in OFC |
| vmPFC, ventral striatum, PCC | A domain-general subjective value signal | Meta-analysis of 206 fMRI studies ([Bartra et al. 2013](https://pmc.ncbi.nlm.nih.gov/articles/PMC3756836)) | BOLD signal; value is hard to separate from salience |
| ACC / dmPFC | Conflict monitoring and control; adjusts caution | Midfrontal theta tracks threshold changes ([Cavanagh et al. 2011](https://link.springer.com/article/10.1038/nn.2925)); the IBL found the prior encoded in dorsal ACC | Competing accounts (conflict, foraging, effort) |
| Locus coeruleus and other arousal nuclei | Control of gain and bias | Phasic pupil-linked arousal predicts less choice bias in humans and mice ([de Gee et al. 2017](https://elifesciences.org/articles/23232v2); [de Gee et al. 2020](https://elifesciences.org/articles/54014.pdf)) | The pupil is an indirect proxy |
| Midbrain dopamine (VTA/SNc) | Reward prediction error that trains value estimates | Classic phasic RPE responses (Schultz, Dayan & Montague 1997) | Acts mostly across trials, not within one decision |
| Human centro-parietal EEG (CPP) | Supramodal accumulation to bound | Builds with evidence whatever the sensory modality or response effector ([O'Connell et al. 2012](https://wwwha.tcd.ie/Neuroscience/assets/PDF/OConnell_Dockree_Kelly_NNpublished.pdf)) | A scalp signal with unknown generators |

**The brain-wide view.** In 2025 the International Brain Laboratory (IBL) recorded 621,733 neurons with 699 Neuropixels probes, in 139 mice across 12 labs and 279 brain areas ([IBL 2025](https://experts.umn.edu/en/publications/a-brain-wide-map-of-neural-activity-during-complex-behaviour/)). Stimulus signals appeared briefly in visual areas, then spread as ramping activity into midbrain and hindbrain regions that also encoded choice. Movement-related activity appeared almost everywhere. A companion study found the subjective prior encoded in at least 20–30% of regions, including LGN and V1 ([Findling et al. 2025](https://archive-ouverte.unige.ch/unige:188000)). The authors read this as Bayesian inference running through loops between areas.

**Three lessons for modellers:**

1. **Correlation is not necessity.** LIP carries the cleanest single-trial DV, yet silencing it can leave choices intact. The DV is therefore probably represented redundantly, and other areas can compensate.
2. **Stages can be separated.** Evidence, accumulation, termination, valuation and control map onto partly distinct circuits. A model should say which variable each area carries.
3. **The computation runs in loops.** Cortex, basal ganglia, colliculus and thalamus form recurrent loops, so a model of one isolated area will miss how commitment and priors are shared.

&#91;embedded content: decision circuit · sensory input, accumulators, threshold, modulators\]

Read the diagram left to right. Sensory areas feed a set of coupled accumulators; the basal ganglia and superior colliculus apply the threshold; value, control and neuromodulatory systems tune each stage.

## 2. How the experiments are done

Most of what we know comes from a few tightly controlled tasks. In each, the experimenter sets the strength of the evidence, measures choice and reaction time (RT), records neurons, and fits a model to all of it jointly. The design lets one quantity, such as motion coherence or click rate, set the drift of a hypothesised accumulator, so behaviour and neurons can be tested against the same equations.

### Canonical paradigms

| Paradigm | What the experimenter varies | What is measured | Species | Landmark result |
| --- | --- | --- | --- | --- |
| Random-dot motion, reaction-time version | Motion coherence (the % of dots moving coherently) | Choice, RT, LIP and SC spikes | Macaque, human | LIP rates rise at a slope set by coherence and reach a fixed level about when the saccade is triggered ([Roitman & Shadlen 2002](https://pmc.ncbi.nlm.nih.gov/articles/PMC6758024)) |
| Random-dot motion with a sure-bet option | Coherence and viewing time; a small, safe reward is sometimes offered | Confidence via post-decision wagering | Macaque | The same LIP decision variable predicts both choice and the sure-bet choice ([Kiani & Shadlen 2009](https://pmc.ncbi.nlm.nih.gov/articles/PMC2738936)) |
| Context-dependent colour/motion task | A cue says which feature to judge | PFC population trajectories | Macaque | Selection and integration happen in one recurrent circuit, through a line attractor and a selection vector ([Mante et al. 2013](https://pmc.ncbi.nlm.nih.gov/articles/PMC4121670)) |
| Poisson clicks | Exact timing of left and right clicks on each trial | Choice; FOF, PPC and striatal activity; inactivation | Rat, human | Memory noise in the accumulator was negligible; errors came from sensory noise ([Brunton et al. 2013](https://oar.princeton.edu/rt4ds/file/2557/rats.pdf)) |
| Dynamic clicks (hidden state switches) | Rate of switching between click-rate states | Choice | Rat | Rats discount old evidence at close to the optimal timescale ([Piet et al. 2018](https://www.nature.com/articles/s41467-018-06561-y)) |
| IBL visual task with block priors | Grating contrast; P(left) switches 0.2↔0.8 in blocks | Choice, wheel movement, brain-wide Neuropixels | Mouse | Priors are encoded across sensory, motor and associative regions ([Findling et al. 2025](https://archive-ouverte.unige.ch/unige:188000)) |
| Economic juice choice | Amounts of two juices offered | Choice ratios and OFC spikes | Macaque | Offer-value, chosen-value and chosen-juice cell classes ([Padoa-Schioppa & Assad 2006](https://pmc.ncbi.nlm.nih.gov/articles/PMC2630027)) |
| Snack choice with eye tracking | Rated values of two foods | Choice, RT, fixations | Human | Fixation biases drift toward the item being looked at, giving the attentional DDM ([Krajbich et al. 2010](https://www.rnl.caltech.edu/publications/pdf/krajbich2010.pdf)) |
| Tokens task | Tokens jump one by one; the block sets speed vs accuracy | Reach choice; PMd, M1 and basal ganglia activity | Macaque | Evidence is combined with a growing urgency signal ([Thura et al. 2014](https://pmc.ncbi.nlm.nih.gov/articles/PMC6608489)) |
| Gradual-change detection | Smooth contrast or coherence change, with no sensory transient | Scalp EEG | Human | The CPP builds to a fixed level at the response ([O'Connell et al. 2012](https://wwwha.tcd.ie/Neuroscience/assets/PDF/OConnell_Dockree_Kelly_NNpublished.pdf)) |

### Anatomy of a typical trial (reaction-time dots task)

1. The monkey fixates a central point, and two choice targets appear: one inside the recorded neurons' response field (T-in) and one opposite.
2. Random dots appear at a coherence drawn at random each trial, e.g. 0–51%.
3. The monkey watches for as long as it wants, then makes a saccade to a target; correct choices earn juice.
4. The analysis aligns spikes to motion onset (to see the build-up) and to the saccade (to see the bound). It plots accuracy against coherence (psychometric curve) and mean RT against coherence (chronometric curve).
5. A bounded drift-diffusion model is fitted to both curves at once. Its parameters (drift per unit coherence, bound, non-decision time) are then compared with the neural slopes and thresholds.

### Measurement and perturbation toolkit

- **Single units and Neuropixels.** Single electrodes gave the first decision correlates. High-density probes now record hundreds of neurons at once, so the decision variable can be read out on single trials ([Steinemann et al. 2024](https://elifesciences.org/articles/90859)).
- **Inactivation.** Muscimol or optogenetic silencing tests whether an area is necessary. The results clash with recording results for LIP and rat PPC, and support necessity for MT, rat FOF and dorsal striatum.
- **Microstimulation.** Stimulating MT biases choices. Stimulating LIP shifts choice, RT and confidence together, as one shared decision variable predicts ([Fetsch et al. 2014](https://pmc.ncbi.nlm.nih.gov/articles/PMC4141901)).
- **Human methods.** fMRI maps value signals; EEG and MEG give millisecond-resolution decision signals such as the CPP and motor beta. Recordings from DBS electrodes allow tests of STN theories.
- **Pupillometry.** Pupil size is a non-invasive proxy for phasic arousal from the locus coeruleus.
- **Model-based analysis.** Pulse-based stimuli (clicks, flashes) let researchers fit models trial by trial and estimate psychophysical kernels. That is how sensory noise was separated from accumulator noise.

### The ramping-versus-stepping debate

Averaged over trials, LIP activity ramps; whether single trials also ramp was disputed. [Latimer et al. 2015](https://ui.adsabs.harvard.edu/abs/2015Sci...349..184L) fitted latent spike-train models and found that about three-quarters of choice-selective neurons were better described by a discrete step. [Shadlen and colleagues replied](https://www.cns.nyu.edu/kianilab/papers/Shadlen_2016.pdf) that stepping appears in other task contexts, but that diffusion fits deliberation. Population recordings later showed drift-diffusion on single trials in LIP ([Steinemann et al. 2024](https://elifesciences.org/articles/90859)) and bursting in SC ([Stine et al. 2023](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC10565788/)). The resolution is that *both* dynamics exist, in different areas and at different stages.

## 3. Existing mathematical models

Nearly every established model is a special case of one noisy dynamical system with a stopping rule:

```latex
d\mathbf{x} = f(\mathbf{x}, \mathbf{u}, t)\,dt + \Sigma\, d\mathbf{W}_t, \qquad T = \inf\{t : g(\mathbf{x}_t, t) \ge 0\}
```

The models differ in what the state **x** stands for (log-likelihood, firing rates, value), the flow f (perfect, leaky, competitive or attractor), and the stopping rule g (fixed bound, collapsing bound, urgency or threshold burst).

### 3.1 Normative foundations: SDT and the SPRT

Signal detection theory (SDT) treats one noisy sample and a criterion; sensitivity is d' = (μ₁ − μ₀)/σ. The sequential probability ratio test (SPRT; Wald, 1947) extends this over time: it sums the log-likelihood ratio of each new sample and stops at a bound.

```latex
L_t = \sum_{k=1}^{t} \log \frac{p(e_k \mid H_1)}{p(e_k \mid H_0)}, \qquad \text{choose } H_1 \text{ if } L_t \ge A, \; H_0 \text{ if } L_t \le -B
```

For fixed error rates, the SPRT needs the fewest samples on average. Its continuous-time limit is the drift-diffusion model. [Bogacz et al. 2006](https://sites.engineering.ucsb.edu/~moehlis/moehlis_papers/psych.pdf) showed that five of six common two-choice models reduce to it under suitable parameters.

### 3.2 Drift-diffusion model (DDM)

The DDM (Ratcliff, 1978) has one decision variable that drifts at rate A (set by stimulus strength, e.g. A = kC for coherence C) and diffuses with noise c.

```latex
dx = A\,dt + c\,dW_t, \quad x(0) = 0, \quad \text{bounds } \pm z
\\[4pt]
\text{Error rate} = \frac{1}{1 + e^{2Az/c^2}}, \qquad \langle DT \rangle = \frac{z}{A}\tanh\!\left(\frac{Az}{c^2}\right), \qquad RT = DT + T_{nd}
```

These closed forms predict the psychometric and chronometric curves jointly from three parameters (k, z, T\_nd). The "full" DDM adds trial-to-trial variability in drift, starting point and non-decision time, which accounts for fast and slow errors. A starting-point shift of z₀ = log prior odds implements a prior (the IBL block task), and the bound z sets the speed-accuracy trade-off. In LIP, the coherence-dependent slope of the ramp and the fixed firing level at the saccade line up with A and z ([Roitman & Shadlen 2002](https://pmc.ncbi.nlm.nih.gov/articles/PMC6758024)).

### 3.3 Collapsing bounds and urgency

A fixed bound is optimal only when difficulty is known and time costs nothing. With mixed difficulties or a cost per unit time, the optimal bound shrinks over time ([Drugowitsch et al. 2012](https://pmc.ncbi.nlm.nih.gov/articles/PMC3329788)). In value-based choice the optimal policy is a DDM with collapsing bounds ([Tajima et al. 2016](https://pmc.ncbi.nlm.nih.gov/articles/PMC4992126)). An equivalent form multiplies the evidence by a rising urgency signal rather than shrinking the bound:

```latex
\tau_E \frac{dE}{dt} = -E + s(t), \qquad y(t) = u(t)\,E(t), \quad u(t) = u_0 + m\,t, \qquad \text{commit when } |y| \ge \theta
```

In this urgency-gating model, E is low-pass filtered evidence with a short time constant, and the urgency u(t) rises over time. Commitment happens when their product reaches a threshold ([Thura et al. 2014](https://pmc.ncbi.nlm.nih.gov/articles/PMC6608489)). Basal ganglia output is the proposed source of u(t).

### 3.4 Multi-accumulator models: race, LBA and LCA

**Race models** give each option its own accumulator, and the first to reach its bound wins. The **linear ballistic accumulator (LBA)** (Brown & Heathcote, 2008) drops within-trial noise altogether: xᵢ(t) = kᵢ + dᵢt, with start points kᵢ \~ U\[0, A\] and drifts dᵢ \~ N(vᵢ, s). This gives closed-form likelihoods for any number of options.

The **leaky competing accumulator (LCA)** (Usher & McClelland, 2001) adds leak and mutual inhibition, with rates bounded below at zero:

```latex
\tau\, dx_i = \Big(\rho_i - \kappa x_i - \beta \sum_{j \ne i} x_j\Big)dt + \sigma\, dW_i, \qquad x_i \ge 0
```

When leak equals inhibition (κ = β) and both are large, the difference x₁ − x₂ behaves like a DDM. With leak above inhibition, recent evidence weighs more (recency); with inhibition above leak, early evidence weighs more (primacy). The LCA is the bridge between abstract diffusion and neural circuits.

### 3.5 Biophysical attractor networks

Wang (2002) built a spiking network with two choice-selective excitatory pools. The pools excite themselves through recurrent NMDA synapses and compete through shared inhibition. [Wong & Wang (2006)](https://www.cns.nyu.edu/wanglab/publications/pdf/wong2006.pdf) reduced it to two synaptic gating variables:

```latex
\frac{dS_i}{dt} = -\frac{S_i}{\tau_S} + (1 - S_i)\,\gamma\, H(x_i), \qquad x_i = J_{ii} S_i - J_{ij} S_j + I_0 + I_i + I_{\text{noise}}
\\[4pt]
H(x) = \frac{a x - b}{1 - \exp[-d\,(a x - b)]}, \qquad \tau_S \approx 100\ \text{ms (NMDA)}
```

The circuit integrates slowly because its state lingers near an unstable saddle point that separates the two choice attractors. Robust integration over hundreds of milliseconds needs the slow NMDA time constant; with fast AMPA synapses only, decision times are far too short. The model reproduces the coherence-dependent ramp, winner-take-all choice and persistent activity. It also predicts that early evidence counts more than late evidence, an asymmetry absent from a perfect integrator.

Related circuit ideas:

- **Line attractors.** In PFC, an approximate line attractor holds the integrated evidence, and a context-dependent "selection vector" chooses which input is integrated ([Mante et al. 2013](https://pmc.ncbi.nlm.nih.gov/articles/PMC4121670)).
- **Cortico-basal ganglia threshold.** Accumulated cortical evidence is gated by striatal disinhibition of SC (Lo & Wang, 2006). The STN raises the bound under conflict (Frank, 2006; [Cavanagh et al. 2011](https://link.springer.com/article/10.1038/nn.2925)).
- **SC burst threshold.** The colliculus converts a graded LIP signal into an all-or-none commitment ([Stine et al. 2023](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC10565788/)).

### 3.6 Value-based models

The **attentional DDM (aDDM)** makes the drift depend on where the eyes are. While fixating the left item, the drift weights the right item's value by a discount θ < 1, and the roles swap when gaze moves ([Krajbich et al. 2010](https://www.rnl.caltech.edu/publications/pdf/krajbich2010.pdf)):

```latex
V_t = V_{t-1} + d\,(r_{\text{fix}} - \theta\, r_{\text{non-fix}}) + \varepsilon_t, \qquad \varepsilon_t \sim \mathcal{N}(0, \sigma^2), \quad \text{bounds } \pm 1
```

**Divisive normalization** divides each option's value by a weighted sum of all values on offer. This produces context effects that classical rational choice forbids, such as choices between two options shifting when a third is added ([Louie et al. 2013](https://pmc.ncbi.nlm.nih.gov/articles/PMC3625302)).

```latex
\hat v_i = \frac{v_i}{\sigma_H + \omega \sum_j v_j}
```

**Reinforcement learning (RL)** explains where values come from. A temporal-difference error δ = r + γV(s') − V(s), carried by phasic dopamine, updates values as V ← V + αδ. RL-DDM hybrids then set each trial's drift from the learned value difference.

### 3.7 Bayesian and POMDP accounts

In Bayesian accounts the decision variable *is* the log posterior odds, and the stopping rule comes from optimal control. The value of continuing to sample is compared with the value of stopping, through a Bellman equation over beliefs b and time t:

```latex
V(b, t) = \max\Big\{ \max_i \, \mathbb{E}[R_i \mid b], \; -c\,\delta t + \mathbb{E}\big[V(b_{t+\delta t}, t + \delta t) \mid b\big] \Big\}
```

The boundary where the two options are equal is the decision bound. It collapses over time whenever difficulty is uncertain. In changing environments, the ideal observer discounts old evidence at a rate set by the hazard rate h, with nonlinear leak. Rats approach this optimum in the dynamic clicks task ([Piet et al. 2018](https://www.nature.com/articles/s41467-018-06561-y)):

```latex
\frac{dL}{dt} = \text{evidence}(t) - 2h \sinh(L)
```

Confidence is read from the same variable as P(correct | x, t), which matches LIP during post-decision wagering ([Kiani & Shadlen 2009](https://pmc.ncbi.nlm.nih.gov/articles/PMC2738936)).

### 3.8 Latent dynamical models fitted to population data

The newest models are inferred from recordings rather than written down in advance. Latent spike-train models first pitted ramping against stepping ([Latimer et al. 2015](https://ui.adsabs.harvard.edu/abs/2015Sci...349..184L)). Deep-learning methods now infer the flow field f directly. In rat frontal cortex and striatum, [Luo et al. 2025](https://postlab.psych.wisc.edu/wp-content/uploads/sites/2238/2025/09/Luoetal2025.pdf) found two regimes. In the first, sensory input drives accumulation. In the second, autonomous dynamics take over, flowing along a nearly orthogonal neural mode. The switch marks a commitment time that varied widely from trial to trial and was not locked to stimulus or response.

### 3.9 Model comparison

| Model | State variable | Stopping rule | Explains well | Falls short on |
| --- | --- | --- | --- | --- |
| SDT | One noisy sample | Criterion | Accuracy, bias, ROC curves | Anything about time |
| SPRT / DDM | Log-likelihood ratio | Fixed ± bound | Joint accuracy and RT; LIP ramps; speed-accuracy trade-off | Fast errors, >2 options, urgency |
| Full DDM | DV plus across-trial variability | Fixed bound | RT distribution shapes, fast and slow errors | Extra parameters with weak neural grounding |
| Collapsing bound / urgency gating | Filtered evidence × urgency | Bound that falls over time | Mixed difficulty, deadlines, PMd/M1 data | Hard to tell apart from noise variability in RTs alone |
| LBA | Independent linear accumulators | First past the post | Many options; fast fitting | No within-trial noise; no neural dynamics |
| LCA | Leaky, mutually inhibiting rates | Absolute bound | Primacy and recency; many options | Leak and inhibition trade off and are hard to identify separately |
| Wang attractor network | NMDA gating variables | Attractor capture | Ramping, winner-take-all, persistent activity | Fine-tuning, many parameters, single area |
| aDDM | Fixation-weighted value difference | Fixed bound | Gaze-choice coupling in value choice | Why gaze moves is left outside the model |
| Divisive normalization | Value relative to the set on offer | (Paired with any accumulator) | Context effects, set-size effects | No dynamics on its own |
| RL and RL-DDM | Learned action values | Softmax or bound | Learning curves, dopamine RPEs | Within-trial dynamics are borrowed from the DDM |
| Bayesian / POMDP | Belief state | Optimal-stopping boundary | Priors, volatility, confidence, costs | Computationally heavy; the circuit is not specified |
| Latent neural dynamics | Low-dimensional neural state | Regime change, e.g. SC burst | Single-trial neural data; commitment time | Descriptive; needs mapping back to theory |

## 4. Five new ways to model decision-making

The five proposals below each target a gap that existing models leave open. The gaps are: redundancy across areas, the moment of commitment, choice among many options, oscillatory signatures, and energy limits. Each proposal comes with a formalism, predictions that would falsify it, and an experiment to test it. A brief literature search found no published version of any of them. The closest prior work is named under each, so the claims of novelty can be checked.

| # | Proposal | Core mathematics | Gap it addresses | Signature prediction |
| --- | --- | --- | --- | --- |
| 1 | Consensus accumulation over a multi-area graph | Graph-Laplacian SDE; spectral graph theory | Why silencing LIP or PPC is compensated | The cost of silencing an area depends on its weight in the consensus mode, not on how decision-like its neurons look |
| 2 | Soft-hazard jump-diffusion commitment | Piecewise-deterministic Markov process; survival analysis | Ramping vs stepping; commitment not locked to the response | Evidence weight falls to zero after the inferred commitment; the DV at commitment spreads more as β falls |
| 3 | Accumulation on the probability simplex | Wright–Fisher diffusion from population genetics | Many options, normalization, context effects | The across-trial variance of each option's share ∝ p(1−p), shrinking as commitment nears |
| 4 | Commitment as a synchronization transition | Kuramoto oscillators; bifurcation theory | Oscillatory signatures; how conflict raises the threshold | Phase dispersion raises the effective bound linearly; critical slowing just before choice |
| 5 | Energy-priced optimal stopping | Reward-rate optimization with a metabolic cost; reservoir dynamics | Fatigue and drift of parameters across a session | Fitted drift and bound move together along one curve set by the energy price λ |

### 4.1 Consensus accumulation over a multi-area graph

**Idea.** The decision variable is not held by one area. It is the consensus state of several coupled accumulators (LIP, FEF, dlPFC, caudate, and FOF/ADS in rodents), read out by SC.

**Why.** LIP shows the cleanest DV yet can be silenced with little effect, and the IBL map shows choice signals spread across the brain. A rat multi-region network model has also found redundant FOF–striatum accumulation ([preprint, 2024](https://pmc.ncbi.nlm.nih.gov/articles/PMC11257434)). What is missing is a theory that predicts *how much* each lesion should matter.

**Formalism.** Each area a holds xₐ, with its own leak κₐ (a timescale hierarchy) and input weight wₐ. Areas are coupled through the graph Laplacian L = D − W:

```latex
d\mathbf{x} = \big[\mathbf{w}\, s(t) - (K + L)\,\mathbf{x}\big]dt + \Sigma^{1/2} d\mathbf{W}_t, \qquad K = \mathrm{diag}(\kappa_a)
\\[4pt]
y(t) = \mathbf{c}^{\top}\mathbf{x}(t), \qquad \text{commit when } |y| \ge \theta
```

With strong coupling, all areas share the mode spanned by L's zero eigenvector (the consensus mode). The network then reduces to a single DDM whose drift and noise are averages over the nodes. Silencing node a deletes a row and column of L. If the graph stays connected, the consensus survives with a smaller SNR. A brief perturbation decays at rate λ₂(L), the graph's algebraic connectivity. Slower recovery over sessions comes from reward-modulated plasticity of the readout weights **c**.

**Predictions.**

1. Silencing an area costs accuracy in proportion to its weight in the consensus mode, not to the strength of its choice-predictive activity.
2. Silencing two areas that together cut the graph causes a super-additive deficit; silencing two well-connected areas does not.
3. Inter-area DV fluctuations are correlated near 1, with a lag set by λ₂.
4. A brief optogenetic kick to one area shifts choice only if it lands within \~1/λ₂ of commitment.

**Test.** Record LIP, FEF, dlPFC, caudate and SC together with Neuropixels, and estimate L from the noise covariance of decoded DVs. Then silence single areas and pairs transiently, and compare the deficits with the predicted ranking.

**Closest prior work.** Multi-region RNNs and the cortical timescale hierarchy ([Pinto et al. 2022](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC9203055/)). These do not derive lesion predictions from graph spectra.

### 4.2 Soft-hazard jump-diffusion commitment

**Idea.** Commitment is a random event whose hazard rises steeply with |x|, rather than a hard bound. When it happens, the state jumps into a separate, input-insensitive dynamical mode.

**Why.** LIP shows diffusion while SC shows bursts. The rat frontal cortex switches regime at a commitment time that is not locked to the response ([Luo et al. 2025](https://postlab.psych.wisc.edu/wp-content/uploads/sites/2238/2025/09/Luoetal2025.pdf)). Single neurons look sometimes like ramps and sometimes like steps. A hard-bound DDM produces none of this.

**Formalism.** A two-state stochastic hybrid system: deliberation (D), then committed (C).

```latex
\text{D:}\quad dx = A\,dt + c\,dW_t, \qquad \lambda(x, t) = \lambda_0 \exp\!\big[\beta\,(|x| - \theta(t))\big]
\\[4pt]
P(T_c > t \mid x_{0:t}) = \exp\!\Big(-\int_0^t \lambda(x_s, s)\,ds\Big)
\\[4pt]
\text{C:}\quad d\mathbf{y} = -\nabla U_{\pm}(\mathbf{y})\,dt + \epsilon\, d\mathbf{W}_t, \quad \mathbf{y} \perp x\text{-mode}, \qquad RT = T_c + T_{\text{motor}}
```

As β → ∞ this recovers the hard-bound DDM. With finite β, single neurons that mix the D and C modes look like ramps or steps, depending on their loadings. The jump into mode C is what SC bursting would reflect. The likelihood of spikes and choices together is tractable with particle filtering.

**Predictions.**

1. Aligned to the inferred commitment time, the psychophysical kernel drops abruptly to zero. Aligned to the response, it fades over a window that widens as β falls.
2. The across-trial spread of LIP's decoded DV at commitment grows as β falls: roughly 1/β, plus a floor from discrete evidence jumps (model 7).
3. Some commitments happen at low |x|. These "premature commits" should be most common in long trials and least accurate.
4. Phasic arousal (pupil) changes β, the sharpness of commitment, rather than θ.

**Test.** Use Poisson clicks with simultaneous frontal, striatal and SC recordings; fit β and θ per subject. Sub-threshold SC microstimulation should raise λ₀ (an earlier commitment) without changing the accumulation slope.

**Closest prior work.** Collapsing-bound DDMs and the nTc framework of Luo et al., which this formalizes as a generative model.

### 4.3 Accumulation on the probability simplex (Wright–Fisher choice)

**Idea.** For N options, the state is a vector of shares p ∈ Δᴺ⁻¹ that sum to 1. Shares evolve like allele frequencies under selection and drift: each option's value vᵢ acts as its fitness, and the neural pool size Nₑ sets the noise.

**Why.** Divisive normalization makes value codes relative ([Louie et al. 2013](https://pmc.ncbi.nlm.nih.gov/articles/PMC3625302)), but it has no dynamics of its own. Multi-alternative DDMs need hand-built bounds ([Roxin 2019](https://pmc.ncbi.nlm.nih.gov/articles/PMC6609930)). A state confined to the simplex builds in normalization, bounded activity and commitment-dependent noise.

**Formalism.**

```latex
dp_i = p_i\Big(v_i - \sum_j p_j v_j\Big)dt + dM_i, \qquad \mathrm{Cov}(dM_i, dM_j) = \frac{p_i \delta_{ij} - p_i p_j}{N_e}\,dt
\\[4pt]
\text{commit to } i \text{ when } p_i \ge 1 - \varepsilon, \qquad p_i(0) = \tfrac{1}{N}
```

For two options with Δv = v₁ − v₂, this is dp = Δv·p(1−p)dt + √(p(1−p)/Nₑ) dW. Kimura's fixation-probability formula then gives the psychometric function in closed form:

```latex
P(\text{choose } 1) = \frac{1 - e^{-2N_e \Delta v\, p_0}}{1 - e^{-2N_e \Delta v}} \;\xrightarrow{\;p_0 = 1/2\;}\; \frac{1}{1 + e^{-N_e \Delta v}}
```

The logistic emerges, as in the DDM, but now with a mechanistic reading: sensitivity is the effective number of neurons times the value difference.

**Predictions.**

1. The across-trial variance of the population share for an option scales as p(1−p)/Nₑ. It peaks at indecision and *shrinks* as commitment nears. A DDM predicts variance that grows with time.
2. Starting shares fall as 1/N with more options, so baseline option-coding activity drops with set size while total activity stays fixed.
3. The deterministic part keeps the log-odds drift between any two options at vᵢ − vⱼ, whatever else is on offer. In simulation (model 8), adding a third option moved the A:B odds by under 10% at every network size. Large decoy effects must therefore enter through the values themselves, not the competition.
4. Recruiting more neurons (larger Nₑ, e.g. with attention) steepens the psychometric curve without changing the value code.

**Test.** Run value-based choice with 2, 3, 4 and 6 options and decoy conditions, while recording OFC or LIP populations. Test the p(1−p) variance law against the DDM's growing-variance law.

**Closest prior work.** Multi-alternative DDMs, the LCA, normalization models, and entropic-barrier diffusion ([Fernandez Slezak et al. 2018](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC5851639/)). None uses Wright–Fisher dynamics or their fixation results.

### 4.4 Commitment as a synchronization transition

**Idea.** Each option is represented by an assembly of oscillating units spread across cortex and basal ganglia. Accumulated evidence strengthens an assembly's coupling. Commitment is the moment that assembly crosses the Kuramoto synchronization threshold.

**Why.** Theta and beta signatures track accumulation and conflict ([van Vugt et al. 2012](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC3398314/)). Evidence impact varies with oscillatory phase ([Wyart et al. 2012](https://pmc.ncbi.nlm.nih.gov/articles/PMC3975574)). Midfrontal–STN theta coupling rises under conflict. Rate models have no place for phase, and phase models have no account of commitment.

**Formalism.**

```latex
\frac{d\phi_{ik}}{dt} = \omega_{ik} + \frac{K_i(t)}{M}\sum_{l=1}^{M} \sin(\phi_{il} - \phi_{ik}) + \xi_{ik}(t), \qquad K_i(t) = K_0 + g\,x_i(t)
\\[4pt]
R_i e^{\mathrm{i}\psi_i} = \frac{1}{M}\sum_k e^{\mathrm{i}\phi_{ik}}, \qquad R_i \approx \sqrt{1 - K_c/K_i}\ \text{ for } K_i > K_c = 2(\gamma + D)
```

Here xᵢ is accumulated evidence (from any accumulator, e.g. an LCA), γ is the spread of natural frequencies, and D is phase-noise intensity. Commitment happens when Rᵢ reaches R\*. The implied evidence bound is linear in the frequency spread:

```latex
x^{*} = \frac{1}{g}\Big(\frac{2(\gamma + D)}{1 - R^{*2}} - K_0\Big)
```

An STN or midfrontal input that desynchronizes (raises γ) therefore raises the bound. This gives a circuit mechanism for "hold your horses" under conflict.

**Predictions.**

1. Inter-areal phase coherence rises along a square-root-shaped curve, steeper at crossing than the rate ramp. The time of crossing predicts RT better than rate-threshold crossing does.
2. Just before commitment, phase fluctuations show critical slowing: longer autocorrelation times and larger variance.
3. Closed-loop stimulation that adds phase dispersion should raise the bound without changing drift. Choices slow down, but accuracy improves only if integration is close to perfect (model 9).
4. STN DBS, by reducing dispersion, lowers the bound. This matches the impulsive choices seen under stimulation ([Cavanagh et al. 2011](https://link.springer.com/article/10.1038/nn.2925)).

**Test.** Record intracranially in humans (sEEG plus STN DBS leads) during random-dot decisions. Fit the model to coherence time-courses, then apply phase-targeted stimulation in theta.

**Closest prior work.** Oscillatory correlates of the DDM, and critical-slowing accounts of collective decisions ([Daniels et al. 2017](https://pmc.ncbi.nlm.nih.gov/articles/PMC5459926)). Neither treats commitment as a Kuramoto transition.

### 4.5 Energy-priced optimal stopping

**Idea.** Keeping an accurate integrator running costs metabolic energy. The brain chooses an effort level e, which lowers memory noise, together with a bound z, to maximize reward rate net of energy at price λ. Urgency is then the shadow price of energy.

**Why.** Drift rate and bound both shift across long sessions, with fatigue and with arousal. Standard models fit them as unrelated free parameters. Metabolic accounts of cognitive cost exist ([Christie & Schrater 2015](https://frontiersin.org/articles/10.3389/fnins.2015.00289/full)) but have not been tied to within-trial stopping.

**Formalism.** Effort lowers accumulator noise; the closed-form DDM error rate (ER) and decision time (DT) of section 3.2 then apply with the effective noise:

```latex
c_{\text{eff}}^2(e) = c^2 + \frac{\sigma_0^2}{e}, \qquad \mathrm{RR}(z, e) = \frac{R\,[1 - \mathrm{ER}(z, e)] - \lambda\, e\, \langle DT \rangle (z, e)}{\langle DT \rangle (z, e) + T_{nd} + T_{\text{iti}}}
\\[4pt]
(z^{*}, e^{*}) = \arg\max_{z,\, e}\, \mathrm{RR}(z, e), \qquad \frac{dE}{dt} = s - e(t), \quad \lambda = \lambda(E)
```

The energy reservoir E (e.g. glycogen) drains with effort and refills at supply rate s. As E falls, λ rises, and both e\* and z\* shift.

**Predictions.**

1. Across a session, fitted drift (via c\_eff) and bound are not independent: they move together along one curve parameterized by λ.
2. Rest or glucose intake moves subjects back along the same curve.
3. Only the ratio λ/R sets the optimum, so doubling reward should have the same effect as halving the energy price. This gives a quantitative cross-check between reward and metabolic manipulations.
4. LIP baseline rates and ramp amplitudes fall late in sessions, in step with the fitted e\*.
5. Phasic arousal (LC) acts as a temporary rise in e, raising drift for that trial at a measurable later cost.

**Test.** Run long-session random-dot tasks in humans with pupillometry and MR spectroscopy of lactate and glucose, with rest and glucose interventions. In monkeys, fit DDM parameters in blocks and test the one-dimensional constraint.

**Closest prior work.** Reward-rate-optimal DDM analyses ([Bogacz et al. 2006](https://sites.engineering.ucsb.edu/~moehlis/moehlis_papers/psych.pdf)), robust-integrator trade-offs ([Cain et al. 2013](https://pmc.ncbi.nlm.nih.gov/articles/PMC3653050)) and metabolic cognitive-cost models.

&#91;embedded content: the five proposals mapped onto pipeline stages\]

Proposals 1 and 3 change what is accumulated. Proposals 2 and 4 change how commitment happens. Proposal 5 changes the costs that set the bound and the effort.

## 5. Five generative models that simulate brain activity

Only two of proposals 1–5 simulate brain activity, and even they do it at a coarse level. Models 6–10 below are written as neural circuits with explicit observation models. When run, they produce spikes, single-neuron rates, population trajectories, LFP, EEG, BOLD and pupil signals that can be compared directly with recordings. Each turns one earlier proposal into neural form and adds a mechanism it lacked. Every result below comes from running the attached code. Parameters were tuned by hand to give monkey-, rat- or human-like accuracy and RTs; they are not fits to any dataset.

| Proposal | Does it simulate activity? | What it outputs | Neural version |
| --- | --- | --- | --- |
| 1 Graph consensus | Partly | One decision variable per brain area | Model 6 |
| 2 Soft-hazard commitment | Not without an observation model | Latent DV and commitment time | Model 7 |
| 3 Simplex accumulation | No | Option shares and choices | Model 8 |
| 4 Synchronization transition | Partly | Oscillator phases and coherence | Model 9 |
| 5 Energy-priced stopping | No | Optimal bound and effort | Model 10 |

| Model | Scale | Simulated signals | Compare with |
| --- | --- | --- | --- |
| 6 Multi-area attractor network with homeostatic compensation | 3 cortical areas + SC | Pool firing rates, SC bursts, choices, RTs; lesion and recovery over sessions | Multi-area Neuropixels; chronic inactivation |
| 7 Low-rank network with a collicular latch | 200 neurons + 2 SC units | Single-neuron rates (ramps and steps), latent trajectories, psychophysical kernels | Population recordings in FOF/ADS/LIP during clicks |
| 8 Moran recruitment network | Pools of binary units | Pool rates, spike rasters, noise statistics, multi-option choice | OFC/LIP during multi-option choice |
| 9 Synchronizing assemblies with EEG read-out | 2 × 60 oscillators + accumulators | Gamma LFP, order parameter, CPP, motor beta, midfrontal theta | Human EEG/MEG, sEEG, DBS |
| 10 Energy-limited network with LC gain | 4 regions + LC | Rates, EZ-diffusion parameters, BOLD, pupil, across a whole session | fMRI, pupillometry, long sessions |

### 5.1 Model 6: multi-area attractor network with homeostatic compensation

**Circuit.** LIP, FEF and caudate are each a reduced [Wong & Wang (2006)](https://www.cns.nyu.edu/wanglab/publications/pdf/wong2006.pdf) module with two NMDA-gated pools, one per choice. Pools coding the same choice excite each other across areas (consensus coupling g). The SC reads a weighted sum of their rates and bursts when it crosses a threshold. Every pool also has a slow bias current b that drifts toward a firing-rate set point (homeostatic intrinsic plasticity).

```latex
\frac{dS_{a,i}}{dt} = -\frac{S_{a,i}}{\tau_S} + (1 - S_{a,i})\,\gamma\, H(x_{a,i}), \qquad x_{a,i} = (J_{11} - 2g) S_{a,i} - J_{12} S_{a,j} + g \sum_{b \ne a} S_{b,i} + I_0 + I^{\text{stim}}_i + I^{\text{noise}}_{a,i} + b_{a,i}
\\[4pt]
\tau_{SC} \frac{dr^{SC}_i}{dt} = -r^{SC}_i + F\Big(\sum_a c_a\, r_{a,i} - \theta\Big), \qquad \Delta b_{a,i} = \eta\,\big(r^{*} - \langle r_{a,i} \rangle_{\text{block}}\big)
```

**What the simulation shows.**

- The three areas ramp in step, at a slope set by coherence. SC stays near 5 Hz, then bursts past 50 Hz in the last \~100 ms. Choices run from 49% at 0% coherence to 100% at 51.2%, with RTs from 0.75 s down to 0.39 s.
- Cutting the output of LIP's pool for one target by just 10% dropped choices of that target at 0% coherence from 49% to 13%. Attractor competition amplifies small asymmetries.
- Homeostasis removed most of the bias within \~2,000 trials (43% after 6,000 trials). The silenced pool's bias current rose by \~1.2 pA.
- Lifting the inactivation produced a rebound bias the other way: 81% at 0% coherence, fading over \~2,000 trials.
- Retuning the SC readout weights could *not* cancel the bias; trials went undecided instead. In this circuit, compensation has to happen in cortex.

**Predictions.** (1) After days of inactivation, releasing it should cause an opposite bias. (2) The silenced area's surviving neurons should become more excitable. (3) SC readout changes alone cannot compensate.

**Test.** Chronic chemogenetic silencing of LIP with daily psychometrics, then release; record LIP excitability before and after.

&#91;image: Model 6 simulation: LIP ramps, SC burst, lesion bias, compensation and rebound\]

*Figure 6. Model 6. (a) LIP pools by coherence. (b) Areas and SC aligned to commitment. (c) Psychometric curves: intact, first block of silencing, after compensation, and after release. (d) Bias across trials.*

### 5.2 Model 7: low-rank network with a collicular latch

**Circuit.** 200 rate neurons share rank-2 connectivity. Mode m₁ is a line attractor that integrates Poisson clicks; mode m₂ is orthogonal and ignores input. Two SC-like trigger units form a noisy bistable latch. When one ignites, it gates the input off and drives the population along m₂. This is the soft-hazard commitment of proposal 2, built from neurons.

```latex
\tau \frac{d\mathbf{x}}{dt} = -\mathbf{x} + \mathbf{m}_1 \kappa_1 + K\, \mathbf{m}_2 (g_R - g_L) + (1 - g_R - g_L)\, \mathbf{m}_1 \sum_k \epsilon_k \delta(t - t_k) + \sigma \boldsymbol{\xi}(t), \qquad \kappa_1 = \tfrac{1}{N}\mathbf{n}_1^{\top}\mathbf{x}
\\[4pt]
\tau_g \frac{dg_R}{dt} = -g_R + \sigma\big(\beta(\kappa_1 - \theta) + 8 g_R - 6 g_L - 4\big) + \sigma_g \xi_R(t), \qquad r_i = 8 \log\big(1 + e^{\,b_i + x_i}\big)\ \text{Hz}
```

**What the simulation shows.**

- Behaviour is rat-like: P(right) goes 0.04 → 0.22 → 0.77 → 0.96 for log click-rate ratios of −1.5, −0.5, +0.5 and +1.5. Mean RT is 0.43–0.74 s.
- Neurons loading on m₁ and neurons loading on m₂ both *ramp* on the trial average. On single trials the m₂ neurons jump at the latch time, reproducing the ramping-versus-stepping ambiguity.
- Latent trajectories run along κ₁ and then turn sharply into κ₂, the regime switch reported by Luo et al. (2025).
- Aligned to the latch, the click kernel falls to zero; aligned to the response, it peaks \~150 ms earlier.
- A softer latch (β = 2.5 vs 12) widened the DV at commitment, with SD 0.32 vs 0.21. The spread grows as β falls but is not exactly 1/β: click jumps and latch delay add a floor.

**Predictions.** Step-like neurons should load on a mode orthogonal to the integration mode. Clicks after the neurally inferred commitment should carry no weight.

**Test.** Fit the model to frontal–striatal–SC recordings during the clicks task; check the kernel against the inferred latch time.

&#91;image: Model 7 simulation: ramp and step neurons, latent trajectories, kernels, behaviour\]

*Figure 7. Model 7. (a) Ramp- and step-type neurons on the trial average. (b) Single trials of a step-type neuron sorted by latch time. (c) Latent trajectories. (d) Kernels aligned to commitment and to response. (e) DV at commitment for soft and sharp latches. (f) Behaviour.*

### 5.3 Model 8: Moran recruitment network

**Circuit.** Normalization holds total activity fixed at N active units, shared among K option pools. At rate ν per unit, one active unit falls silent, and a silent unit in pool j turns on with probability ∝ nⱼ fⱼ, where fⱼ = exp(s·vⱼ). This is a Moran process; proposal 3's Wright–Fisher diffusion is its large-N limit. A pool fires at 5 + 40p Hz, and spikes are Poisson.

```latex
P\big(n_j \to n_j + 1,\; n_k \to n_k - 1\big) = \frac{n_j f_j}{\sum_l n_l f_l} \cdot \frac{n_k}{N}, \qquad \mathbb{E}\big[(\Delta p)^2 \mid p\big] = \frac{2\nu\, p(1-p)}{N}\, \Delta t
\\[4pt]
P(\text{reach } 0.9N \text{ before } 0.1N) = \frac{1}{1 + (f_A / f_B)^{-0.4N}}
```

**What the simulation shows.**

- With two options, the better one wins 89% of the time (RT 0.69 s); with four, 63% (RT 1.08 s). Baseline pool rates are 25 Hz and 15 Hz respectively. Mean RT rises from 0.72 s to 1.38 s between 2 and 8 options, roughly linearly in log K.
- Moment-to-moment variance of a pool's share follows 2νp(1−p)/N: 0.20/s at indecision versus 0.06/s near commitment. A DDM predicts a constant.
- Simulated psychometric curves match the exact Moran formula for N = 50, 100 and 200.
- With difficulty matched across N, the A:B log-odds were 0.96–1.04 alone, 0.96–1.07 with a copy of B added, and 0.89–0.95 with a worse decoy added. The competition moves the odds by under 10% at every network size.

**Predictions.** Variability of pool activity should peak at indecision and shrink as commitment nears. Large decoy or similarity effects must enter through the values themselves, not through the competition. This revises prediction 3 of proposal 3.

**Test.** Record OFC or LIP during 2-, 4- and 6-option choices; regress the variance of activity increments on the pool's share.

&#91;image: Model 8 simulation: pool rates, spikes, noise law, psychometrics, decoy test, set size\]

*Figure 8. Model 8. (a) Pool rates with 2 and 4 options. (b) Simulated spikes from one 3-option trial. (c) Increment variance versus share. (d) Psychometric curves versus the exact formula. (e) A:B odds with a third option. (f) RT versus number of options.*

### 5.4 Model 9: synchronizing assemblies with an EEG read-out

**Circuit.** Each choice is an assembly of 60 phase oscillators near 40 Hz (gamma), spread across fronto-parietal cortex. A leaky competing accumulator xᵢ raises its assembly's coupling. Commitment happens when an assembly's order parameter reaches 0.6. Co-activation of both accumulators (conflict) drives midfrontal theta, which adds phase noise. The observation model then produces assembly LFPs, a CPP at Pz, 20 Hz motor beta at C3/C4 that falls with the contralateral assembly's synchrony, and theta at Fz.

```latex
d\phi_{ik} = \big[\omega_{ik} + K_i R_i \sin(\psi_i - \phi_{ik})\big]dt + \sqrt{2D}\, dW_{ik}, \qquad K_i = K_0 + g\, x_i, \qquad D = D_0 + d\cdot 2\min(x_L, x_R) + D_{\text{stim}}
\\[4pt]
\text{LFP}_i = \tfrac{1}{M}\sum_k \cos\phi_{ik}, \qquad \text{Pz} = h * \max(x_L, x_R) + \varepsilon, \qquad \beta_{C3} \propto 1 - 0.6\, R_{\text{contra}}
```

**What the simulation shows.**

- The Kuramoto threshold K\_c = 2(γ + D) held in the network. Isolated assemblies synchronized near K ≈ 40 rad/s at D = 2 and ≈ 65 at D = 15; the formula gives 41.7 and 67.7.
- Accuracy runs from 48% (3.2% coherence) to 100% (51.2%), with RT from 1.11 s to 0.76 s. The chosen assembly's order parameter climbs to 0.6 while the unchosen one stays near 0.2. Its gamma LFP grows visibly at commitment.
- The simulated CPP converges to a similar level at commitment. Motor beta drops contralateral to the choice, faster for stronger evidence.
- Trials with more Fz theta committed at a higher accumulator level: 1.13 in the lowest theta quintile versus 1.43 in the highest.
- Adding phase noise (D\_stim = 8) slowed choices by 0.2–0.5 s. It raised accuracy at 12.8% (0.73 → 0.83) and 25.6% (0.86 → 0.95) coherence, but not at 3.2%. With a leakier accumulator, the same stimulation slowed choices without improving accuracy.

**Grounding.** In human EEG, parietal gamma oscillations track evidence accumulation, and fronto-parietal synchronization predicts the accuracy of value-based choices ([Polanía et al. 2014](https://www.zne.uzh.ch/dam/jcr:00000000-0327-8814-ffff-fffffc02ffb7/Abstract_Polania.txt)). Stimulation that alters fronto-parietal phase coupling changes the precision of value-based choices ([Polanía et al. 2015](https://pmc.ncbi.nlm.nih.gov/articles/PMC4560799)). Choice-predictive beta and gamma activity builds up gradually in human motor cortex ([Donner et al. 2009](https://pubmed.ncbi.nlm.nih.gov/19747828/)).

**Test.** In sEEG patients with STN leads, fit the model to gamma coherence and theta time courses, then apply phase-targeted stimulation.

&#91;image: Model 9 simulation: gamma LFP, order parameter, CPP, motor beta, theta and stimulation\]

*Figure 9. Model 9. (a) Single-trial gamma LFP of both assemblies. (b) Order parameter aligned to commitment. (c) Simulated CPP. (d) Motor beta lateralization. (e) Accumulator level at commitment versus Fz theta. (f) Effect of added phase noise.*

### 5.5 Model 10: energy-limited network with LC gain, BOLD and pupil

**Circuit.** A Wong–Wang module (LIP) receives input from a visual node. LC gain G scales the sensory signal and lowers accumulator noise; this is the "effort" of proposal 5. Spikes and arousal drain an energy reservoir E, which refills slowly. The LC sets G from the product of energy and reward. BOLD comes from a Balloon–Windkessel model of each region at TR = 1 s. Pupil comes from LC activity convolved with a standard pupil response function. Each block is fitted with EZ-diffusion to read out drift v and boundary a.

```latex
G = 0.4 + \frac{2.4}{1 + e^{-7(E R / R_0 - 0.45)}}, \qquad \sigma_{\text{acc}} = \sigma_0 \sqrt{0.5 + 0.5/G}, \qquad E_{k+1} = E_k - 0.006\, C_k + 0.03\,(1 - E_k)
\\[4pt]
C_k = \langle \text{spikes per trial} \rangle + 4G, \qquad \text{pupil}(t) = (\text{LC} * h)(t), \quad h(t) \propto t^{10.1} e^{-10.1\, t / 0.93}
```

**What the simulation shows.**

- Over eight blocks of 400 trials, E fell from 1.0 to 0.47 and G from 2.75 to 1.67. Accuracy at 6.4% coherence fell from 97.8% to 86.2%, while mean RT barely moved (0.67 → 0.70 s).
- The fitted drift fell from 0.37 to 0.23 and the boundary from 0.102 to 0.081, together. After a rest the network returned to v = 0.33, a = 0.097. Doubling reward at low energy restored v = 0.36, a = 0.103. All blocks fall near one (v, a) curve.
- Visual BOLD was about 30% lower late in the session; LIP BOLD dropped less. Phasic pupil responses shrank, and LIP ramps were shallower.
- In this model, reward and energy enter only as their product, so the reward result is built in. The empirical question is whether real fatigue and reward data lie on one curve.

**Predictions.** Fatigue lowers drift and boundary together. Rest, glucose and reward should move people back along the same curve. Pupil responses and sensory BOLD should decline in step with the fitted drift.

**Test.** Run long random-dot sessions with fMRI and pupillometry, with rest and reward interventions; fit EZ-diffusion per block.

&#91;image: Model 10 simulation: energy, LC gain, EZ fits, BOLD, pupil and LIP rates\]

*Figure 10. Model 10. (a) Energy and LC gain across blocks. (b) Fitted drift and boundary. (c) Blocks in the (v, a) plane. (d) Simulated BOLD early and late. (e) Simulated pupil. (f) LIP rates early and late.*

**Code.** Each model is a standalone Python script (numpy, scipy, matplotlib) that regenerates its figure in under two minutes. The package is attached in the chat.

## 6. Synthesis and open questions

The field agrees on *what* is computed: bounded accumulation of evidence or value, adjusted by priors, urgency and costs. It does not agree on *where and how* that is done. The best single-trial evidence (drift-diffusion in LIP, bursts in SC, regime switches in rat frontal cortex) sits uneasily beside inactivation results that show compensation. The most useful next models will be generative across areas and fitted to brain-wide data.

**Open questions:**

1. **Necessity vs presence.** Which areas are necessary for the DV, and how quickly does the rest of the network compensate when one is lost?
2. **What is the bound, physically?** Are SC bursts, basal ganglia disinhibition and frontal regime transitions one event seen in three places, or three separate stopping mechanisms?
3. **Where do priors, value and urgency enter?** Each could act on the starting point, the drift or the bound. Different areas may implement different routes.
4. **Beyond two choices.** Most theory is built on binary tasks; natural decisions involve many options, sequential foraging and continuous actions.
5. **Across species.** It is unclear how rodent FOF/M2 maps onto primate FEF/dlPFC, and whether brain-wide mouse results hold in primates.
6. **Costs.** How does the brain represent the cost of time, effort and energy that normative models assume?

**Suggested order for testing the proposals.** Proposal 2 (soft-hazard commitment) can be tested now on existing clicks and Neuropixels datasets. Proposal 1 (graph consensus) needs simultaneous multi-area recordings with paired inactivation. Proposals 3 and 5 need new behavioural designs: set-size and decoy manipulations, and long sessions with metabolic measures. Proposal 4 needs human intracranial recordings with phase-targeted stimulation, so it is the most demanding. Models 6–10 make each test concrete, because their code generates the neural signatures to look for before any data are collected.

## References

These sources were opened or searched for this review:

- Bartra, McGuire & Kable (2013). [The valuation system: a meta-analysis of BOLD fMRI experiments examining neural correlates of subjective value](https://pmc.ncbi.nlm.nih.gov/articles/PMC3756836). *NeuroImage*.
- Bogacz, Brown, Moehlis, Holmes & Cohen (2006). [The physics of optimal decision making](https://sites.engineering.ucsb.edu/~moehlis/moehlis_papers/psych.pdf). *Psychological Review*.
- Brunton, Botvinick & Brody (2013). [Rats and humans can optimally accumulate evidence for decision-making](https://oar.princeton.edu/rt4ds/file/2557/rats.pdf). *Science*.
- Cain, Barreiro, Shadlen & Shea-Brown (2013). [Neural integrators for decision making: a favorable tradeoff between robustness and sensitivity](https://pmc.ncbi.nlm.nih.gov/articles/PMC3653050). *J Neurophysiol*.
- Carland, Thura & Cisek (2019). [The urge to decide and act](https://www.uni-marburg.de/en/irtg1901/study-program/seminars/carlandthuracisek2019-the-urge-to-decide-and-act.pdf). *The Neuroscientist*.
- Cavanagh et al. (2011). [Subthalamic nucleus stimulation reverses mediofrontal influence over decision threshold](https://link.springer.com/article/10.1038/nn.2925). *Nature Neuroscience*.
- Christie & Schrater (2015). [Cognitive cost as dynamic allocation of energetic resources](https://frontiersin.org/articles/10.3389/fnins.2015.00289/full). *Frontiers in Neuroscience*.
- Daniels, Flack & Krakauer (2017). [Dual coding theory explains biphasic collective computation in neural decision-making](https://pmc.ncbi.nlm.nih.gov/articles/PMC5459926). *Frontiers in Neuroscience*.
- de Gee et al. (2017). [Dynamic modulation of decision biases by brainstem arousal systems](https://elifesciences.org/articles/23232v2). *eLife*.
- de Gee et al. (2020). [Pupil-linked phasic arousal predicts a reduction of choice bias across species and decision domains](https://elifesciences.org/articles/54014.pdf). *eLife*.
- Drugowitsch, Moreno-Bote, Churchland, Shadlen & Pouget (2012). [The cost of accumulating evidence in perceptual decision making](https://pmc.ncbi.nlm.nih.gov/articles/PMC3329788). *J Neurosci*.
- Erlich, Brunton, Duan, Hanks & Brody (2015). [Distinct effects of prefrontal and parietal cortex inactivations on an accumulation of evidence task in the rat](https://elifesciences.org/articles/05457). *eLife*.
- Fernandez Slezak, Sigman & Cecchi (2018). [An entropic barriers diffusion theory of decision-making in multiple alternative tasks](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC5851639/). *PLoS Comput Biol*.
- Fetsch, Kiani, Newsome & Shadlen (2014). [Effects of cortical microstimulation on confidence in a perceptual decision](https://pmc.ncbi.nlm.nih.gov/articles/PMC4141901). *Neuron*.
- Findling, Hubert et al., International Brain Laboratory (2025). [Brain-wide representations of prior information in mouse decision-making](https://archive-ouverte.unige.ch/unige:188000). *Nature*.
- International Brain Laboratory (2025). [A brain-wide map of neural activity during complex behaviour](https://experts.umn.edu/en/publications/a-brain-wide-map-of-neural-activity-during-complex-behaviour/). *Nature*.
- Jeurissen, Shushruth, El-Shamayleh, Horwitz & Shadlen (2022). [Deficits in decision-making induced by parietal cortex inactivation are compensated at two timescales](https://pmc.ncbi.nlm.nih.gov/articles/PMC9233071). *Neuron*.
- Katz, Yates, Pillow & Huk (2016). [Dissociated functional significance of decision-related activity in the primate dorsal stream](https://www.cnbc.cmu.edu/braingroup/papers/katz_etal_2016.pdf). *Nature*.
- Kiani & Shadlen (2009). [Representation of confidence associated with a decision by neurons in the parietal cortex](https://pmc.ncbi.nlm.nih.gov/articles/PMC2738936). *Science*.
- Krajbich, Armel & Rangel (2010). [Visual fixations and the computation and comparison of value in simple choice](https://www.rnl.caltech.edu/publications/pdf/krajbich2010.pdf). *Nature Neuroscience*.
- Latimer, Yates, Meister, Huk & Pillow (2015). [Single-trial spike trains in parietal cortex reveal discrete steps during decision-making](https://ui.adsabs.harvard.edu/abs/2015Sci...349..184L). *Science*. Reply: [Shadlen et al. (2016)](https://www.cns.nyu.edu/kianilab/papers/Shadlen_2016.pdf).
- Louie, Khaw & Glimcher (2013). [Normalization is a general neural mechanism for context-dependent decision making](https://pmc.ncbi.nlm.nih.gov/articles/PMC3625302). *PNAS*.
- Luo, Kim, Gupta, Bondy, Kopec, Elliott, DePasquale & Brody (2025). [Transitions in dynamical regime and neural mode during perceptual decisions](https://postlab.psych.wisc.edu/wp-content/uploads/sites/2238/2025/09/Luoetal2025.pdf). *Nature*.
- Mante, Sussillo, Shenoy & Newsome (2013). [Context-dependent computation by recurrent dynamics in prefrontal cortex](https://pmc.ncbi.nlm.nih.gov/articles/PMC4121670). *Nature*.
- [A multi-region recurrent circuit for evidence accumulation in rats](https://pmc.ncbi.nlm.nih.gov/articles/PMC11257434) (2024). *bioRxiv* preprint.
- O'Connell, Dockree & Kelly (2012). [A supramodal accumulation-to-bound signal that determines perceptual decisions in humans](https://wwwha.tcd.ie/Neuroscience/assets/PDF/OConnell_Dockree_Kelly_NNpublished.pdf). *Nature Neuroscience*.
- Padoa-Schioppa & Assad (2006). [Neurons in the orbitofrontal cortex encode economic value](https://pmc.ncbi.nlm.nih.gov/articles/PMC2630027). *Nature*.
- Piet, El Hady & Brody (2018). [Rats adopt the optimal timescale for evidence integration in a dynamic environment](https://www.nature.com/articles/s41467-018-06561-y). *Nature Communications*.
- Pinto, Tank & Brody (2022). [Multiple timescales of sensory-evidence accumulation across the dorsal cortex](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC9203055/). *eLife*.
- Roitman & Shadlen (2002). [Response of neurons in the lateral intraparietal area during a combined visual discrimination reaction time task](https://pmc.ncbi.nlm.nih.gov/articles/PMC6758024). *J Neurosci*.
- Roxin (2019). [Drift–diffusion models for multiple-alternative forced-choice decision making](https://pmc.ncbi.nlm.nih.gov/articles/PMC6609930). *J Math Neurosci*.
- Steinemann, Stine, Trautmann, Zylberberg, Wolpert & Shadlen (2024). [Direct observation of the neural computations underlying a single decision](https://elifesciences.org/articles/90859). *eLife*.
- Stine, Trautmann, Jeurissen & Shadlen (2023). [A neural mechanism for terminating decisions](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC10565788/). *Neuron*.
- Tajima, Drugowitsch & Pouget (2016). [Optimal policy for value-based decision-making](https://pmc.ncbi.nlm.nih.gov/articles/PMC4992126). *Nature Communications*.
- Thura, Cos, Trung & Cisek (2014). [Context-dependent urgency influences speed–accuracy trade-offs in decision-making and movement execution](https://pmc.ncbi.nlm.nih.gov/articles/PMC6608489). *J Neurosci*.
- Thura, Cabana, Feghaly & Cisek (2022). [Integrated neural dynamics of sensorimotor decisions and actions](https://doaj.org/article/7cb1aa2640da4edcb57893f936903f37). *PLoS Biology*.
- van Vugt, Simen, Nystrom, Holmes & Cohen (2012). [EEG oscillations reveal neural correlates of evidence accumulation](https://www.ncbi.nlm.nih.gov/pmc/articles/PMC3398314/). *Frontiers in Neuroscience*.
- Wong & Wang (2006). [A recurrent network mechanism of time integration in perceptual decisions](https://www.cns.nyu.edu/wanglab/publications/pdf/wong2006.pdf). *J Neurosci*.
- Wyart, de Gardelle, Scholl & Summerfield (2012). [Rhythmic fluctuations in evidence accumulation during decision making in the human brain](https://pmc.ncbi.nlm.nih.gov/articles/PMC3975574). *Neuron*.
- Yartsev, Hanks, Yoon & Brody (2018). [Causal contribution and dynamical encoding in the striatum during evidence accumulation](https://elifesciences.org/articles/34929). *eLife*.

These classic works are cited from standard knowledge and were not reopened for this review: Wald (1947) *Sequential Analysis*; Ratcliff (1978) *Psych Rev*; Schultz, Dayan & Montague (1997) *Science*; Usher & McClelland (2001) *Psych Rev*; Wang (2002) *Neuron*; Frank (2006) *Neural Networks*; Lo & Wang (2006) *Nat Neurosci*; Brown & Heathcote (2008) *Cogn Psychol*.

Added for section 5:

- Donner, Siegel, Fries & Engel (2009). [Buildup of choice-predictive activity in human motor cortex during perceptual decision making](https://pubmed.ncbi.nlm.nih.gov/19747828/). *Current Biology*.
- Polanía, Krajbich, Grueschow & Ruff (2014). [Neural oscillations and synchronization differentially support evidence accumulation in perceptual and value-based decision making](https://www.zne.uzh.ch/dam/jcr:00000000-0327-8814-ffff-fffffc02ffb7/Abstract_Polania.txt). *Neuron*.
- Polanía, Moisa, Opitz, Grueschow & Ruff (2015). [The precision of value-based choices depends causally on fronto-parietal phase coupling](https://pmc.ncbi.nlm.nih.gov/articles/PMC4560799). *Nature Communications*.

Model components taken from standard sources, not reopened for this review: Kuramoto (1984) phase oscillators; Moran (1958) process; Friston, Harrison & Penny (2003) Balloon–Windkessel haemodynamics; Hoeks & Levelt (1993) pupil response function; Wagenmakers, van der Maas & Grasman (2007) EZ-diffusion.
