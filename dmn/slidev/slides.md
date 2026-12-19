---
theme: default
title: The default mode network
author: Atrin Hojjat
layout: default
class: night
colorSchema: light
routerMode: hash
fonts:
  provider: none
drawings:
  enabled: false
---

<header>Neuroscience review · Atrin Hojjat</header>

# The default mode network

<div style="max-width:510px">When you sort cards, is this network more active as you figure out the rule or as you use it?</div>
<div class="cards"><span>♣</span><span>♦</span></div>

<!--
Imagine I hand you a deck and ask you to discover the sorting rule. After a few tries you figure it out. Now you just keep sorting. Which part would you expect to involve a brain network associated with rest?

DMN stands for default mode network. A network here means separate parts of the brain whose activity tends to change together. Default refers to a pattern researchers often see when no particular task is assigned. Keep the two stages of the card game in mind.
-->

---

<header>Overview / The default mode network</header>

# Distant regions can act together

<NetworkOverview />
<footer>Two views of the same left hemisphere. Curves show coordinated activity, not direct nerve pathways.</footer>

<!--
Look first at the two orange dots on the inside of the left hemisphere, one half of the brain. The posterior cingulate is toward the back and the medial prefrontal cortex is toward the forehead. Turn that same hemisphere around and you see the angular gyrus and lateral temporal cortex on the outer surface. A gyrus is a fold, and cortex means the folded outer sheet of the brain.

The dots are approximate landmarks. The arcs illustrate functional connectivity, meaning these regions' signals often rise and fall together. They do not trace physical fibers. We will see how this coordination relates to using a familiar rule and following a story.
-->

---

<header>01 / Discovery</header>

# The first clue was lower blood flow

<section>
<article><b>1997 · Nine studies</b>When people went from passive viewing to a demanding visual task, blood flow fell in the same set of regions.</article>
<article><b>2003 · Resting scans</b>Even without a task, signals in those far-apart regions rose and fell together.</article>
</section>
<aside>What were those regions doing during the quiet periods?</aside>
<footer>Shulman et al. 1997 · Raichle et al. 2001 · Greicius et al. 2003</footer>

<!--
Passive viewing means looking without having to make a decision about what you see. It was the baseline, the condition researchers used for comparison. The first studies used PET, or positron emission tomography, which uses a tracer to estimate local blood flow. A drop is relative to that baseline. The region is still active.

Raichle and colleagues proposed an organized default mode in 2001. Later scans showed functional connectivity, meaning that activity measured in separate regions varies together over time. That alone cannot tell us whether the regions are directly wired together.
-->

---

<header>02 / Anatomy</header>

# Where does the DMN sit?

<div class="anatomy">
<div class="row"><b>Front</b><div>Medial prefrontal cortex, behind the forehead near the midline.</div></div>
<div class="row"><b>Back</b><div>Posterior cingulate cortex and precuneus, on the inner surface toward the back.</div></div>
<div class="row"><b>Sides</b><div>Angular gyrus and lateral temporal cortex, above and around the ears.</div></div>
</div>
<Cortex />
<footer>Buckner &amp; DiNicola 2019 · Surface: FreeSurfer fsaverage5 via Nilearn</footer>

<!--
The model shows the left hemisphere, or half of the brain. The color shows the shape of the folds, not activity. The surface is an average across people. Cortex means the folded outer sheet of the brain, including the surfaces that face each other. Medial means toward the middle, lateral means toward the side, and posterior means toward the back.

The medial prefrontal cortex is often shortened to mPFC. The posterior cingulate cortex, or PCC, sits along a curved band of cortex. The precuneus is just above it. A gyrus is a raised fold. The angular gyrus sits near the junction of several lobes, the large divisions of the brain. These areas share a pattern of connections despite their distance apart.
-->

---
class: paper
---

<header>03 / Architecture</header>
<img class="figure" src="../figures/artifact/01_dmn_architecture.png" alt="Sensory signals reach a receiving rim more directly than the core. Modeled outputs return to all three sensory levels." />
<footer>Figure 1 from the DMN report · Detailed tissue measurements came from one donor.</footer>

<!--
Read from left to right. A sensory hierarchy groups areas by what they do. Primary areas handle basic sensations or movements. Unimodal areas combine information within one sense, such as vision. Heteromodal areas combine different kinds of information.

The principal gradient is the strongest pattern of variation in how cortical areas connect. Sensory and movement areas sit at one end. The DMN sits at the transmodal apex, the other end, where processing is less tied to any one sense.

Gray arrows show input to the rim. Laminated means arranged in distinct cell layers. The core gets less direct sensory input. ACC means anterior cingulate cortex, a region on the inner front surface. Blue arrows show outputs estimated by a model. The fine detail about cell layers came from one brain examined after death.
-->

---

<header>04 / Individual maps</header>

# One map can hide two neighbors

Four people each returned for 24 scans. In each brain, researchers found two networks side by side in at least eight areas.

<section>
<article><b>DN-A · Building a scene</b>Picture a café. Where is the door in relation to your table?</article>
<article><b>DN-B · Reading a situation</b>Your friend keeps glancing at the door. Who might they expect?</article>
</section>
<footer>Braga &amp; Buckner 2017 · DiNicola et al. 2023 · Du et al. 2024</footer>

<!--
Ask the audience to try both questions. The café is an illustration. The first question asks you to construct a spatial scene, a mental layout of objects. The second asks for social inference, reasoning about another person's thoughts from what they do.

DN-A and DN-B mean Default Network A and B. Precision mapping means collecting enough scans to draw a map for one person. Averaging across people can blur boundaries that fall in slightly different places. The repeated scans revealed the split. A separate study of ten people linked A to scene construction and B to social reasoning. These are preferences, not exclusive jobs.
-->

---

<header>Network interactions / Six connections</header>

# The DMN and its six partners

<NetworkLinks />
<footer style="font-size:13px;bottom:15px">Hover over a label or the brain to rotate. Cortical maps: Schaefer et al. 2018. Brainstem: Edlow et al. 2024.<br/>MRI: OASIS project. Labels provided by Neuromorphometrics, Inc. under academic subscription (CC BY-NC).</footer>

<!--
Start with the center. The default mode network, or DMN, spans several regions. The lines show relationships, not the routes of nerve fibers.

Hover over the brain for the DMN. Each cortical view highlights the matching regions in both hemispheres of the Schaefer atlas. An atlas is a reference map. This one divides the cortex into 100 areas and assigns them to seven networks. For sensory processing we show the visual and somatomotor systems, which cover vision, body sensation, movement and auditory areas. The dorsal attention system directs focus. The atlas groups salience with ventral attention, which helps redirect focus. The gold shows network membership rather than activity in an individual.

For deeper regions the outer brain becomes transparent. Arousal shows the thalamus and basal forebrain with a separate magnified view of 16 brainstem regions from one donor, including the ventral tegmental area. The hypothalamus is also involved but has no separate label in this atlas. The animal studies are illustrated with human anatomy.

Read the top row across. Sensory cortex processes sights, sounds and other input. Models suggest that some parts of the DMN receive these signals and send information back. The hippocampus helps form memories of events. Replay means a pattern of brain activity briefly returns after the experience that produced it.

In the middle row, the dorsal attention network helps us focus on the outside world. Its signal and the DMN signal often move in opposite directions, a relationship called anticorrelation. Arousal means wakefulness. Researchers traced connections between areas involved in wakefulness and the DMN.

The bottom row shows experiments in animals. The salience network helps flag what matters. Stimulating the anterior insula, a region inside a side fold, lowered DMN activity in rats. In the basal forebrain, near the base of the front of the brain, activating cells marked by the protein parvalbumin had the opposite effect in rodents. We do not yet know how closely these effects carry over to people.

Sources: Paquola et al. 2025, Higgins et al. 2021, Kucyi et al. 2020, Edlow et al. 2024, Menon et al. 2023 and Lozano-Montes et al. 2020.
-->

---

<header>05 / Memory in action</header>

# Back to the cards

<section>
<article><b>Discover the rule</b>Does this diamond go with the other red cards or with the other diamonds?</article>
<article><b>Apply the rule</b>Once you know color matters, the next red card has an obvious home.</article>
</section>
<aside>DMN activity and connectivity increased as people applied a rule they had learned.</aside>
<footer>Vatansever et al. 2017</footer>

<!--
The answer to the opening question is the second stage. The example uses color to illustrate a learned rule. People still had to look at the cards and make a choice. What changed was how much they could rely on memory.

Activity describes the signal in a region. Connectivity here describes how closely signals in different regions varied together. Stronger coordination with visual and memory areas went with faster correct responses. The authors called this memory-based autopilot. It means using a familiar rule without having to work it out again.
-->

---

<header>06 / Stories and memory · Outer view</header>

# A sound lasts less than a scene

<BrainMap view="outer" :regions="[[320,253,'Auditory cortex','Patterns change quickly as you hear individual sounds, like a cup clinking.'],[463,189,'Angular gyrus','Patterns can last across many sounds and sentences as the café scene unfolds.']]" />
<footer>Approximate locations · Baldassano et al. 2017 · Yeshurun et al. 2021</footer>

<!--
Main point: The sounds keep changing, but you still know you’re in the same café. The auditory cortex tracks each sound, like a cup clinking or someone speaking. The angular gyrus, part of the DMN, helps you follow the whole scene. Slide 9 is about what holds a scene together. Slide 10 is about how you know it’s over.

Point to 1. Auditory cortex processes sound. Part of it lies inside the fold above the temporal lobe. The dot shows its approximate location. At 2, the angular gyrus is a fold near the back of the brain that belongs to the default mode network. A timescale is how long a pattern tends to persist. The two regions illustrate different timescales, not a direct path between them.

Think of the café again. Cups clink, people talk, and you still know you are in the same scene. What changes if the film suddenly cuts to a train station?
-->

---

<header>06 / Stories and memory · Inner view</header>

# Where does one scene end?

<BrainMap view="inner" :regions="[[176,180,'Posterior medial cortex','A new activity pattern can mark the shift from the café to the station.'],[293,354,'Hippocampus · deep inside','Activity at that moment predicted which patterns would return as people retold the story.']]" />
<footer>Approximate locations · The hippocampus lies beneath the surface. · Baldassano et al. 2017</footer>

<!--
Main point: Your brain breaks a story into scenes. When a movie cuts from a café to a train station, part of the DMN changes its activity pattern. At that moment, activity in the hippocampus, a memory center, gives a clue about which scenes you’ll remember later.

We are looking at the same half of the brain from the inside. The forehead is now on the right. Posterior means toward the back and medial means toward the middle. At 1, parts of this inner surface show sustained patterns during a scene. At 2, imagine looking through the surface into the temporal lobe.

Event segmentation is how we divide continuous experience into meaningful episodes. The transition is an event boundary. The hippocampus is a deep brain structure important for forming memories of events. Recall means bringing something back to mind. When an earlier activity pattern appears again researchers call it reinstatement. The scan predicted that return, which does not establish cause.
-->

---

<header>07 / Network interactions · Attention</header>

# What if someone calls your name?

<BrainMap view="outer" :regions="[[186,245,'Anterior insula · inside a fold','Helps flag a sound that matters to you.'],[381,108,'Dorsal attention network','Helps you direct attention toward the person who called.'],[456,193,'Angular gyrus · DMN','Activity in the DMN often falls as attention shifts outward.']]" />
<footer>Representative sites in the left hemisphere · Menon &amp; Uddin 2010 · Kucyi et al. 2020</footer>

<!--
Imagine trying to follow the story when someone calls your name. Salience means something matters enough to draw attention. The anterior insula is the front part of a region hidden inside a side fold. It belongs to the salience network. The dot projects its position onto the surface. Stimulating the insula suppressed DMN activity in rats. That experiment does not establish a sequence of events in humans.

At 2, dorsal means toward the top of the brain. This part of the parietal lobe helps direct focus. At 3, look again at the angular gyrus. The DMN and attention network are often anticorrelated, meaning one signal tends to fall as the other rises. Each dot stands for one location within a wider network.
-->

---

<header>07 / Network interactions · Midline and depth</header>

# The DMN and wakefulness

<BrainMap view="inner" :regions="[[548,253,'Medial prefrontal cortex','A front part of the DMN involved in judgments about yourself.'],[211,204,'Posterior cingulate cortex','A rear part of the DMN whose activity often varies with the front region.'],[320,267,'Thalamus · deep inside','Part of a system that helps maintain wakefulness and has connections to the DMN.']]" />
<footer>Approximate locations · The thalamus lies beneath the surface. · Greicius et al. 2003 · Edlow et al. 2024</footer>

<!--
The first two dots show midline DMN regions. The medial prefrontal cortex, or mPFC, is near the forehead. The posterior cingulate cortex, or PCC, sits farther back. The third dot shows the approximate position of the thalamus, a deep relay structure. It is a partner of the DMN, not a patch of visible cortex.

Arousal here means wakefulness. Other parts of this system include the brainstem, which links the brain and spinal cord, and the basal forebrain, near the base of the front of the brain. Activating basal forebrain cells marked by a protein called parvalbumin increased DMN activity in rodents. Anatomical connections in humans tell us which areas are linked, but not which one drives a change in activity.
-->

---

<header>08 / Timing</header>

# Do the networks take turns?

<section>
<article><b>Blood oxygen · Seconds</b>Attention and DMN signals often move in opposite directions. How researchers process the scans affects the result.</article>
<article><b>Electrical signals · Milliseconds</b>Responses peaked first in the attention network, then in the salience network, and last in the DMN.</article>
</section>
<aside>Do both measurements capture the same process?</aside>
<footer>Fox et al. 2009 · Murphy &amp; Fox 2017 · Kucyi et al. 2020</footer>

<!--
Functional magnetic resonance imaging, or fMRI, follows changes in blood oxygen as an indirect measure of brain activity. Researchers sometimes subtract a signal shared across the brain. This step, global signal regression, can introduce or strengthen negative correlations. Some studies also find them without that step.

Intracranial EEG, or electroencephalography, records electrical activity through electrodes inside the skull. A millisecond is one thousandth of a second. In these faster recordings, a stronger opposite response after a short delay went with better sustained attention, the ability to keep focusing. The peak order by itself cannot tell us which network caused the next response.
-->

---

<header>09 / Testing cause and effect</header>

# What could you do with a brick?

<section>
<article><b>Originality fell</b>When researchers electrically stimulated DMN sites, people suggested less unusual uses for everyday objects.</article>
<article><b>Fluency held steady</b>Participants still came up with about as many ideas. The study also found no change in mind wandering.</article>
</section>
<aside>The experiment involved 13 people with epilepsy.</aside>
<footer>Bartoli et al. 2024</footer>

<!--
Give the audience a moment. A doorstop and a stamp for printing patterns are two possible answers. This is an alternate uses task. Fluency counts the answers, while originality rates how uncommon they are. Mind wandering means thoughts drifting away from the task at hand.

Epilepsy is a condition involving recurrent seizures. During clinical monitoring, implanted electrodes gave researchers a chance to record activity and apply brief electrical pulses. Changing activity and observing a change in answers gives stronger evidence for cause than a scan alone. This small study tested one aspect of creativity in a specific group.
-->

---

<header>10 / Clinical evidence</header>

# Depression studies disagree on direction

<div class="row"><b>2015</b><div>Across 556 patients and 518 comparison participants, researchers found stronger connectivity within the DMN.</div></div>
<div class="row"><b>2019</b><div>In a study of 848 patients and 794 comparison participants, connectivity was weaker, and only in recurrent depression.</div></div>
<aside>A group difference cannot diagnose an individual.</aside>
<footer>Kaiser et al. 2015 · Yan et al. 2019 · Xu et al. 2019 · Huang et al. 2020</footer>

<!--
The first study was a meta-analysis, a statistical combination of results from several studies. Comparison participants, also called controls, provide a reference group. Recurrent depression means someone has experienced more than one depressive episode. The second finding is a reason to ask about illness history before interpreting a group average.

Other conditions raise different questions. In anxiety, researchers found weaker coordination between systems for emotion, goal-directed control and the DMN. In unresponsive states, transitions between the DMN and attention network changed. These studies measured different relationships, so a single scale of more or less DMN activity would miss the distinction.
-->

---
class: night
---

<header>11 / Open question</header>

# What does memory bring to the task?

<div style="max-width:530px">A familiar rule can guide the next move while we are still looking at the cards.</div>
<div class="cards"><span>♣</span><span>♦</span></div>
<footer>Would the same parts of the DMN respond if you had to guess the dealer's intentions?</footer>

<!--
Return to the distinction between finding a rule and using it. Rest was how scientists first spotted the network. The card study shows why calling it a resting network misses something important. Memory can guide action while we pay attention to the world.

Leave the audience with an experiment. Keep the cards identical but ask people either to reconstruct the layout or to infer the dealer's intentions. Map each person's networks first. Would Default Network A and B respond differently? That is a prediction to test. We still need to learn when these neighbors work together and when they contribute separately.
-->
