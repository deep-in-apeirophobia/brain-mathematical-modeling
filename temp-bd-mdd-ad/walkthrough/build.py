"""Build walkthrough/index.html: the TEMP study walkthrough (BD, MDD, anxiety in one model).

Run from temp-bd-mdd-ad/simulations:  nix-shell --run "python ../walkthrough/build.py"
Part 1 (existing models) is written here. Parts 2 and 3 are read from parts/*.html when present.
"""

import sys
from pathlib import Path

sys.dont_write_bytecode = True  # do not leave caches in ../mdd or ../bpd

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
sys.path.insert(0, str(ROOT / "mdd" / "simulations"))
sys.path.insert(0, str(ROOT / "bpd" / "simulations"))

import wc_mdd  # noqa: E402
import model_b as mb  # noqa: E402

from svg import circuit, timescales, SEC  # noqa: E402
from part2 import part2 as make_part2  # noqa: E402
from part3 import part3 as make_part3  # noqa: E402

# ------------------------------------------------------------------ MDD circuit (all 36 projections from wc_mdd.EDGES)
MDD_NODES = {
    "dlPFC": ("dlPFC", 95, 75, "exec", "Dorsolateral PFC: cognitive control, top-down inhibition of ACC, mPFC, amygdala"),
    "AI": ("Ant. insula", 350, 40, "sal", "Anterior insula: interoception, salience network hub"),
    "mPFC": ("mPFC", 625, 80, "dmn", "Ventromedial/medial PFC: default mode; regulates amygdala via interneurons"),
    "ACC": ("sg/pgACC", 380, 190, "sal", "Subgenual and pregenual ACC (BA25/32): sustains negative affect"),
    "MDT": ("MD thalamus", 105, 330, "sub", "Mediodorsal thalamus: closes limbic-cortical loops"),
    "AMY": ("Amygdala", 330, 330, "sal", "Basolateral + central amygdala: tags salient input"),
    "HPC": ("Hippocampus", 625, 310, "dmn", "Anterior/ventral hippocampus: context and memory input"),
    "VS": ("Ventral striatum", 470, 440, "sub", "Nucleus accumbens: dopamine reward signal to motivation"),
}
MDD_EDGES = [(s, t, "exc" if onto == "E" else "inh", w, "onto interneurons" if onto == "I" else "")
             for s, t, onto, w in wc_mdd.EDGES]
MDD_GROUPS = [("exec", "Executive"), ("sal", "Salience and affective"), ("dmn", "Default mode and memory"),
              ("sub", "Thalamic relay and reward")]

# ------------------------------------------------------------------ BD Model B fast circuit (weights from model_b.inputs)
P = mb.BD
BD_NODES = {
    "AI": ("Ant. insula", 360, 45, "mod", "Anterior insula: salience gate; gain g_AI 1.0 -> 1.3 in BD"),
    "Amy": ("Amygdala", 95, 160, "emo", "Amygdala: emotion loop"),
    "HR": ("Hub: HR", 265, 160, "hub", "vlPFC/OFC regulatory pool: brakes the amygdala"),
    "HV": ("Hub: HV", 455, 160, "hub", "vlPFC/OFC valuation pool: loops with the ventral striatum"),
    "VS": ("Ventral striatum", 625, 160, "rew", "Ventral striatum: reward loop"),
    "SG": ("sgACC", 95, 290, "emo", "Subgenual ACC: brake on reward drive; excitability s from the slow layer"),
    "HI": ("Hub: HI", 360, 270, "hub", "Shared inhibitory pool of the hub: driven by HR, HV and sgACC"),
    "VTA": ("VTA", 625, 290, "rew", "VTA dopamine: sets gain lambda = 1 + kappa*VTA; input m from the slow layer"),
    "TH": ("Thalamus", 265, 385, "mod", "Thalamus: closes loops; volume -1.5% in BD"),
    "HIP": ("Hippocampus", 455, 385, "mod", "Hippocampus: with thalamus gates VTA drive; volume -2.3% in BD"),
    "s": ("slow s", 95, 420, "slow", "Slow layer: sgACC excitability s (days), bistable"),
    "m": ("slow m, a", 625, 420, "slow", "Slow layer: tonic reward drive m and adaptation a (days)"),
}
BD_EDGES = [
    ("AI", "Amy", "exc", 0.35, ""), ("SG", "Amy", "exc", P.w_SA, ""), ("HIP", "Amy", "exc", 0.15, ""),
    ("HR", "Amy", "inh", P.w_reg, "regulatory brake"),
    ("Amy", "HR", "exc", P.w_AH, ""), ("AI", "HR", "exc", 0.3, ""), ("TH", "HR", "exc", 0.3, ""),
    ("HIP", "HR", "exc", 0.15, ""), ("Amy", "HV", "exc", 0.1, ""),
    ("HI", "HR", "inh", P.w_inh, "shared inhibition"),
    ("VS", "HV", "exc", P.w_VH, "scaled by dopamine gain"), ("AI", "HV", "exc", 0.3, ""), ("TH", "HV", "exc", 0.3, ""),
    ("HI", "HV", "inh", P.w_inh, "shared inhibition"),
    ("HR", "HI", "exc", P.w_EI, ""), ("HV", "HI", "exc", P.w_EI, ""), ("SG", "HI", "exc", P.w_SI, ""),
    ("HV", "VS", "exc", 0.25, "scaled by dopamine gain"), ("HIP", "VS", "exc", 0.25, "scaled by dopamine gain"),
    ("AI", "VS", "exc", 0.15, ""), ("SG", "VS", "inh", P.w_SV, ""),
    ("Amy", "SG", "exc", 0.35, ""), ("HIP", "SG", "exc", 0.25, ""),
    ("Amy", "AI", "exc", 0.3, "times g_AI"), ("VS", "AI", "exc", 0.25, "times g_AI"),
    ("HR", "TH", "exc", 0.25, ""), ("HV", "TH", "exc", 0.25, ""),
    ("TH", "VTA", "exc", 0.5, "sqrt(HIP x TH): needs both"), ("HIP", "VTA", "exc", 0.5, "sqrt(HIP x TH): needs both"),
    ("SG", "VTA", "inh", P.w_SD, ""),
    ("VTA", "VS", "mod", 0, "dopamine gain lambda on the VS-hub loop"),
    ("s", "SG", "slow", 0.8, "slow excitability input"), ("m", "VTA", "slow", 1.0, "tonic reward drive"),
]
BD_GROUPS = [("emo", "Emotion loop"), ("hub", "vlPFC/OFC hub pools"), ("rew", "Reward loop"),
             ("mod", "Modulators"), ("slow", "Slow layer (days)")]

# ------------------------------------------------------------------ Anxiety / panic circuit (documented interactions)
AX_NODES = {
    "lPFC": ("Lateral PFC", 110, 45, "reg", "dlPFC/IFG: reappraisal and attentional control"),
    "vmPFC": ("vmPFC", 370, 40, "reg", "Safety and extinction signal; inhibits amygdala output"),
    "HPC": ("Hippocampus", 625, 55, "reg", "Ventral hippocampus: context"),
    "dACC": ("dACC/dmPFC", 215, 160, "eval", "Threat appraisal; 'aversive amplification' with amygdala"),
    "NTS": ("NTS", 55, 400, "det", "Nucleus of the solitary tract: visceral/chemosensory input"),
    "INS": ("Insula", 95, 280, "det", "Interoception; predicted body states and uncertainty"),
    "AMY": ("Amygdala", 375, 265, "eval", "BLA + CeA (lumped in Model 2): threat valuation"),
    "BNST": ("BNST", 560, 175, "eval", "Bed nucleus of the stria terminalis: sustained anxiety hub"),
    "HYP": ("Hypothalamus", 640, 290, "eff", "PVN (HPA axis) and DMH/perifornical (orexin) output"),
    "PAG": ("PAG", 640, 410, "eff", "Periaqueductal gray: imminent-threat defence, panic"),
    "LC": ("Locus coeruleus", 400, 395, "eff", "Noradrenaline: arousal, vigilance"),
    "RAP": ("Dorsal raphe", 500, 340, "eff", "Serotonin: brake on PAG; drives BNST CRF cells"),
    "BODY": ("Body arousal B", 210, 440, "body", "Bodily arousal; feeds back to NTS (CO2, heart, breathing)"),
}
AX_EDGES = [
    ("lPFC", "vmPFC", "exc", 0.6, "reappraisal route"), ("vmPFC", "AMY", "inh", 1.0, "safety/extinction"),
    ("HPC", "vmPFC", "exc", 0.6, "context"), ("vmPFC", "HPC", "exc", 0.4, ""),
    ("dACC", "AMY", "exc", 0.6, "aversive amplification"), ("AMY", "dACC", "exc", 0.6, ""),
    ("INS", "dACC", "exc", 0.6, "salience"), ("dACC", "INS", "exc", 0.4, ""),
    ("INS", "AMY", "exc", 0.7, "x1.3 in PD"), ("INS", "BNST", "exc", 0.5, "uncertainty"),
    ("AMY", "HPC", "exc", 0.4, "BLA to ventral hippocampus"), ("AMY", "BNST", "exc", 0.7, "CeA CRF: fear to sustained anxiety"),
    ("LC", "AMY", "exc", 0.5, "noradrenaline on beta receptors"), ("RAP", "BNST", "exc", 0.4, "5-HT2C on CRF cells"),
    ("BNST", "HYP", "exc", 0.7, "to PVN: HPA axis"), ("AMY", "HYP", "exc", 0.5, ""), ("AMY", "PAG", "exc", 0.6, ""),
    ("AMY", "LC", "exc", 0.5, ""), ("RAP", "PAG", "inh", 0.8, "serotonin brake, x0.6 in PD"),
    ("NTS", "INS", "exc", 0.8, "x1.35 in PD"), ("NTS", "LC", "exc", 0.4, ""),
    ("HYP", "BODY", "exc", 0.6, ""), ("PAG", "BODY", "exc", 0.6, ""), ("LC", "BODY", "exc", 0.6, ""),
    ("BODY", "NTS", "exc", 0.8, "interoceptive feedback closes the panic loop"),
    ("HYP", "HPC", "mod", 0, "cortisol: chronic stress shrinks HPC/PFC dendrites, grows BLA dendrites"),
]
AX_GROUPS = [("reg", "Regulators"), ("det", "Detectors"), ("eval", "Evaluators"), ("eff", "Effectors"),
             ("body", "Body")]

MOD_LEGEND = ('<span><svg width="30" height="10"><line x1="0" y1="5" x2="24" y2="5" class="e-mod" '
              'stroke-width="1.8" marker-end="url(#ahm)"/></svg>{}</span>')

# ------------------------------------------------------------------ time scales
TS_ROWS = [
    ("Existing models", None, None, None, None),
    ("MDD Wilson–Cowan network", 0.5 * SEC["ms"], 300, "model", "τ 10–20 ms; negative state lasts seconds"),
    ("BD Model B: fast circuit", 2 * SEC["ms"], 8 * SEC["min"], "model", "τ 20 ms; 8-min simulated scans"),
    ("BD Model B: slow layer", 3 * SEC["d"], 2 * SEC["yr"], "model", "τ 3–15 d; 2-year courses"),
    ("Panic Model 1: attack", 1 * SEC["min"], 30 * SEC["min"], "model", "attacks ~10 min"),
    ("Panic Model 1: schemas", 1 * SEC["d"], 7 * SEC["wk"], "model", "daily updates, 7-week trials"),
    ("Panic Model 2: circuit", 1, 1 * SEC["h"], "model", "attacks ~70 s; 60-min sessions"),
    ("HPA–GR teaching model", 1 * SEC["h"], 240 * SEC["d"], "model", "hours; 240-day course"),
    ("What the targets need (DSM-5 minimum durations)", None, None, None, None),
    ("Manic episode", 1 * SEC["wk"], 3 * SEC["mo"], "target", "≥ 1 week"),
    ("Major depressive episode", 2 * SEC["wk"], 6 * SEC["mo"], "target", "≥ 2 weeks"),
    ("Generalised anxiety disorder", 6 * SEC["mo"], 5 * SEC["yr"], "target", "≥ 6 months"),
    ("Stress → anxiety → MDD course", 6 * SEC["mo"], 20 * SEC["yr"], "target", "months to decades"),
]


def table(head, rows, cls=""):
    h = "".join(f"<th>{c}</th>" for c in head)
    b = "".join("<tr>" + "".join(f"<td>{c}</td>" for c in r) + "</tr>" for r in rows)
    return f'<div class="tw"><table class="{cls}"><thead><tr>{h}</tr></thead><tbody>{b}</tbody></table></div>'


Y, N_ = '<span class="yes">●</span>', '<span class="no">–</span>'

REGION_ROWS = [
    ("Amygdala", "AMY", "Amy", "Amygdala (BLA+CeA)", "Threat and negative valuation; over-reactive in all three"),
    ("Anterior insula", "AI", "AI", "Insula (+ NTS input)", "Salience and interoception; gain raised in BD and panic"),
    ("Subgenual / pregenual ACC", "ACC", "SG", N_, "Sustains negative affect; brakes reward drive"),
    ("Dorsal ACC / dmPFC", N_ + " (folded into AI)", N_, "dACC", "Threat appraisal, catastrophic interpretation"),
    ("Medial / ventromedial PFC", "mPFC", N_, "vmPFC", "Brakes the amygdala (safety, extinction, reappraisal)"),
    ("Lateral PFC", "dlPFC", "vlPFC/OFC hub (3 pools)", "Lateral PFC", "Top-down control; regulation capacity"),
    ("Hippocampus", "HPC", "HIP", "Hippocampus", "Context; volume loss; cortisol target"),
    ("Thalamus", "MDT", "TH", N_, "Closes cortico-limbic loops"),
    ("Ventral striatum", "VS", "VS", N_, "Reward response; blunted in MDD, raised in mania"),
    ("VTA (dopamine)", "gain g<sub>DA</sub> only", "VTA", N_, "Reward drive; slow mood variable m acts here"),
    ("BNST", N_, N_, "BNST", "Sustained (anticipatory) anxiety"),
    ("Hypothalamus / PVN", N_, N_, "Hypothalamus", "HPA axis and sympathetic output"),
    ("PAG, locus coeruleus, raphe, NTS", N_, N_, "all four", "Panic effectors, arousal, serotonin brake, body input"),
]

STYLE = (HERE / "style.css").read_text()


def build():
    mdd_svg = circuit(MDD_NODES, MDD_EDGES, 720, 470, MDD_GROUPS, "MDD Wilson–Cowan circuit")
    bd_svg = circuit(BD_NODES, BD_EDGES, 720, 450, BD_GROUPS, "BD Model B fast circuit",
                     legend_extra=[MOD_LEGEND.format("dopamine gain / slow input")])
    ax_svg = circuit(AX_NODES, AX_EDGES, 720, 470, AX_GROUPS, "Anxiety and panic circuit",
                     legend_extra=[MOD_LEGEND.format("slow hormonal effect")])
    ts_svg = timescales(TS_ROWS)

    changes = [
        ("Amygdala excitability", "self-excitation c<sub>EE</sub> +4, tonic drive P −0.45"),
        ("ACC excitability", "c<sub>EE</sub> +4, P −0.45"),
        ("Insula salience", "P +0.15; insula→amygdala and insula→ACC ×1.3"),
        ("dlPFC hypoactivity", "P −0.25"),
        ("Weak top-down control", "dlPFC⊣ACC ×0.5, dlPFC⊣mPFC ×0.6, dlPFC⊣amygdala ×0.5, dlPFC→HPC ×0.5"),
        ("Weak ventromedial regulation", "mPFC⊣amygdala ×0.5"),
        ("ACC–default mode coupling", "ACC↔mPFC ×1.5"),
        ("Hippocampal output", "all HPC outputs ×0.7"),
        ("Reward blunting", "VS drive −0.2, dopamine gain ×0.5"),
        ("Thalamic loop", "MDT→amygdala ×1.3, ACC→MDT ×1.3"),
    ]
    bd_changes = [
        ("Baseline dopamine drive b<sub>VTA</sub>", "0.10", "0.16", "Fast circuit"),
        ("Insula gain g<sub>AI</sub>", "1.0", "1.3", "Fast circuit"),
        ("Hippocampal volume v<sub>H</sub>", "1.0", "0.977", "Fast circuit"),
        ("Thalamic volume v<sub>T</sub>", "1.0", "0.985", "Fast circuit"),
        ("Reward-loop gain g", "0.5", "1.6", "Slow layer (the only change that causes cycling)"),
    ]
    blocks = [
        ("Cingulo-frontal attractor (Ramirez-Mahaluf 2017)", "vACC vs dlPFC with slow glutamate clearance k",
         "Bistable for k &lt; 0.16; state-resetting vs parameter-changing treatments", "Depression as a trapped state"),
        ("Symptom network (Cramer 2016)", "Nine binary symptoms, Glauber dynamics",
         "Onset at stress 0.95, recovery only at −0.11; all 60 runs stay ill after the stress pulse",
         "Hysteresis: illness outlasts the stressor"),
        ("Fold tipping point + kindling", "Fold normal form; FitzHugh–Nagumo unit whose threshold drops per episode",
         "Episodes become more frequent and spontaneous (6 of 17 vs 1 of 12)", "Sensitisation over a lifetime course"),
        ("HPA axis with GR feedback (Holsboer 2000; Gupta 2007)", "CRH, ACTH, cortisol, GR level; cortisol degrades GR",
         "2× stress for 42 d (2.5× for 21 d) locks a 3.4× cortisol state that outlasts the stress; ≤ 1.75× never",
         "<b>A stress dose × duration threshold with memory: the missing input stage</b>"),
        ("Reward learning (Huys 2013)", "Q-learning on the probabilistic reward task",
         "Low reward sensitivity, not learning rate, caps response bias at 0.09", "Anhedonia as a parameter"),
        ("Linear OU network (Gilson 2016)", "14-region linear stochastic model, exact FC",
         "Weak dlPFC⊣sgACC raises sgACC–PCC FC 0.08 → 0.36", "Connectivity read-out"),
    ]
    gaps = [
        ("1. Chronic stress → anxiety disorder",
         "HPA–GR model gives a stress dose × duration threshold with memory. The anxiety circuit names the routes "
         "(CeA→BNST, BNST→PVN, cortisol ⊣ hippocampus/PFC, BLA growth). The MDD network contains amygdala, insula, "
         "PFC and hippocampus.",
         "No model feeds stress or cortisol into circuit parameters. No model has a BNST-held anxious state that "
         "outlasts the stressor. Nothing runs for months."),
        ("2. Anxiety disorder → MDD",
         "The MDD network has a bistable negative-affect state. Model B has a bistable sgACC variable s with a stress "
         "input, and its depressed state suppresses VTA, VS and the hub.",
         "Anxiety and depression are not separate states of one model. There is no route from a sustained threat state "
         "to sgACC excitability or reward loss (candidates: cortisol, avoidance → fewer rewards, sensitisation). "
         "The time scale is years."),
        ("3. Depressive and manic periods in BD",
         "Model B produces mania followed by sgACC-held depression from one gain change, with a Hopf bifurcation at "
         "g = 1.47.",
         "Episodes are too short (11 and 26 d) and too frequent (12 per year). Depressed:manic days are 35:22, against "
         "more than 3:1 in BD-I (Judd 2002). Stress enters only as a constant."),
        ("Panic (optional)",
         "Panic Model 1 (Robinaugh 2024) and Model 2 (12 regions with a body loop) are specified in the anxiety report.",
         "No code on disk. Neither model is coupled to the slow anxiety or mood variables."),
    ]

    part2 = make_part2(table)
    part3 = make_part3(table)

    html = f"""<!doctype html>
<html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>TEMP study: stress, anxiety, MDD and BD in one model</title>
<style>{STYLE}</style></head>
<body><main>
<header>
<p class="kicker">TEMP study · BD, MDD, anxiety disorder</p>
<h1>Can one model cover stress, anxiety, MDD and BD?</h1>
<p class="byline">Atrin Hojjat · working notes · 24 November 2026</p>
<p class="lead">A joint model is quick to build but hard to make right. The three existing models overlap in eight
brain regions, yet none remembers stress, and their time scales stop at seconds or, for BD, at a mood cycle that is too
fast. Two independent proposals agreed on a slow layer of threat sensitisation, regulatory reserve, cortisol and reward
regulation. Built as Model U1 and frozen from non-target data, it failed all three targets: anxiety ended with the stress,
depression came before anxiety within days, and the bipolar pole produced mania only. The failures point to three
missing mechanisms (Part 3.4). Part 1 shows how the current models are built, Part 2 how they could be joined, and Part
3 the tests.</p>
<nav><a href="#process">Process</a><a href="#mdd">MDD model</a><a href="#bd">BD model</a><a href="#anx">Anxiety
models</a><a href="#blocks">Other blocks</a><a href="#regions">Regions</a><a href="#time">Time scales</a><a
href="#gaps">Gaps</a><a href="#part2">Part 2</a><a href="#part3">Part 3</a></nav>
</header>

<section id="process">
<h2>1 · How the study was run</h2>
<ol class="steps">
<li><b>Sources.</b> Five claude.ai documents were exported to <code>notes/sources/</code>: the anxiety and panic
report, the BD hub-reallocation design document, the BD research report, the MDD Wilson–Cowan design document and the
MDD research report. Two artifact links (<code>QVxACDRcaaKRqbCakDyCLR</code>, <code>6zaUziiVdP7KVaTzp1d8nQ</code>) and
the shared conversation returned no readable content in this session.</li>
<li><b>Code.</b> The two runnable models were read in full: <code>mdd/simulations/wc_mdd.py</code> and
<code>bpd/simulations/model_b.py</code>. The anxiety and panic models exist only as descriptions in their report; their
code is not on disk.</li>
<li><b>Inventory.</b> A fact-only summary of every model (<code>notes/model-inventory.md</code>) became the common
brief for all later steps.</li>
<li><b>Parallel tracks.</b> Four agents started from that brief: two independent design proposals (GPT-6.1 Sol and
Claude Fable 5.1; neither saw the other's ideas or this page's), a search for quantitative benchmarks (Claude Opus),
and stress tests of the two existing models (Claude Opus).</li>
<li><b>Prototype.</b> The two proposals were merged into Model U1 (<code>proposals/synthesis.md</code>). A fifth agent
(Claude Opus) built it, froze its parameters from non-target data, pre-registered its success criteria, and tested it
before opening the benchmarks (Part 3).</li>
</ol>
</section>

<section id="mdd">
<h2>2 · The MDD model: an eight-region Wilson–Cowan network</h2>
<p>Each region is a pair of excitatory (E) and inhibitory (I) populations. A long-range projection either excites the
target's E cells (weight w) or drives its I cells (weight v); top-down control is built from the second kind. With
time constants of 10 and 20 ms, the model runs over seconds.</p>
<div class="eq">τ<sub>E</sub> dE<sub>X</sub>/dt = −E<sub>X</sub> + (1 − E<sub>X</sub>) S<sub>E</sub>(h<sup>E</sup><sub>X</sub>) + σξ<sub>X</sub>(t)
&nbsp;&nbsp;&nbsp; τ<sub>I</sub> dI<sub>X</sub>/dt = −I<sub>X</sub> + (1 − I<sub>X</sub>) S<sub>I</sub>(h<sup>I</sup><sub>X</sub>)<br>
h<sup>E</sup><sub>X</sub> = c<sup>X</sup><sub>EE</sub>E<sub>X</sub> − c<sub>EI</sub>I<sub>X</sub> + P<sub>X</sub> + G Σ<sub>Y</sub> w<sub>Y→X</sub>E<sub>Y</sub> + u<sub>X</sub>(t)
&nbsp;&nbsp;&nbsp; h<sup>I</sup><sub>X</sub> = c<sub>IE</sub>E<sub>X</sub> − c<sub>II</sub>I<sub>X</sub> + G Σ<sub>Y</sub> v<sub>Y→X</sub>E<sub>Y</sub></div>
<figure>{mdd_svg}<figcaption>All 36 projections of <code>wc_mdd.EDGES</code>; line width follows the healthy weight.
Blue tees are projections onto the target's interneurons (net inhibition). Hover a region or a line for details.
</figcaption></figure>
{table(["Region", "What the node stands for", "Main MDD finding it must reproduce"], [
        ("sg/pgACC", "Subgenual and pregenual ACC (BA25/32)", "Over-active; over-coupled to the default mode network"),
        ("Amygdala", "Basolateral and central amygdala", "Over-reacts to negative stimuli and stays active longer"),
        ("Anterior insula", "Salience network hub", "Over-responds to negative input"),
        ("dlPFC", "Central executive, left-weighted", "Under-active; frontoparietal network under-connected"),
        ("mPFC", "Default mode network", "Fails to regulate the amygdala during reappraisal"),
        ("Hippocampus", "Anterior/ventral", "Smaller volume; weaker prefrontal pathway"),
        ("MD thalamus", "Thalamic relay", "Larger contribution to the sgACC–default mode network"),
        ("Ventral striatum", "Nucleus accumbens", "Blunted response to reward")])}
<h3>How MDD enters</h3>
<p>MDD is ten parameter changes, each tied to a published finding, applied together at a scale λ from 0 (healthy) to
1 (MDD). Each can be switched off alone.</p>
{table(["Change", "Parameters at λ = 1"], changes)}
<h3>What it does</h3>
<ul>
<li>Past λ = 0.74 the ACC–amygdala–insula–mPFC loop gains a second stable state.</li>
<li>A 0.5 s amygdala input then leaves that loop active in 98% of noisy trials; the healthy network recovers in all of them.</li>
<li>Removing amygdala or ACC excitability alone leaves 74% and 73% persistence; removing both leaves 0%. No change
alone exceeds 10%.</li>
<li>Reward blunting is a separate axis: the ventral striatum response falls by 73% wherever that change is present.</li>
<li>Treatments split into state resets (ketamine-, DBS-, TMS-like) and parameter changes (SSRI-, CBT-like).</li>
</ul>
<p class="limit"><b>Limits for this study.</b> The negative state lasts seconds, so the model has no episodes of
weeks. It has no stress input and no HPA axis. Its resting connectivity is healthy unless an episode occurs during
the scan.</p>
</section>

<section id="bd">
<h2>3 · The BD model: Model B, a slow–fast hub-reallocation circuit</h2>
<p>A fast circuit of ten rate populations (τ<sub>r</sub> = 20 ms) sits under a slow layer of three variables that
move over days. The vlPFC/OFC hub is split into a regulatory pool (HR) that brakes the amygdala, a valuation pool (HV)
that loops with the ventral striatum, and one inhibitory pool (HI) that both drive. Because HR and HV share HI, rising
reward drive takes hub capacity away from emotion regulation without any allocation rule.</p>
<figure>{bd_svg}<figcaption>Weights from <code>model_b.inputs</code> with BD parameters. The VTA sets a dopamine gain
λ = 1 + κ·VTA on the VS–hub loop; VTA drive needs hippocampus and thalamus together (square root of their product).
</figcaption></figure>
<div class="eq">Fast: τ<sub>r</sub> dr<sub>k</sub>/dt = −r<sub>k</sub> + F(I<sub>k</sub>), F(x) = 1/(1 + e<sup>−4(x−0.5)</sup>)<br>
Slow: τ<sub>m</sub> dm/dt = −m + g(VTA*(m, s) − VTA<sub>0</sub>) − a + ξ &nbsp;&nbsp;(reward drive, τ<sub>m</sub> = 3 d)<br>
&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;τ<sub>a</sub> da/dt = k<sub>a</sub>m − a &nbsp;&nbsp;(adaptation, τ<sub>a</sub> = 15 d)<br>
&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;τ<sub>s</sub> ds/dt = σ(w<sub>s</sub>s − θ<sub>s</sub> − w<sub>ms</sub>m + stress) − s &nbsp;&nbsp;(sgACC excitability, bistable, τ<sub>s</sub> = 4 d)<br>
&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;ξ: Ornstein–Uhlenbeck life events (τ = 10 d, σ = 0.12)</div>
<p>A day is depressed when s &gt; 0.5, manic when s ≤ 0.5 and m &gt; 0.35, and euthymic otherwise.</p>
<h3>How BD enters</h3>
{table(["Parameter", "Healthy", "BD", "Acts on"], bd_changes)}
<h3>What it does</h3>
<ul>
<li>Above a reward-loop gain of g = 1.47 the euthymic point loses stability (Hopf bifurcation) and mood oscillates.</li>
<li>Cycle: drive runs up into mania; adaptation pulls it below baseline; sgACC switches on and suppresses VTA, VS and
the hub, which deepens depression; adaptation unwinds and the cycle restarts.</li>
<li>Reference two-year course: 22% manic and 35% depressed days, 12 episodes per year, mean manic episode 11 days and
depressive episode 26 days; 69% of manic episodes are followed by depression.</li>
<li>Raising the constant <code>stress</code> input shifts the course to 6% manic and 77% depressed days with depressive
episodes of 114 days.</li>
</ul>
<p class="limit"><b>Limits for this study.</b> Episodes are shorter and more frequent than in most patients, and the
depressed:manic ratio is too small. Euthymic days sit below baseline. The model misses the reduced vlPFC response to
faces and the reduced sgACC activity seen with PET.</p>
</section>

<section id="anx">
<h2>4 · The anxiety and panic models</h2>
<p>The anxiety and panic report (21 November 2026) builds four linked models. Their code is not on disk, so this
section reports the document.</p>
<h3>Model 1: panic as a bistable switch (port of Robinaugh et al., 2024)</h3>
<div class="eq">dA/dt = r<sub>A</sub>[(sT + N − H) − A] &nbsp;&nbsp; dT/dt = r<sub>T</sub>[σ(k<sub>T</sub>(S)(A − s<sub>E</sub>E − h<sub>T</sub>(S))) − T]<br>
dH/dt = r<sub>H</sub>[σ(k<sub>H</sub>(A − h<sub>H</sub>)) − 0.5H] &nbsp;&nbsp; dE/dt = r<sub>E</sub>[σ(k<sub>E</sub>(T − X − h<sub>E</sub>)) − E]</div>
<p>Arousal A, perceived threat T, homeostatic feedback H and escape E move over minutes. The arousal schema S, escape
schema X and avoidance V update once a day. A panic attractor exists only for S above about 0.21. Escape during an
attack raises S, which escalates attacks from 2.3 to 15.5 per week over seven weeks; CBT lowers S from 0.80 to
0.15.</p>
<h3>Model 2: a twelve-region circuit with a body loop</h3>
<p>Twelve firing-rate regions with slow adaptation are coupled by 47 signed edges, and a bodily-arousal variable B feeds
back to the NTS. Panic disorder is five moderate changes: interoceptive gain (NTS→insula ×1.35, insula gain ×1.15),
insula→amygdala ×1.3, CO<sub>2</sub> sensitivity ×1.5, vmPFC⊣amygdala ×0.6 and raphe⊣PAG ×0.6. The model predicts a
CO<sub>2</sub> ED50 of 0.16 in panic disorder against 0.50 in health, and insula–amygdala resting connectivity of 0.29
against 0.07.</p>
<figure>{ax_svg}<figcaption>Drawn from the interactions listed in the report (its 14-row anxiety table and the panic
loop of its section 2). The 47 weighted edges of Model 2 are only in a figure of the report, so line widths here are
schematic.</figcaption></figure>
<p><b>Anxiety without panic</b> uses the same parts in a slower mode: the BNST rather than the PAG is the hub, and the
core problem is weak braking rather than runaway gain. Three listed interactions matter most for this study: CeA→BNST
(CRF turns brief fear into sustained anxiety), BNST→PVN (HPA activation), and cortisol acting back on the brain, where
chronic stress shrinks hippocampal and prefrontal dendrites and grows basolateral amygdala dendrites (Vyas et al.,
2002).</p>
<p class="limit"><b>Limits for this study.</b> Models 1 and 2 are not joined; Model 2 is unfitted and has no thalamus;
neither has a variable that persists for months.</p>
</section>

<section id="blocks">
<h2>5 · Other building blocks: the MDD report's teaching models</h2>
<p>The MDD research report implements six small published mechanisms. They have no code on disk but are fully
specified, and one of them supplies the stage the circuit models lack.</p>
{table(["Model", "Mechanism", "Result in the report", "Use for this study"], blocks)}
</section>

<section id="regions">
<h2>6 · Brain regions across the models</h2>
<p>Eight regions appear in at least two models, counting dlPFC and vlPFC/OFC together as lateral PFC. The anxiety
model adds the extended amygdala and brainstem; the BD model adds an explicit VTA and splits the lateral prefrontal
hub into pools.</p>
{table(["Region", "MDD network", "BD Model B", "Anxiety Model 2", "Recurring role"],
           [(r[0], r[1], r[2], r[3], r[4]) for r in REGION_ROWS], cls="regions")}
</section>

<section id="time">
<h2>7 · Time scales</h2>
<p>The circuit models run over seconds to an hour; only the BD slow layer and the HPA model reach months. The three
targets play out over months to decades.</p>
<figure>{ts_svg}<figcaption>Log time axis. Bars span the time constants and simulated durations of each model (filled)
and, for each target, the DSM-5 minimum duration (diamond) with no fixed upper limit (dashed). Hover a bar for
details.
</figcaption></figure>
</section>

<section id="gaps">
<h2>8 · What each target needs and what is missing</h2>
{table(["Target", "What already exists", "What is missing"], gaps, cls="gaps")}
</section>

{part2}
{part3}

<footer><p>Sources: the five claude.ai documents in <code>notes/sources/</code>; model code in <code>../mdd/simulations</code>
and <code>../bpd/simulations</code>. Built by <code>walkthrough/build.py</code>.</p></footer>
</main></body></html>
"""
    (HERE / "index.html").write_text(html)
    print("wrote", HERE / "index.html", len(html), "bytes")


if __name__ == "__main__":
    build()
