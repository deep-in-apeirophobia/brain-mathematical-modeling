"""Part 2 of the walkthrough: ways to model the disorders together (proposals and the chosen prototype)."""

from svg import circuit

U1_NODES = {
    "u": ("Adversity u", 90, 40, "inp", "External stress: daily hassles plus chronic stress epochs (input)"),
    "E": ("Safe experiences", 370, 40, "inp", "Opportunities that disconfirm threat (extinction input)"),
    "R": ("Reward R", 640, 40, "inp", "Available rewards (input)"),
    "q": ("Sensitisation q", 240, 140, "slw", "Threat sensitisation: amygdala-to-BNST efficacy; builds under threat "
                                               "and stress, decays with safe experience (weeks)"),
    "v": ("Avoidance v", 460, 140, "slw", "Threat-driven avoidance: cuts rewards and safe experiences reached"),
    "N": ("Threat N", 90, 265, "fst", "Amygdala + BNST threat output (fast)"),
    "P": ("Regulation P", 300, 290, "fst", "vmPFC / lateral PFC / hippocampus regulation (fast)"),
    "S": ("sgACC S", 470, 275, "fst", "sgACC/DMN negative-affect population with a fold (fast)"),
    "V": ("Striatum V", 640, 160, "fst", "Ventral striatum reward response (fast)"),
    "D": ("VTA D", 640, 290, "fst", "VTA dopamine (fast)"),
    "F": ("Cortisol F", 90, 410, "slw", "HPA axis, daily mean cortisol; stable negative feedback by default"),
    "p": ("Reserve p", 300, 420, "slw", "Regulatory reserve: prefrontal-hippocampal efficacy; eroded by cortisol "
                                        "(weeks to months)"),
    "m": ("Reward drive m", 500, 420, "slw", "Tonic reward drive (Model B), days"),
    "a": ("Adaptation a", 660, 420, "slw", "Delayed adaptation of reward drive (Model B), weeks"),
}
U1_EDGES = [
    ("u", "N", "exc", 0.6, "acute threat"), ("u", "q", "slow", 0, "stress sensitises"),
    ("q", "N", "slow", 0, "amplifies threat recurrence"),
    ("N", "q", "slow", 0, "threat sensitises"), ("N", "v", "slow", 0, "threat drives avoidance"),
    ("v", "E", "inh", 0.8, "fewer safe experiences"), ("v", "R", "inh", 0.8, "fewer rewards reached"),
    ("E", "q", "inh", 0.6, "extinction"),
    ("R", "V", "exc", 0.8, "reward input"),
    ("N", "F", "slow", 0, "threat drives the HPA axis"), ("u", "F", "slow", 0, "stress drives the HPA axis"),
    ("F", "p", "inh", 0.8, "cortisol erodes reserve"), ("p", "P", "slow", 0, "scales regulation"),
    ("P", "N", "inh", 0.9, "top-down brake"), ("P", "S", "inh", 0.9, "top-down brake"),
    ("N", "P", "inh", 0.5, "threat impairs prefrontal control"), ("N", "S", "exc", 0.6, "amygdala drives sgACC"),
    ("S", "V", "inh", 0.6, ""), ("S", "D", "inh", 0.6, ""),
    ("V", "D", "exc", 0.6, ""), ("D", "V", "mod", 0, "dopamine gain"),
    ("D", "m", "slow", 0, "reward feedback, gain g"), ("m", "D", "slow", 0, "tonic drive"),
    ("m", "a", "slow", 0, "adaptation builds"), ("a", "m", "inh", 0.8, "adaptation pulls drive down"),
]
U1_GROUPS = [("inp", "Inputs"), ("slw", "Slow layer (days to months)"), ("fst", "Fast circuit (seconds; read at its "
                                                                              "tracked fixed point)")]
MOD = ('<span><svg width="30" height="10"><line x1="0" y1="5" x2="24" y2="5" class="e-mod" stroke-width="1.8"/>'
       '</svg>slow coupling / dopamine gain</span>')


def part2(table):
    u1 = circuit(U1_NODES, U1_EDGES, 740, 470, U1_GROUPS, "Model U1", legend_extra=[MOD])
    agree = [
        ("Merge the circuits into one network?", "No", "No",
         "All circuits run over seconds; a merge adds parameters but no variable that lives for months."),
        ("Where the dynamics live", "Slow plasticity, HPA and reward layer; 6-population circuit",
         "Slow physiology and structure layer; 12-region circuit used only as a tabulated readout",
         "Slow layer, circuit as readout"),
        ("What carries stress memory", "Threat sensitisation q; regulatory efficacy p",
         "BLA excitability b; prefrontal–hippocampal reserve h", "Same two variables under different names"),
        ("HPA axis", "Stable feedback; no endocrine bistability assumed",
         "MDD report Model 4: cortisol degrades GR, bistable", "Differ"),
        ("Depressive switch", "Fold in a fast sgACC/DMN circuit released by lost regulation",
         "Model B's slow bistable sgACC variable s with stress inputs", "Differ"),
        ("Behaviour", "Avoidance cuts rewards and safe experiences", "Not included", "Differ"),
        ("BD cycling", "Model B's m–a controller; hub reallocation omitted",
         "Model B unchanged, hub kept", "Same controller"),
        ("Panic", "+3 states, 1–2 person-weeks", "+4 nodes and a schema, 2–3 person-weeks", "Defer"),
        ("Prototype / validated model", "1 wk / 40–100 person-weeks", "1–4 wk / 6–12 person-months",
         "Weeks / a year or more"),
    ]
    choices = [
        ("HPA axis", "Stable by default; the GR-loss loop is an ablation",
         "Gupta et al. (2007) found a second state with high receptor and <i>low</i> cortisol, so the high-cortisol "
         "lock-in the MDD report cites to them is a different mechanism and should not be built in."),
        ("Depressive switch", "Fast sgACC population with a fold, held by lost regulation; Model B's slow s as an "
                              "ablation", "One mechanism serves unipolar and bipolar depression."),
        ("Avoidance", "Included", "Gives anxiety a maintenance loop and gives anxiety → MDD a behavioural route that "
                                  "can be tested by counterfactual."),
        ("Hub reallocation", "Omitted", "Cycling must not depend on an unestablished anatomical assumption."),
    ]
    difficulty = [
        ("Easy (days)", "Writing the equations; linking circuit regions that the models already share; adding the "
                        "two plasticity variables as gains; wiring threat output into the HPA axis."),
        ("Hard (weeks)", "Finding a parameter range in which healthy and anxious states both exist and are stable; "
                         "keeping anxiety and depression distinguishable; keeping Model B's cycling once the sgACC "
                         "switch receives stress inputs; tracking the right branch of a multistable fast circuit."),
        ("Possibly infeasible without new data", "Quantitative onset ages, lags and episode durations from "
                                                 "unfitted parameters; human time constants of amygdala and prefrontal "
                                                 "remodelling (only rodent data exist); the physiological identity "
                                                 "of the BD adaptation variable."),
    ]
    return f"""
<section id="part2">
<h2>Part 2 · Ways to model the disorders together</h2>
<p class="lead">Both independent proposals reject a merged circuit and put the explanatory dynamics into a slow layer of
plasticity, hormones and reward regulation. They converge on the same two stress-memory variables, which makes this the
recommended architecture. A prototype of it (Model U1) was built and tested in Part 3, where it failed all three
targets.</p>

<h3>2.1 Three ways to join the models</h3>
<div class="cards">
<div class="card"><h4>A · Merge the circuits</h4>One network of about 30 regions with the union of all edges.
<p class="verdict">Rejected by both proposals.</p>The merged network still forgets everything within seconds, so it
cannot hold anxiety for months or produce episodes of weeks.</div>
<div class="card"><h4>B · Slow physiology, circuit as readout (Fable)</h4>Eight slow variables: cortisol and receptor
level (from the MDD report's HPA model), reward drive, adaptation and the sgACC switch (from Model B), plus amygdala
excitability and prefrontal–hippocampal reserve. A 12-region circuit supplies three readouts and is never
co-simulated. File: <code>proposals/fable-proposal.md</code></div>
<div class="card"><h4>C · Reduced circuit with plasticity and avoidance (Sol)</h4>Eighteen states: an effective
circuit, a stable HPA axis, threat sensitisation, regulatory efficacy and Model B's reward controller, plus
threat-driven avoidance that cuts both rewards and safe experiences. Includes a parameter-provenance ledger and
mediation tests. File: <code>proposals/sol-proposal.md</code></div>
</div>

<h3>2.2 Where the proposals agree and differ</h3>
{table(["Question", "Sol (GPT-6.1)", "Fable 5.1", "Verdict"], agree)}

<h3>2.3 The prototype: Model U1</h3>
<p>Model U1 takes the shared structure and resolves each difference as follows. The full specification is in
<code>proposals/synthesis.md</code>.</p>
{table(["Issue", "Choice", "Reason"], choices)}
<figure>{u1}<figcaption>Model U1. Inputs (top) act on a slow layer (orange) that sets the gains of a five-population
fast circuit (green). Labels such as "anxiety disorder" are not variables: they are read from the circuit (threat output
high for 6 months; sgACC on its high branch for 2 weeks; dopamine high for 1 week). Hover a box or line for its
meaning.</figcaption></figure>

<h3>2.4 How each target should emerge in U1</h3>
<div class="cards">
<div class="card"><h4>1 · Chronic stress → anxiety disorder</h4>Stress and threat output raise sensitisation q, which
raises threat output further. Avoidance removes the safe experiences that would extinguish q. If this loop is strong
enough, threat stays high after the stress ends: anxiety is held by q and avoidance, not by cortisol.</div>
<div class="card"><h4>2 · Anxiety disorder → MDD</h4>Sustained threat keeps cortisol up, which slowly erodes reserve p,
releasing the sgACC fold. Avoidance also cuts rewards reached, lowering reward drive m. Depression needs both. The lag is
set by how much slower p is than q, and some anxious individuals should never convert.</div>
<div class="card"><h4>3 · Manic and depressive periods in BD</h4>A high reward-loop gain g destabilises reward drive
(Hopf); adaptation overshoots, drive crashes and the sgACC fold switches on. Bipolar and unipolar depression share the
fold but are reached by different slow paths, which gives a testable difference before episodes.</div>
</div>

<h3>2.5 How hard the proposals expected it to be</h3>
<p>Before testing, both proposals estimated the following. Part 3.4 revises it. A qualitative prototype that produces all three transitions is a matter of weeks. A model whose transition times and
rates match clinical data without being fitted to them is a research programme of a year or more, and it needs
longitudinal data that link stress exposure, threat and reward measures, and clinical course in the same people.</p>
{table(["Level", "What it involves"], difficulty)}
<p><b>Panic attacks</b> add a minute-scale layer: an arousal/body variable, a brainstem effector and a slower
terminating feedback, plus a learned arousal schema (Robinaugh et al., 2024). Both proposals put the cost at one to
three person-weeks for qualitative attacks and recommend adding it after the slow core works.</p>

<h3>2.6 How the model could fool its builder, and the safeguards adopted</h3>
{table(["Risk", "Safeguard in the prototype"], [
        ("Bistability by construction: every sigmoid loop can be made bistable, so persistence is “predicted” because "
         "it was built in", "Ablations that freeze each loop; persistence must survive only with feedback, not with a "
                            "long decay constant"),
        ("Time-scale freedom: the order of onset depends on the ratio of the two plasticity time constants",
         "Constants taken from rodent remodelling data with a declared scaling rule; ordering reported across the ratio"),
        ("Threshold choice: comorbidity and episode counts depend on readout thresholds",
         "Thresholds fixed from an unstressed healthy virtual population before outcome runs"),
        ("Circular success: tuning after seeing outcomes", "Parameters frozen with a SHA-256 hash and a pre-registration "
                                                           "file; the benchmark numbers stay closed until then; every "
                                                           "post-hoc change is logged as a new model version"),
    ])}
</section>
"""
