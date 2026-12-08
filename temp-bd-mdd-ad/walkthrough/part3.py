"""Part 3 of the walkthrough: benchmarks, stress tests of the existing models, and the prototype results."""

import base64
from pathlib import Path

HERE = Path(__file__).resolve().parent
STUDY = HERE.parent


def img(rel, alt):
    """Embed a PNG from the study folder as a data URI so the page stays self-contained."""
    data = base64.b64encode((STUDY / rel).read_bytes()).decode()
    return f'<img class="fig" alt="{alt}" src="data:image/png;base64,{data}">'


BENCH = [
    ("1 · Stress → AD", "Hair cortisol during and after chronic stress",
     "+43% while stress lasts; −9% (n.s.) after it ends; −17% in anxiety disorders/PTSD", "Stalder et al. 2017"),
    ("1 · Stress → AD", "Rodent remodelling after stress ends",
     "Amygdala hypertrophy and anxiety persist ≥ 21 d; hippocampal and mPFC dendrite loss reverse in ≈ 3 wk",
     "Vyas et al. 2004; Radley et al. 2005"),
    ("1 · Stress → AD", "Childhood adversity", "≈ 30% of anxiety disorders attributable; adult-stress effect ≈ 3× "
                                               "larger after ≥ 3 adversities", "Green 2010; McLaughlin 2010"),
    ("2 · AD → MDD", "Risk in both directions", "OR 2.77 (anxiety → MDD) vs 2.73 (MDD → anxiety)",
     "Jacobson & Newman 2017"),
    ("2 · AD → MDD", "Which comes first", "Clinical sample: anxiety first 57%, depression first 18%; prospective "
                                          "GAD+MDD: ≈ ⅓ each way, ⅓ together", "Lamers 2011; Moffitt 2007"),
    ("2 · AD → MDD", "Shared liability", "Most of the link runs through a shared internalising factor; GAD and MDD "
                                         "share nearly all genetic risk", "see benchmarks.md, section B"),
    ("3 · BD periods", "Time depressed vs (hypo)manic, BD-I", "31.9% vs 8.9% of weeks; mean ratio ≈ 3:1 over five "
                                                              "studies", "Judd 2002; Baldessarini 2010"),
    ("3 · BD periods", "Episode length", "Median: major depression 15 wk, mania 7 wk, hypomania 3 wk",
     "Solomon 2010"),
    ("3 · BD periods", "Episode rate", "≈ 0.4 episodes/yr; ≈ 16% rapid cyclers (≥ 4/yr), usually transient",
     "Solomon 2010; Kupka 2003"),
    ("Panic", "Attacks → disorder", "Lifetime attacks 13.2%; 12.8% of those develop panic disorder",
     "de Jonge 2016"),
]


U1_BENCH = [
    ("Cortisol during and after chronic stress (Stalder 2017)", "+43% during; back to baseline after",
     "+48% during; baseline after", "Right direction"),
    ("Cortisol in anxiety disorders (Stalder 2017)", "−17%", "High during stress-bound AD", "Wrong sign"),
    ("Anxiety persists after stress (Bruce 2005)", "Chronic for years in most cases", "Ends with the stress",
     "Wrong"),
    ("Order of onset (Lamers 2011; Moffitt 2007)", "Anxiety first 57% (clinical); ≈ ⅓ each way (prospective)",
     "Anxiety first 29%, depression first 50%, same day 21%", "Wrong"),
    ("Risk in both directions (Jacobson & Newman 2017)", "OR ≈ 2.7 each way",
     "Anxiety → depression in 100%; depression → anxiety ≈ base rate", "Wrong"),
    ("Lag between disorders (Kessler 2008)", "Cross-risk significant > 10 years later", "Median 3 days", "Wrong"),
    ("Depressive episode length (Spijker 2002)", "Median 3 months", "Median 32 days", "≈ 3× too short"),
    ("BD-I time depressed vs manic (Judd 2002)", "≈ 3:1", "0:1 (fast fold); 2.1–3.0 (Model B slow s)",
     "Wrong at the frozen design"),
    ("BD-I episode length and rate (Solomon 2010)", "15 wk depressed, 7 wk manic; 0.4/yr",
     "1–4 wk; 5–10/yr", "3–5× too short, 12–25× too frequent"),
]


def u1_section(table):
    return f"""
<h3>3.3 Prototype Model U1: built, frozen and tested</h3>
<p><b>Model U1 fails all three targets.</b> Its parameters were set only from non-target constraints: rodent
remodelling kinetics (Vyas 2004; Radley 2005), acute physiology, Model B's healthy reward controller, and rules on the
healthy virtual population. The parameter file was frozen (SHA-256 <code>aab626a6…a2a9c</code>, re-checked after the
runs) before any outcome simulation, and the benchmark file was opened only after all runs. Files:
<code>simulations/prototype/</code> (<code>REPORT.md</code>, <code>PREREG.md</code>, <code>PROVENANCE.md</code>,
<code>CHANGES.md</code>).</p>
<p>A first calibration pass failed two healthy checks before freezing. Every trait-mean healthy subject met the manic
readout, and 34% of unstressed subjects rested on the depressive branch. Three logged rules fixed this. One of them
(at least 97.5% of healthy subjects must rest off the depressive branch) later turned out to decide the BD result.</p>

<h4>Simulation 1 · Chronic stress dose × duration, then removal</h4>
<figure>{img("simulations/prototype/figures/sim1_stress_map.png", "U1 simulation 1")}<figcaption>(a, b) Share of 150
sampled subjects meeting each readout; (c) threat output during and after a year of stress, seven variants; (d) decay
of sensitisation; (e) threat-loop nullcline at rest; (f) where a second, anxious rest state exists.</figcaption>
</figure>
<ul>
<li>In all 42 dose × duration cells and all 7 variants, threat output falls below the anxiety threshold the day after
the stress ends (0.884 on the last stress day, 0.155 the next).</li>
<li>Sensitisation q decays with a half-life of 31 days, against 27 days with all feedback cut. Persistence is the
calibrated decay constant; the proposed feedback through avoidance, reserve and cortisol adds about 15%.</li>
<li>The threat loop's gain at rest is 0.21. A second, anxious rest state needs the sensitisation gain raised 3.4-fold,
far outside the trait spread.</li>
<li>The anxiety readout appears only when the stress itself lasts 180 days; the depressive readout appears sooner
(75% of subjects at moderate stress for 30 days).</li>
</ul>
<p class="verdict">Target 1 fails: anxiety in U1 is bound to the stress. The rodent-sized sensitisation acts on a threat
population that rests near the foot of its sigmoid, so no maintenance loop has anything to amplify once the stress
stops.</p>

<h4>Simulation 2 · Virtual population, 1000 subjects × 15 years</h4>
<figure>{img("simulations/prototype/figures/sim2_population.png", "U1 simulation 2")}<figcaption>(a) Outcomes;
(b) onset lag; (c) order of onset across time-scale and fold configurations; (d) post-hoc mediation; (e) example
subjects; (f) incidence by configuration.</figcaption></figure>
{table(["Outcome", "U1"], [
        ("Anxiety disorder / unipolar MDD / BD-like", "19.8% / 63.1% / 7.6%"),
        ("Anxiety first, given both", "0.29 (95% CI 0.23–0.36)"),
        ("Lag when anxiety comes first", "median 3 days"),
        ("Anxiety subjects with any depressive episode", "198 of 198"),
        ("First onsets inside a stress epoch (or 30 days after)", "88% (AD), 92.5% (MDE); these windows are 7.6% of "
                                                                   "person-days"),
        ("Order across a 300-fold range of the plasticity time-scale ratio", "0.15–0.29: always depression first"),
        ("Post hoc: cap threat output after anxiety onset", "later depression 1.00 → 0.10"),
        ("Post hoc: restore reward exposure", "no effect"),
    ])}
<p class="verdict">Target 2 fails: anxiety and depression are two readouts of the same stress epoch. The order is set by
the readout durations (180 days for anxiety, 14 for depression), not by the plasticity time scales as the synthesis
assumed.</p>

<h4>Simulation 3 · Reward gain sweep (BD)</h4>
<figure>{img("simulations/prototype/figures/sim3_bd.png", "U1 simulation 3")}<figcaption>(a) Bifurcation of reward
drive; (b) example courses; (c) time in each pole; (d) episode durations; (e) episode rate; (f) slow variables before
bipolar and unipolar depressive episodes.</figcaption></figure>
<ul>
<li>The reward controller keeps Model B's Hopf bifurcation (g ≈ 1.35), but with the frozen fast sgACC fold it gives mania
only: no depressive episode without stress, and 1–2% of manias followed by depression with stress.</li>
<li>The cause is a conflict in one switch. At Model B's fold position, 34% of healthy subjects rest on the depressive
branch; at a position that keeps healthy subjects well, loss of reward drive can no longer reach it.</li>
<li>Model B's slow sgACC variable (ablation) restores alternation (depressed:manic 2.1 at g = 1.6, 3.0 at g = 2.0), but it
also cycles below the Hopf point and keeps Model B's timing: episodes 3–5× too short and 5–10 per year.</li>
</ul>
<p class="verdict">Target 3 fails at the frozen design; the ablation brings back Model B's timing problem.</p>

<h4>Diagnostic variant U1.1 (logged post hoc)</h4>
<p>Raising the sensitisation gain three-fold, a target-informed change logged before any Simulation 2 or 3 result, asks
what U1 would do if anxiety did persist. About 30% of unstressed subjects then fall into the anxious state through
everyday hassles alone, and chronic stress adds lasting anxiety in only 6%. Depression still usually comes first (anxiety
first 0.19), and restoring reward exposure now prevents all later depression. <b>With this loop, persistence and stress
dependence exclude each other:</b> a loop weak enough to need chronic stress forgets it, and a loop strong enough to
remember is triggered by daily hassles.</p>

<h4>Against the held-out benchmarks</h4>
{table(["Benchmark", "Held-out value", "U1", "Verdict"], U1_BENCH)}
<p>U1 reproduces the direction of the stress effect, the cortisol pattern during and after stress (which follows from
choosing a stable HPA axis), and comorbidity through a shared input. It misses every quantitative target it can be tested
against.</p>
"""


def conclusion(table):
    return f"""
<h3>3.4 Answer: how hard is one model for all three?</h3>
<p class="lead">Building and testing such a model takes about a week; making it reproduce the three phenomena without
fitting to them is a research problem, not an engineering task. The agreed architecture, frozen from non-target data,
fails all three targets. Each failure points to a specific missing mechanism rather than to wrong parameter values.</p>
{table(["Target", "What U1 did", "Missing mechanism", "Independent data that could constrain it"], [
        ("1 · Stress → anxiety disorder", "Anxiety ends with the stress",
         "A threat memory that does not decay passively, with extinction as separate safety learning blocked by avoidance; "
         "and a dose nonlinearity that separates chronic stress from daily hassles",
         "Human fear-extinction and return-of-fear studies; rodent mild versus severe stress protocols"),
        ("2 · Anxiety → MDD", "Same-epoch cascade; depression first; lag of days",
         "A slow depressive variable fed by threat and reserve (Fable's extended sgACC variable); duration-matched or "
         "continuous readouts; shared liability through correlated traits, since the clinical link runs both ways",
         "Long ecological-momentary-assessment series with anxiety and mood scales; prospective cohorts such as NESDA"),
        ("3 · BD periods", "Mania only (fast fold), or Model B's fast cycling (slow variable)",
         "An excitable rather than oscillating mood system: stable euthymia with triggered episodes, so that episode length "
         "and the interval between episodes have separate clocks",
         "Independent measures of reward-adaptation time constants; life-event and sleep-loss trigger data"),
        ("Panic (optional)", "Not built", "Shares the threat-memory mechanism of target 1 (the arousal schema of Robinaugh "
                                          "et al. 2024 is learned and does not decay)", "CO₂ challenge dose–response"),
    ])}
<ul>
<li><b>Effort.</b> A second version with these mechanisms, re-frozen and run against the same pre-registered tests, is
one to two weeks of work. A model whose onset order, lags and episode statistics come out right without fitting is still
a programme of a year or more, limited mainly by data on the slow mechanisms in humans.</li>
<li><b>Caveat.</b> A second version would be designed after seeing U1 fail, so its tests are weaker than U1's: its
structure is target-informed even if its parameters are not.</li>
<li><b>Correction for the MDD research document.</b> Its HPA model (Model 4) cites Gupta et al. (2007) for a high-cortisol
lock-in. Gupta et al. report a second state with high receptor levels and <i>low</i> cortisol
(<a href="https://pmc.ncbi.nlm.nih.gov/articles/PMC1804264">PMC1804264</a>), and the benchmarks show cortisol returning to
baseline after stress and running 17% low in anxiety disorders.</li>
</ul>
"""


def probes_section(table):
    return f"""
<h3>3.2 Stress tests of the existing models</h3>
<p>Four probes pushed the two runnable models toward the three targets without changing their code
(<code>simulations/probes/REPORT.md</code>). The common finding is that <b>neither model remembers stress</b>: every
state that stress creates disappears within weeks of the stress ending.</p>

<h4>P1 · Can stress alone produce unipolar depression in the healthy BD model?</h4>
<figure>{img("simulations/probes/figures/p1_stress_unipolar.png", "P1 stress map")}<figcaption>Healthy Model B
(g = 0.5) with a stress step on sgACC excitability; 16 seeds per cell.</figcaption></figure>
<ul>
<li>Yes, while the stress lasts. Dose and duration trade off: half the runs become depressed at S = 2.5 for 7 days,
1.7 for 30 days, 1.4 for 60 days or 1.2 for 180 days; nothing switches below S = 0.9. No mania appears.</li>
<li>The depressed state exists only for stress between 0.77 and 1.46 (panel d). At zero stress there is none, so
depression outlasts the stress by a median of 10 days (maximum 28) and none of 2,046 runs relapsed within 400 days.</li>
</ul>
<p class="verdict">The sgACC switch gives a stress threshold but no memory.</p>

<h4>P2 · Can stress move the BD model toward the clinical depressed:manic ratio?</h4>
<figure>{img("simulations/probes/figures/p2_bd_stress.png", "P2 BD under stress")}<figcaption>BD Model B under
constant stress; 16 seeds × 2 years, checked with 10-year runs.</figcaption></figure>
<ul>
<li>At zero stress: 17% manic and 38.5% depressed days (2.3:1), 11 episodes per year.</li>
<li>A 3:1 ratio appears at S ≈ 0.10–0.15, exactly where a stable depressed state starts to coexist with the cycle
(S = 0.154). Ill time rises to 63% of days, depressions lengthen from 27 to 38 days, and the rate stays near 10 per
year; manic episodes stay at about 10 days at every stress level.</li>
</ul>
<p class="verdict">Stress can fix the ratio but not the rate or durations, and the fix sits on a steep fold.</p>

<h4>P3 · Can slowing the BD model give realistic episodes?</h4>
<figure>{img("simulations/probes/figures/p3_timescales.png", "P3 time scales")}<figcaption>All slow time constants
multiplied by k (variant A), all but life events (C), or adaptation only (B); 16 seeds × 30 years.</figcaption>
</figure>
<ul>
<li>Scaling all slow constants by k rescales time exactly: rate ∝ 1/k, durations ∝ k, ratio unchanged at 2.3:1.</li>
<li>At k = 4 durations are close to the clinical medians (manic 41 d, depressive 113 d against 49 and 105 d), but the
rate is 2.7 episodes per year against 0.4. At k = 12 the rate is 0.9 per year but episodes last 122 and 331 days.
Matching the rate would take k ≈ 27 and episodes of 9 to 25 months.</li>
<li>Slowing adaptation alone cannot bring the rate below about 3 per year without removing euthymia.</li>
</ul>
<p class="verdict">One clock sets both episode length and episode rate, so no time scale fits both. Model episodes
fill about 55% of days; at 0.4 episodes of about 13 weeks per year, syndromal episodes fill about 10% of time in BD-I.
Real BD behaves less like a limit cycle and more like a stable euthymic state from which episodes are triggered.</p>
<p class="limit">Slowing the clock until episode statistics match would also be fitting to target 3, which the study
excludes. Model means are compared here with clinical medians.</p>

<h4>P4 · Do the stress-linked MDD changes alone give an anxiety-like state?</h4>
<figure>{img("simulations/probes/figures/p4_mdd_stress_subset.png", "P4 MDD stress subset")}<figcaption>MDD
Wilson–Cowan network with only the five stress-plausible changes (S1: amygdala excitability, weak top-down, weak
vmPFC, hippocampal output, dlPFC hypoactivity; S2 adds insula salience) at joint scale λ; 3 seeds × 60 trials.
</figcaption></figure>
<ul>
<li>Without noise an amygdala-only state appears at λ ≈ 0.72, distinct from the ACC/mPFC-led MDD state (panel c).
</li>
<li>At the model's own noise level it lasts about 1.6 s; trials that persist end in the ACC/mPFC state. At half the
noise even the full MDD set holds the amygdala-only state. Which state wins depends on a noise amplitude that was never
fitted.</li>
<li>The stress subset leaves reward intact (100% of healthy); reward blunting needs its own change.</li>
</ul>
<p class="verdict">The network can tell an anxiety-like state from a depression-like one, but only for seconds and
only at a chosen noise level. It can serve as a readout of state type, not as the memory.</p>
"""


def part3(table):
    u1 = u1_section(table)
    concl = conclusion(table)
    return f"""
<section id="part3">
<h2>Part 3 · Benchmarks, stress tests and the prototype</h2>

<h3>3.1 What a joint model must reproduce</h3>
<p>These held-out facts come from <code>notes/benchmarks.md</code>, where every number was checked against the
abstract or full text. Two of them reshape the targets. The anxiety–depression link runs in both directions with equal
strength, so a model in which anxiety always comes first would fail. Cortisol falls back once stress ends, which argues
against a locked-in high-cortisol state.</p>
{table(["Target", "Benchmark", "Value", "Source"], BENCH)}
<p>Not found: a pooled delay in years from anxiety to MDD, and a dose–response curve for how long stress must last
before an anxiety disorder develops. These two cannot yet serve as quantitative tests.</p>
{probes_section(table)}
{u1}
{concl}
</section>
"""
