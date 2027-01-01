"""Write macros.tex: every result number of the LaTeX reports, read from the result files.

    python3 make_macros.py

Reads results/prediction.json, results/adhd.json, report/data.json (and results/prediction_first_run.json for
the numbers of the first run). A missing key stops the script with a KeyError; nothing is filled in by hand.

Conventions of the output
- A positive number is written \\num{0.38}; a number with a minus sign is written in math mode, $-0.02$.
  (\\num is defined by each main file: plain in English, left-to-right in Persian.)
- Words inside table rows are label macros (\\LabSimulator, \\TaskStop, \\ParGain, ...). macros.tex gives English
  defaults with \\providecommand, so a main file that defines them first (the Persian one) keeps its own.
- Names: R = correlation; tasks Stop, Switch, Bart, Scap, Pam; methods Simulator, NoInhibition, NoSuppression,
  CortexOnly, GroupMean, Structural, Distance, ActflowSeeds, ActflowFull, Ceiling; ADHD analyses All
  (everyone), Excl (after the pre-set exclusions), Psc (percent signal change, after exclusions).
"""

import json
import math
from pathlib import Path

HERE = Path(__file__).resolve().parent
P = json.loads((HERE / "results" / "prediction.json").read_text())
A = json.loads((HERE / "results" / "adhd.json").read_text())
D = json.loads((HERE / "report" / "data.json").read_text())
FIRST = json.loads((HERE / "results" / "prediction_first_run.json").read_text())

TASK = {"stopsignal": "Stop", "taskswitch": "Switch", "bart": "Bart", "scap": "Scap", "pamret": "Pam"}
METHOD = {"simulator": "Simulator", "sim_excitatory_only": "NoInhibition",
          "sim_no_dmn_suppression": "NoSuppression", "sim_no_subcortex": "CortexOnly",
          "group_mean": "GroupMean", "structural": "Structural", "distance": "Distance",
          "actflow_seeds": "ActflowSeeds", "actflow_full": "ActflowFull", "ceiling": "Ceiling"}
PARAM = {"g": "Gain", "g_str": "StriatalGain", "kappa": "Suppression", "lam_thal": "Reticular",
         "w_cs": "Corticostriatal", "G": "Coupling"}
ANALYSIS = {"all_participants": "All", "after_exclusions": "Excl", "percent_signal_change": "Psc"}
SEEDED = ["simulator", "sim_excitatory_only", "sim_no_dmn_suppression", "sim_no_subcortex",
          "structural", "distance", "actflow_seeds"]

LABELS = {  # English defaults of the words used inside generated table rows
    "LabSimulator": "Simulator", "LabNoInhibition": "no long-range inhibition",
    "LabNoSuppression": "no default-network suppression", "LabCortexOnly": "cortex only",
    "LabGroupMean": "Average of other tasks", "LabStructural": "Structural spread",
    "LabDistance": "Distance", "LabActflowSeeds": "Activity flow, seeds only",
    "LabActflowFull": "Activity flow, whole map", "LabCeiling": "Split-half agreement",
    "TaskStop": "Stop signal", "TaskSwitch": "Task switching", "TaskBart": "Balloon risk",
    "TaskScap": "Working memory", "TaskPam": "Memory retrieval",
    "ParGain": "Global gain", "ParStriatalGain": "Striatal gain",
    "ParSuppression": "Default-network suppression", "ParReticular": "Reticular gating",
    "ParCorticostriatal": "Cortico-striatal coupling", "ParCoupling": "Cortical coupling",
    "LabAll": "everyone", "LabExcl": "after exclusions", "LabPsc": "percent signal change",
    "LabHigher": "higher", "LabLower": "lower", "LabTied": "tied",
    "LabSupported": "supported", "LabNotSupported": "not supported", "LabOf": "of",
    "LabGroupAdhd": "ADHD", "LabGroupControl": "control",
    "LabKFive": "5 driven regions", "LabKTen": "10 driven regions (primary)", "LabKTwenty": "20 driven regions",
    "LabKAll": "10, chosen from all 128 regions (original rule)",
}

out = []      # (name, tex, meaning)
names = set()


def add(name, tex, meaning):
    assert name.isalpha(), name
    assert name not in names and name not in LABELS, "duplicate macro " + name
    names.add(name)
    out.append((name, tex, meaning))


def raw(x, nd=2, plus=False):
    s = f"{x:.{nd}f}"
    if float(s) == 0:
        s = s.lstrip("-")
    if plus and not s.startswith("-"):
        s = "+" + s
    return s


def wrap(s):
    """Plain text number in \\num{}, anything with a minus or plus sign in math mode."""
    if "-" in s or "+" in s or "<" in s:
        return "$" + s.replace("*", "^{*}") + "$"
    return r"\num{" + s + "}"


def num(x, nd=2, plus=False):
    return wrap(raw(x, nd, plus))


def integer(x):
    assert float(x) == int(x), x
    return r"\num{" + str(int(x)) + "}"


def praw(p):
    if p < 0.001:
        return "<0.001"
    return f"{p:.3f}" if p < 0.01 else f"{p:.2f}"


def pval(p):
    return wrap(praw(p))


# ------------------------------------------------------------------ prediction test
tasks = P["tasks"]
assert list(tasks) == list(TASK), tasks
add("KSeeds", integer(P["k_seeds"]), "number of driven regions given to every method")
add("NRegions", integer(D["n_regions"]["total"]), "regions of the model")
add("NCortex", integer(D["n_regions"]["cortex"]), "cortical parcels")
add("NWired", integer(D["n_regions"]["with_measured_wiring"]), "regions with measured wiring and resting connectivity")
add("NScored", integer(P["per_task"][tasks[0]]["simulator"]["n_regions"]), "regions scored per task (not driven)")
add("NTasks", integer(len(tasks)), "task families")
tot = [P["n_train"][t] + P["n_test"][t] for t in tasks]
add("NControlsMin", integer(min(tot)), "fewest controls with a task")
add("NControlsMax", integer(max(tot)), "most controls with a task")
for t in tasks:
    add("NTrain" + TASK[t], integer(P["n_train"][t]), f"training-half controls, {t}")
    add("NTest" + TASK[t], integer(P["n_test"][t]), f"test-half controls, {t}")

for m, M in METHOD.items():
    b = P["bootstrap"][m]
    add("R" + M, num(P["mean_r"][m]), f"mean held-out correlation, {m}")
    add("R" + M + "Lo", num(b["mean_r_ci"][0]), "lower end of its 95% interval (test-participant bootstrap)")
    add("R" + M + "Hi", num(b["mean_r_ci"][1]), "upper end")
    if m == "simulator":
        continue
    add("Diff" + M, num(b["simulator_minus_this"], plus=True), f"simulator minus {m}, mean correlation")
    add("Diff" + M + "Lo", num(b["diff_ci"][0], plus=True), "lower end of the 95% interval of that difference")
    add("Diff" + M + "Hi", num(b["diff_ci"][1], plus=True), "upper end")
    lo, hi = b["diff_ci"]
    add("Verdict" + M, r"\LabHigher" if lo > 0 else r"\LabLower" if hi < 0 else r"\LabTied",
        "simulator is higher / lower / tied (interval excludes zero or not)")


def task_diff(m, t):
    d = P["per_task"][t]["simulator"]["r"] - P["per_task"][t][m]["r"]
    stored = P["bootstrap"][m].get("per_task_diff")
    if stored is not None and abs(stored[t] - d) > 1e-6:
        raise ValueError(f"per_task_diff of {m}, {t} is {stored[t]}, but the per-task scores differ by {d}")
    return d


for m, M in METHOD.items():
    for t in tasks:
        s = P["per_task"][t][m]
        add("R" + TASK[t] + M, num(s["r"]), f"held-out correlation, {t}, {m}")
    if m != "simulator":
        wins = sum(task_diff(m, t) > 0 for t in tasks)
        add("Wins" + M, integer(wins), f"tasks (of five) in which the simulator scores above {m}")

order = ["sim_excitatory_only", "sim_no_dmn_suppression", "sim_no_subcortex", "group_mean", "structural",
         "distance", "actflow_seeds"]
rows = []
for m in order:
    M = METHOD[m]
    b = P["bootstrap"][m]
    cells = [r"\Lab" + M, num(P["mean_r"][m]), num(b["simulator_minus_this"], plus=True),
             wrap(raw(b["diff_ci"][0], plus=True) + r"\text{ to }" + raw(b["diff_ci"][1], plus=True)),
             r"\Verdict" + M] + [num(task_diff(m, t), plus=True) for t in tasks]
    rows.append(" & ".join(cells) + r" \\")
add("RowsDiff", "\n".join(rows), "table body: method, its score, simulator minus it, 95% interval, verdict, "
    "difference in each of the five tasks (11 columns... see 04-test.tex; 10 columns: 5 + 5 tasks)")

show = ["simulator", "group_mean", "structural", "actflow_seeds", "distance", "actflow_full", "ceiling"]
rows = []
for t in tasks:
    cells = [r"\Task" + TASK[t], integer(P["n_test"][t])]
    for m in show:
        s = P["per_task"][t][m]
        cells.append(wrap(raw(s["r"]) + ("*" if s["p_spatial"] < 0.05 else "")))
    rows.append(" & ".join(cells) + r" \\")
add("RowsPerTask", "\n".join(rows), "table body: task, test n, then r (* above spatial null) for simulator, "
    "average of other tasks, structural, activity flow seeds only, distance, activity flow whole map, split-half")

rows = []
for t in tasks:
    cells = [r"\Task" + TASK[t]]
    for m in ["simulator", "structural", "actflow_seeds", "distance"]:
        s = P["per_task"][t][m]
        cells.append(wrap(raw(s["partial_r"]) + ("*" if s["partial_p_spatial"] < 0.05 else "")))
    rows.append(" & ".join(cells) + r" \\")
add("RowsPartial", "\n".join(rows), "table body: task, partial r after removing the average of other tasks "
    "(* above spatial null) for simulator, structural, activity flow seeds only, distance")
for m in ["simulator", "structural", "actflow_seeds", "distance"]:
    M = METHOD[m]
    add("PartialPass" + M, integer(sum(P["per_task"][t][m]["partial_p_spatial"] < 0.05 for t in tasks)),
        f"tasks in which the partial correlation of {m} is above the spatial null")
    add("PartialMean" + M, num(sum(P["per_task"][t][m]["partial_r"] for t in tasks) / len(tasks)),
        f"mean partial correlation of {m}")

for m in SEEDED:
    add("DmnBelow" + METHOD[m], integer(sum(P["per_task"][t][m]["dmn_mean_pred"] < 0 for t in tasks)),
        f"tasks in which {m} predicts the default network below baseline on average")
add("DmnBelowMeasured", integer(sum(P["per_task"][t]["simulator"]["dmn_mean_target"] < 0 for t in tasks)),
    "tasks in which the measured default network is below baseline on average")
rows = []
for t in tasks:
    cells = [r"\Task" + TASK[t], num(P["per_task"][t]["simulator"]["dmn_mean_target"], 1, plus=True)]
    cells += [num(P["per_task"][t][m]["dmn_mean_pred"], 2, plus=True) for m in SEEDED]
    rows.append(" & ".join(cells) + r" \\")
add("RowsDmn", "\n".join(rows), "table body: task, measured mean t of default-network regions, then predicted "
    "mean (each method's own units; only the sign is comparable) for simulator, three ablations, structural, "
    "distance, activity flow seeds only")

# other splits
SP = P["other_splits"]
add("NSplits", integer(len(SP)), "number of further random splits")
split_methods = [m for m in ["simulator", "group_mean", "structural", "sim_excitatory_only",
                             "sim_no_dmn_suppression", "sim_no_subcortex", "actflow_seeds", "distance"]
                 if m in SP[0]]
rows = []
for m in split_methods:
    M = METHOD[m]
    v = [s[m] for s in SP]
    mean = sum(v) / len(v)
    add("Split" + M + "Min", num(min(v)), f"lowest mean correlation of {m} over the other splits")
    add("Split" + M + "Mean", num(mean), "mean over the other splits")
    add("Split" + M + "Max", num(max(v)), "highest over the other splits")
    cells = [r"\Lab" + M, num(min(v)), num(mean), num(max(v))]
    if m == "simulator":
        cells.append("")
        sim_mean = mean
    else:
        ahead = sum(s["simulator"] > s[m] for s in SP)
        add("SplitAhead" + M, integer(ahead), f"other splits in which the simulator is ahead of {m}")
        add("SplitMargin" + M, num(sim_mean - mean, plus=True), f"mean margin of the simulator over {m}, other splits")
        cells.append(integer(ahead) + r" \LabOf{} " + integer(len(SP)))
    rows.append(" & ".join(cells) + r" \\")
add("RowsSplits", "\n".join(rows), "table body: method, lowest, mean, highest over the other splits, "
    "simulator ahead in k of n")
add("SplitsHaveAblations", r"\num{1}" if "sim_excitatory_only" in SP[0] else r"\num{0}",
    "1 if the ablations were run on the other splits")

# number and source of driven regions
SK = P["sensitivity_k"]
km = ["simulator", "group_mean", "structural", "actflow_seeds", "distance"]
rows = []
for lab, o, code in [("LabKFive", SK["k5"], "KFive"), ("LabKTen", P["mean_r"], None),
                     ("LabKTwenty", SK["k20"], "KTwenty"),
                     ("LabKAll", SK["seeds_from_all_128_regions"], "KAll")]:
    rows.append(" & ".join(["\\" + lab] + [num(o[m]) for m in km]) + r" \\")
    if code:
        for m in ["simulator", "group_mean", "structural"]:
            add("R" + code + METHOD[m], num(o[m]), f"mean correlation of {m} with setting {code}")
add("RowsSensitivity", "\n".join(rows), "table body: setting, then simulator, average of other tasks, "
    "structural, activity flow seeds only, distance")

# full pipeline
F = D["full_pipeline"]
rows = []
for t in tasks:
    f = F[t]
    rows.append(" & ".join([r"\Task" + TASK[t], integer(f["n_events"]), integer(f["n_scans"]),
                            num(f["r_full_vs_steady"], 3), num(f["r_full"]), num(f["r_steady"])]) + r" \\")
add("RowsPipeline", "\n".join(rows), "table body: task, events, scans, r full pipeline vs fixed point, "
    "held-out r of the full pipeline, held-out r of the fixed point")
add("PipeAgreeMin", num(min(F[t]["r_full_vs_steady"] for t in tasks)), "lowest agreement of the two read-outs")
add("PipeAgreeMax", num(max(F[t]["r_full_vs_steady"] for t in tasks)), "highest agreement")
add("PipeTr", integer(F[tasks[0]]["tr"]), "sampling interval of the simulated scan, seconds")

# fitted parameters per fold
B = D["model"]["bounds"]
FIT = ["G", "lam", "kappa", "A", "w_sub", "w_cb"]
rows = []
for t in tasks:
    f = P["fitted"][t]["simulator"]
    rows.append(" & ".join([r"\Task" + TASK[t]] + [num(f[k], 2) for k in FIT] + [num(f["train_r"])]) + r" \\")
add("RowsFitted", "\n".join(rows), "table body: held-out task, fitted G, lambda, kappa, A, w_sub, w_cb, "
    "training correlation")
rows = []
for k, sym in zip(FIT, ["G", r"\lambda", r"\kappa", "A", r"w_\mathrm{sub}", r"w_\mathrm{cb}"]):
    c = A["all_participants"]["control_params"][k]
    rows.append(f"${sym}$ & " + " & ".join([num(B[k][0], 1), num(B[k][1], 1), num(c, 2)]) + r" \\")
add("RowsBounds", "\n".join(rows), "table body: parameter, lower bound, upper bound, value fitted to all "
    "control maps (used for the ADHD stage)")
hi = lambda k: sum(P["fitted"][t]["simulator"][k] >= 0.98 * B[k][1] for t in tasks)
add("FoldsKappaAtBound", integer(hi("kappa")), "folds with default-network suppression within 2% of its upper bound")
add("FoldsWcbAtBound", integer(hi("w_cb")), "folds with cerebellar coupling within 2% of its upper bound")
add("FoldsLamZero", integer(sum(P["fitted"][t]["simulator"]["lam"] < 0.02 for t in tasks)),
    "folds with feedforward inhibition fitted below 0.02")
add("KappaMin", num(min(P["fitted"][t]["simulator"]["kappa"] for t in tasks), 1), "lowest fitted kappa over folds")
add("KappaMax", num(max(P["fitted"][t]["simulator"]["kappa"] for t in tasks), 1), "highest fitted kappa over folds")
add("BoundKappa", integer(B["kappa"][1]), "upper search bound of kappa")
add("BoundWcb", integer(B["w_cb"][1]), "upper search bound of cerebellar coupling")
add("KappaControl", num(A["all_participants"]["control_params"]["kappa"], 1), "kappa fitted to all control maps")
add("ControlFitR", num(A["all_participants"]["control_fit_r"]), "fit of the control model to all control maps")

for m in ["simulator", "group_mean", "structural", "distance", "actflow_seeds"]:
    add("First" + METHOD[m], num(FIRST["mean_r"][m], 3), f"first scoring run (kept unchanged), {m}")
add("SecPredict", integer(round(P["seconds"])), "runtime of the prediction test, seconds")
add("SecAdhd", integer(round(A["seconds"])), "runtime of the ADHD stage, seconds")

# ------------------------------------------------------------------ ADHD
E = A["exclusion_rules"]
add("ExclMissPercent", integer(round(100 * E["max_miss_fraction"])), "exclusion: missed responses above this % of trials")
add("ExclFd", num(E["max_mean_fd_mm"], 1), "exclusion: mean framewise displacement above this, mm")
for t in tasks:
    add("NExcl" + TASK[t], integer(E["n_excluded_by_task"][t]), f"participants excluded, {t}")
    d = A["all_participants"]["difference"][t]
    add("NAdhd" + TASK[t], integer(d["n_adhd"]), f"ADHD participants, {t}, before exclusions")
    add("NControl" + TASK[t], integer(d["n_control"]), f"control participants, {t}, before exclusions")
nad = [A["all_participants"]["difference"][t]["n_adhd"] for t in tasks]
add("NAdhdMin", integer(min(nad)), "fewest ADHD participants in a task")
add("NAdhdMax", integer(max(nad)), "most ADHD participants in a task")

rows = []
for q in D["qc"]:
    rows.append(" & ".join([r"\Task" + TASK[q["task"]], r"\LabGroup" + q["group"].capitalize(),
                            integer(q["n"]), integer(q["total_missed"]), integer(q["top4"]),
                            integer(q["over_25pct"]), integer(q["longest_opening_run"])]) + r" \\")
add("RowsQc", "\n".join(rows), "table body (real data): task, group, participants, missed responses, misses of "
    "the top four, participants above 25% missed, longest opening run of misses")
qc = {(q["task"], q["group"]): q for q in D["qc"]}
add("QcScapAdhdMissed", integer(qc[("scap", "ADHD")]["total_missed"]), "working memory, ADHD: missed responses")
add("QcScapAdhdTopFour", integer(qc[("scap", "ADHD")]["top4"]), "of which from the four participants with most")
add("QcScapAdhdN", integer(qc[("scap", "ADHD")]["n"]), "working memory, ADHD participants with event files")

rows, sh, pmax, maxt = [], [], [], []
n_tests = n_sig = 0
for t in tasks:
    for a, An in ANALYSIS.items():
        if t not in A[a]["difference"]:
            continue
        d = A[a]["difference"][t]
        rows.append(" & ".join([r"\Task" + TASK[t], r"\Lab" + An, integer(d["n_adhd"]), integer(d["n_control"]),
                                num(d["max_abs_t"]), pval(d["p_max"]), num(d["split_half_r"], plus=True),
                                pval(d["split_half_p"])]) + r" \\")
        sh.append(d["split_half_r"]); pmax.append(d["p_max"]); maxt.append(d["max_abs_t"])
        if a != "percent_signal_change":
            n_tests += 1
            n_sig += d["split_half_p"] < 0.05
add("RowsDifference", "\n".join(rows), "table body (real data): task, analysis, n ADHD, n control, largest |t|, "
    "its permutation p, split-half r, its permutation p")
add("SplitHalfMin", num(min(sh), plus=True), "lowest split-half r of a difference map, any task and analysis")
add("SplitHalfMax", num(max(sh), plus=True), "highest")
add("PMaxMin", pval(min(pmax)), "smallest permutation p of a largest |t|, any task and analysis")
add("MaxTMax", num(max(maxt)), "largest regional |t| of ADHD minus control, any task and analysis")
add("NSplitHalfTests", integer(n_tests), "split-half tests in raw units (tasks x two analyses)")
add("NSplitHalfSig", integer(n_sig), "of those, with p below 0.05")
add("NSplitHalfSigAll", integer(sum(A[a]["difference"][t]["split_half_p"] < 0.05 for a in ANALYSIS
                                   for t in A[a]["difference"])), "split-half tests below 0.05, all three analyses")

n_supported = 0
most = 0
for a, An in ANALYSIS.items():
    ts = A[a]["tasks"]
    rows = []
    for k, K in PARAM.items():
        v = A[a]["parameters"][k]
        cells = [r"\Par" + K]
        for t in tasks:
            if t not in ts:
                continue
            c = v["per_task"][t]
            step = f"{round(100 * c['step_chosen']):+d}"
            cells.append("$" + raw(c["held_out_r"]) + ("^{*}" if c["held_out_r"] > c["null_95"] else "")
                         + r"\;(" + step + r"\%)$")
        cells += [num(v["mean_held_out_r"]), pval(v["mean_held_out_p"]),
                  integer(v["tasks_above_null"]) + r" \LabOf{} " + integer(len(ts)),
                  r"\LabSupported" if v["supported"] else r"\LabNotSupported"]
        rows.append(" & ".join(cells) + r" \\")
        n_supported += bool(v["supported"])
        most = max(most, v["tasks_above_null"])
        add("ParMeanR" + K + An, num(v["mean_held_out_r"]), f"mean held-out r of parameter {k}, analysis {a}")
        add("ParMeanP" + K + An, pval(v["mean_held_out_p"]), "its permutation p (uncorrected)")
        add("ParAbove" + K + An, integer(v["tasks_above_null"]), "tasks above the 95th percentile of shuffled labels")
    add("RowsParam" + An, "\n".join(rows), f"table body, analysis {a}: parameter, one cell per task "
        "(held-out r, * above shuffled labels, chosen change in %), mean r, p of mean, tasks above null, verdict")
    add("NTasks" + An, integer(len(ts)), f"tasks in analysis {a}")
    add("NReliable" + An, integer(len(A[a]["reliable_tasks"])), f"tasks with a reliable difference map, analysis {a}")
    ranked = sorted(PARAM, key=lambda k: -A[a]["parameters"][k]["mean_held_out_r"])
    add("TopParam" + An, r"\Par" + PARAM[ranked[0]], f"parameter with the highest mean held-out r, analysis {a}")
    add("SecondParam" + An, r"\Par" + PARAM[ranked[1]], "parameter with the second highest")
add("NParamSupported", integer(n_supported), "parameters supported, all analyses together")
add("MostTasksAboveNull", integer(most), "largest number of tasks above null for any parameter, any analysis")
add("NParams", integer(len(PARAM)), "candidate parameters")
add("NParamTests", integer(len(PARAM) * len(tasks)), "parameter-by-task tests per analysis")
d_eff = 0.15
add("PowerN", integer(round(2 * (1.959964 + 0.841621) ** 2 / d_eff ** 2, -2)),
    "participants per group for 80% power at d = 0.15 (two-sided 0.05), rounded to hundreds")

# ------------------------------------------------------------------ write
lines = ["% Generated by make_macros.py from results/prediction.json, results/adhd.json and report/data.json.",
         "% Do not edit: rerun  python3 make_macros.py",
         "%",
         "% Numbers are already wrapped: positive ones in \\num{...}, signed ones in math mode.",
         "% Rows... macros are table bodies; their words are the label macros at the end of this list,",
         "% which a main file may define before \\input{macros.tex} (the Persian one does).",
         "%",
         "% MACRO LIST",
         "% Names: R = correlation; tasks Stop, Switch, Bart (balloon risk), Scap (working memory), Pam (memory",
         "% retrieval); methods Simulator, NoInhibition, NoSuppression, CortexOnly, GroupMean (average of other",
         "% tasks), Structural, Distance, ActflowSeeds, ActflowFull, Ceiling (split-half agreement);",
         "% ADHD analyses All, Excl, Psc.",
         "%"]
for name, tex, meaning in out:
    shown = tex if "\n" not in tex and len(tex) < 40 else "(table rows)" if "\n" in tex else tex
    lines.append(f"%   \\{name:<28} {meaning}   [{shown}]")
lines.append("%")
lines.append("% Label macros (English defaults below): " + ", ".join("\\" + k for k in LABELS))
lines.append("")
for k, v in LABELS.items():
    lines.append(f"\\providecommand{{\\{k}}}{{{v}}}")
lines.append("")
for name, tex, _ in out:
    if "\n" in tex:
        lines.append(f"\\newcommand{{\\{name}}}{{%\n{tex}}}")
    else:
        lines.append(f"\\newcommand{{\\{name}}}{{{tex}}}")
(HERE / "macros.tex").write_text("\n".join(lines) + "\n")
print(f"macros.tex: {len(out)} macros, {len(LABELS)} labels")
