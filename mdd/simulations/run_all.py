"""Reproduce every figure and JSON file and generate the numbers quoted in the report.

Run: cd simulations && nix-shell --run "python run_all.py"
Use --macros to regenerate only results/macros.tex from the existing JSON.
"""

import importlib
import json
import sys

import style

SIMS = ["sim1_event", "sim2_lesions", "sim3_connectivity", "sim4_treatments", "sim5_memory_drugs", "sim6_routes"]
FIGURES = ["model_connectivity"]


def load(name):
    path = style.RES_DIR / f"{name}.json"
    return json.loads(path.read_text()) if path.exists() else None


def fmt(x, digits=2):
    text = f"{x:.{digits}f}"
    if float(text) == 0:
        text = text.lstrip("-")
    return text.replace("-", "−")


def pct(x):
    return f"{100 * x:.0f}"


def signed_pct(x):
    return ("+" if x > 0 else "−") + f"{abs(x):.0f}"


def macros():
    s1, s2, s3, s4, s5, s6 = (load(name) for name in SIMS)
    m = {}
    if s1:
        h, d, path, rest, st = s1["healthy"], s1["mdd"], s1["path"], s1["rest"], s1["attractors"]
        cortical = [v for k, v in s1["rest"]["healthy"].items() if k not in ("MDT", "VS")]
        m.update(SimTrials=str(s1["settings"]["trials"]), SimRestTrials=str(s1["settings"]["rest_trials"]),
                 SimHealthyAmyPeak=fmt(h["amy_peak"]), SimHealthyAccPeak=fmt(h["acc_peak"]),
                 SimHealthyRecovery=fmt(h["amy_recovery_s"]), SimHealthyAccEnd=fmt(h["acc_end"]),
                 SimHealthyPersist=pct(h["persist"]), SimHealthyRestMax=fmt(max(cortical)),
                 SimMddPersist=pct(d["persist"]), SimMddAccEnd=fmt(d["acc_end"]),
                 SimStateAcc=fmt(d["state"]["ACC"]), SimStateAmy=fmt(d["state"]["AMY"]),
                 SimStateAi=fmt(d["state"]["AI"]), SimStateMpfc=fmt(d["state"]["mPFC"]),
                 SimStateDlpfc=fmt(d["state"]["dlPFC"]), SimAmyOnly=fmt(d["steady_event"][1]),
                 SimRewardHealthy=fmt(s1["reward"]["healthy"]), SimRewardMdd=fmt(s1["reward"]["mdd"]),
                 SimRewardDrop=pct(s1["reward"]["drop"]),
                 SimTaskHealthy=fmt(s1["task"]["healthy"]), SimTaskMdd=fmt(s1["task"]["mdd"]),
                 SimTaskDrop=pct(s1["task"]["drop"]), SimTaskDropWeak=pct(s1["task"]["scan_drop"]["0.5"]),
                 SimTaskDropStrong=pct(s1["task"]["scan_drop"]["0.8"]),
                 SimLambdaCrit=fmt(path["lambda_crit"]), SimLambdaHalf=fmt(path["lambda_half"]),
                 SimSpontHealthy=pct(rest["spontaneous"]["healthy"]), SimSpontThirty=pct(rest["spontaneous"]["mdd"]),
                 SimSpontLow=pct(s1["noise_scan"]["0.75"]), SimSpontMid=pct(s1["noise_scan"]["1.0"]),
                 SimSpontHigh=pct(s1["noise_scan"]["1.25"]),
                 SimNodeLowA=fmt(s1["node_band"]["12"][0]), SimNodeLowB=fmt(s1["node_band"]["12"][1]),
                 SimNodeHighA=fmt(s1["node_band"]["16"][0]), SimNodeHighB=fmt(s1["node_band"]["16"][1]),
                 SimAttractorSnapshots="300", SimAttractorCount=str(len(st)),
                 SimAttractorFull=pct(st["ACC+AMY+AI+mPFC+MDT+VS"]))
        for tag, region in [("Acc", "ACC"), ("Amy", "AMY"), ("Ai", "AI"), ("Dlpfc", "dlPFC"), ("Vs", "VS")]:
            m["SimRest" + tag] = signed_pct(rest["change_pct"][region])
    if s2:
        rem, alone = s2["removed"], s2["alone"]
        others = [v["persist"] for k, v in rem.items() if k not in ("amy_excitability", "acc_excitability")]
        m.update(SimLesionTrials=str(s2["settings"]["trials"]), SimLesionSetTrials=str(s2["settings"]["trials_sets"]),
                 SimLesionFull=pct(s2["full"]["persist"]),
                 SimLesionNoAmy=pct(rem["amy_excitability"]["persist"]),
                 SimLesionNoAcc=pct(rem["acc_excitability"]["persist"]),
                 SimLesionOtherLo=pct(min(others)), SimLesionOtherHi=pct(max(others)),
                 SimLesionAloneAcc=pct(alone["acc_excitability"]["persist"]),
                 SimLesionAloneRest=pct(max(v["persist"] for k, v in alone.items() if k != "acc_excitability")),
                 SimLesionBothExcit=pct(s2["both_excitability"]), SimLesionNoExcit=pct(s2["without_both_excitability"]),
                 SimLesionPairMax=pct(s2["pairs_max"]), SimLesionTripleMax=pct(s2["triples_max"]),
                 SimLesionTriplesHalf=str(s2["triples_over_half"]),
                 SimLesionRewardWith=fmt(rem["amy_excitability"]["reward"]),
                 SimLesionRewardWithout=fmt(rem["reward"]["reward"]),
                 SimLesionRewardAlone=fmt(alone["reward"]["reward"]))
    if s3:
        su = s3["summary"]
        m.update(SimFcSeconds=fmt(su["seconds"], 0), SimFcScansHealthy=str(su["healthy_scans"]),
                 SimFcScansRest=str(su["rest_scans"]), SimFcScansState=str(su["state_scans"]),
                 SimFcScansQuiet=str(s3["MDD, rest, quiet scans"]["scans"]),
                 SimFcScansInside=str(s3["MDD, negative state"]["scans"]),
                 SimFcEntered=pct(su["mdd_entered"]), SimFcEnteredHealthy=pct(su["healthy_entered"]),
                 SimFcActiveTime=pct(su["mdd_rest_active_time"]),
                 SimFcRestDiffMax=fmt(su["rest_diff_max"]), SimFcRestDiffMean=fmt(su["rest_diff_mean"]),
                 SimFcScanSd=fmt(su["scan_sd"]), SimFcStateMin=fmt(su["state_min"]),
                 SimFcStateMean=fmt(su["state_mean"]))
        for tag, name in [("Healthy", "Healthy, rest"), ("Quiet", "MDD, rest, quiet scans"),
                          ("All", "MDD, rest, all scans"), ("State", "MDD, negative state")]:
            for pair_tag, pair in [("AccMpfc", "ACC-mPFC"), ("DlpfcAcc", "dlPFC-ACC"), ("DlpfcMpfc", "dlPFC-mPFC"),
                                   ("HpcMpfc", "HPC-mPFC"), ("AmyAcc", "AMY-ACC"), ("AiAcc", "AI-ACC")]:
                m[f"SimFc{tag}{pair_tag}"] = fmt(s3[name]["pairs"][pair])
    if s4:
        sc, sw = s4["scenarios"], s4["tms_sweep"]
        m.update(SimTxTrials=str(s4["settings"]["trials"]), SimTxTrapped=str(sc["none"]["trapped"]),
                 SimTxSweepTrials=str(s4["settings"]["sweep_trials"]))
        for tag, key in [("None", "none"), ("Ssri", "ssri"), ("Dbs", "dbs"), ("Tms", "tms"),
                         ("TmsPlast", "tms_plasticity"), ("Ket", "ketamine"), ("Cbt", "cbt"), ("CbtSsri", "cbt_ssri")]:
            r = sc[key]
            m[f"SimTx{tag}Left"] = pct(r["left_share"])
            m[f"SimTx{tag}Exit"] = fmt(r["exit_median_s"], 1) if r["exit_median_s"] is not None else "--"
            m[f"SimTx{tag}Retrap"] = pct(r["retrapped_share"]) if r["retrapped_share"] is not None else "--"
            m[f"SimTx{tag}End"] = pct(r["end_negative_share"])
            m[f"SimTx{tag}Peak"] = fmt(r["second_peak"])
        at = dict(zip(sw["factor"], zip(sw["bursts"], sw["no_bursts"])))
        m.update(SimTmsMdd=pct(at[0.5][0]), SimTmsHealthy=pct(at[1.0][0]), SimTmsTwo=pct(at[2.0][0]),
                 SimTmsTwoHalf=pct(at[2.5][0]), SimTmsThree=pct(at[3.0][0]),
                 SimTmsNoBurstMdd=pct(at[0.5][1]), SimTmsNoBurstTwoHalf=pct(at[2.5][1]))
    if s5:
        cue, dr = s5["cue"], s5["drugs"]
        m.update(SimCueTrials=str(s5["settings"]["cue_trials"]), SimDrugTrials=str(s5["settings"]["drug_trials"]),
                 SimDrugSeconds=fmt(s5["settings"]["drug_on"][1] - s5["settings"]["drug_on"][0], 0))
        for tag, name in [("Healthy", "Healthy"), ("Mdd", "MDD"), ("Cbt", "MDD after CBT-like training")]:
            m[f"SimCue{tag}"] = pct(cue[name]["plain"]["triggered"])
            m[f"SimCue{tag}Sup"] = pct(cue[name]["suppress"]["triggered"])
            m[f"SimCueHpc{tag}"] = fmt(cue[name]["plain"]["hpc"])
            m[f"SimCueHpc{tag}Sup"] = fmt(cue[name]["suppress"]["hpc"])
        for tag, name in [("Healthy", "Healthy"), ("HealthyPsi", "Healthy + psilocybin-like"), ("Mdd", "MDD"),
                          ("Psi", "MDD + psilocybin-like"), ("Ket", "MDD + ketamine-like")]:
            q = dr[name]
            m[f"SimDrug{tag}Acc"] = fmt(q["pairs"]["mPFC-ACC"])
            m[f"SimDrug{tag}Hpc"] = fmt(q["pairs"]["mPFC-HPC"])
            m[f"SimDrug{tag}Ai"] = fmt(q["pairs"]["mPFC-AI"])
            m[f"SimDrug{tag}Mean"] = fmt(q["mean_acc"])
            if q["recovered"] is not None:
                m[f"SimDrug{tag}Rec"] = pct(q["recovered"])
    if s6:
        m.update(SimRouteTrials=str(s6["settings"]["trials"]),
                 SimRouteMddAcc=fmt(s6["mdd_all"]["ACC"]), SimRouteMddMpfc=fmt(s6["mdd_all"]["mPFC"]),
                 SimRouteMddAmy=fmt(s6["mdd_all"]["AMY"]), SimRouteCutMpfc=fmt(s6["mdd_cut"]["mPFC"]),
                 SimRouteStrongAcc=fmt(s6["strong_all"]["ACC"]), SimRouteStrongMpfc=fmt(s6["strong_all"]["mPFC"]),
                 SimRouteStrongAmy=fmt(s6["strong_all"]["AMY"]),
                 SimRouteStrongCutMpfc=fmt(s6["strong_cut"]["mPFC"]), SimRouteViaAcc=pct(s6["via_acc_share"]),
                 SimRouteHpcMax=fmt(max(abs(s6[k]["HPC"]) for k in ("mdd_all", "mdd_cut", "strong_all", "strong_cut"))))
    return m


def write_macros():
    lines = ["% Generated by run_all.py. Do not edit."]
    lines += [f"\\newcommand{{\\{k}}}{{{v}}}" for k, v in macros().items()]
    lines.append(f"\\newcommand{{\\SimEdgeRows}}{{{edge_rows()}}}")
    (style.RES_DIR / "macros.tex").write_text("\n".join(lines) + "\n")
    print(len(lines) - 1, "macros")


def edge_rows():
    """Rows of the projection table (appendix): source, target, population reached, healthy and MDD weight."""
    import wc_mdd as m
    h, d = m.healthy(), m.mdd()
    rows = []
    for src, tgt, onto, _ in m.EDGES:
        key = "W" if onto == "E" else "V"
        a, b = h[key][m.IDX[tgt], m.IDX[src]], d[key][m.IDX[tgt], m.IDX[src]]
        mdd = f"{b:.2f}" if abs(a - b) < 1e-9 else f"\\textbf{{{b:.2f}}}"
        rows.append(f"{src} & {tgt} & {'$w$' if onto == 'E' else '$v$'} & {a:.2f} & {mdd}\\\\")
    return "%\n" + "\n".join(rows) + "%\n"


if __name__ == "__main__":
    if "--macros" not in sys.argv:
        for name in FIGURES + SIMS:
            print("running", name, flush=True)
            importlib.import_module(name).main()
    write_macros()
