"""Reproduce every figure and JSON file and generate the numbers quoted in the report.

Run: cd simulations && nix-shell --run "python run_all.py"
Use --macros to regenerate only results/macros.tex from the existing JSON.
"""

import importlib
import json
import sys

import style

SIMS = ["sim1_loop", "sim2_days", "sim3_two_loops", "sim4_episode", "sim5_map", "sim6_rest"]


def load(name):
    path = style.RES_DIR / f"{name}.json"
    return json.loads(path.read_text()) if path.exists() else None


def fmt(x, digits=2):
    return f"{x:.{digits}f}".replace("-", "−")


def pct(x):
    return f"{100 * x:.0f}"


def macros():
    s1, s2, s3, s4, s5, s6 = (load(name) for name in SIMS)
    m = {}
    if s1:
        h, o = s1["healthy"], s1["ocd"]
        m.update(SimLoopRest=fmt(o["rest"]), SimLoopTip=fmt(o["tip"]), SimLoopLock=fmt(o["lock"]),
                 SimLoopEigRest=fmt(o["eig"][0]), SimLoopEigTip=fmt(o["eig"][1]), SimLoopEigLock=fmt(o["eig"][2]),
                 SimLoopSlopeTip=fmt(o["slope"][1], 1), SimLockedD=fmt(o["locked_D"]), SimLockedI=fmt(o["locked_I"]),
                 SimLockedG=fmt(o["locked_G"]), SimLockedT=fmt(o["locked_T"]), SimHealthyG=fmt(h["G"]),
                 SimHealthyPeakC=fmt(h["peak_C"]), SimHealthyRecovery=fmt(h["recovery_min"], 1),
                 SimHealthyBandLo=fmt(h["band"][0]), SimHealthyBandHi=fmt(h["band"][1]),
                 SimOcdBandLo=fmt(o["band"][0]), SimOcdBandHi=fmt(o["band"][1]),
                 SimBetaCrit=fmt(s1["beta_crit"]), SimContrast=fmt(s1["contrast"], 1),
                 SimMinCue=fmt(s1["min_cue"]), SimMinRitual=fmt(s1["min_ritual"]),
                 SimMostSensitive=max(s1["sensitivity"], key=lambda k: -s1["sensitivity"][k][0]).replace("_", ""),
                 SimLeastChange=fmt(min(v[0] for v in s1["sensitivity"].values())))
    if s2:
        d, a, st = s2["days"], s2["arms"], s2["settings"]
        m.update(SimHoursHealthy=fmt(d["healthy_hours"], 1), SimHoursOcd=fmt(d["ocd_hours"], 1),
                 SimRitualsHealthy=fmt(d["healthy_rituals"], 1), SimRitualsOcd=fmt(d["ocd_rituals"], 0),
                 SimPatients=str(st["patients"]), SimWeeks=str(st["weeks"]), SimSessions=str(st["sessions"]),
                 SimEffectSsri=fmt(st["effect"]["ssri"], 3), SimEffectErp=fmt(st["effect"]["erp"], 3),
                 SimEffectDbs=fmt(st["effect"]["dbs"], 3),
                 SimDbsOffHours=fmt(s2["dbs_off_hours"], 1), SimDbsBase=fmt(s2["dbs_base"], 1))
        for tag, arm in [("Untreated", "Untreated"), ("Ssri", "SSRI"), ("Erp", "ERP"), ("Combined", "SSRI + ERP"),
                         ("Dbs", "DBS")]:
            m["SimResp" + tag] = pct(a[arm]["response"])
            m["SimHours" + tag] = fmt(a[arm]["week12"], 1)
            m["SimRituals" + tag] = fmt(a[arm]["rituals12"], 0)
    if s3:
        for tag, case in zip(["Healthy", "Strong", "Weak", "Both"], s3["cases"]):
            m[f"SimCase{tag}PeakV"] = fmt(case["peak_V"])
            m[f"SimCase{tag}PeakS"] = fmt(case["peak_S"])
            m[f"SimCase{tag}EndV"] = fmt(case["end_V"])
            m[f"SimCase{tag}EndS"] = fmt(case["end_S"])
        m.update(SimTwoWeakestCue=fmt(s3["weakest_cue"]), SimTwoLockedShare=pct(s3["locked_share"]),
                 SimTwoCuesLocked=str(s3["cases"][3]["cues_that_lock"]), SimTwoWsv=fmt(s3["ocd_w_SV"], 1),
                 SimTwoEdgeLow=fmt(s3["edge_beta"]["0.0"]), SimTwoEdgeMid=fmt(s3["edge_beta"]["0.4"]),
                 SimTwoEdgeHigh=fmt(s3["edge_beta"]["0.6"]))
    if s4:
        t, n = s4["thresholds"], s4["noise"]
        m.update(SimResolveHealthy=fmt(s4["healthy"]["resolution"], 1), SimResolveOcd=fmt(s4["ocd"]["resolution"], 1),
                 SimResolveRatio=fmt(s4["ratio"], 1), SimMinIntrusion=fmt(t["min_intrusion"]),
                 SimMinIntrusionHandover=fmt(t["min_intrusion_handover"]), SimReliefSettled=fmt(t["relief_settled"]),
                 SimReliefSettledHandover=fmt(t["relief_settled_handover"]), SimReliefFirst=fmt(t["relief_first"]),
                 SimReliefLow=fmt(t["relief_low"]), SimReliefHigh=fmt(t["relief_high"]),
                 SimNoiseRuns=str(n["runs"]), SimNoiseSigma=fmt(n["sigma"]), SimNoiseT=fmt(n["t_end"], 0),
                 SimNoiseHealthyMedian=fmt(n["healthy_median"], 1), SimNoiseHealthyShare=pct(n["healthy_share"]),
                 SimNoiseNoRitualSettled=pct(n["no_ritual_settled"]), SimNoiseRitualSettled=pct(n["ritual_settled"]),
                 SimRitualsMedian=fmt(n["rituals_median"], 0), SimRitualsQlow=fmt(n["rituals_q25"], 0),
                 SimRitualsQhigh=fmt(n["rituals_q75"], 0), SimRitualsMean=fmt(n["rituals_mean"], 1),
                 SimSettleMedian=fmt(n["settle_median"], 0), SimSettleQlow=fmt(n["settle_q25"], 0),
                 SimSettleQhigh=fmt(n["settle_q75"], 0), SimFirstRitualEnds=pct(n["first_ritual_ends"]),
                 SimLaterRitualEnds=pct(n["later_ritual_ends"]), SimRitualEnds=pct(n["ritual_ends"]))
    if s5:
        r = s5["remove"]
        m.update(SimTrapShare=pct(s5["trap_share"]), SimStuckShare=pct(s5["stuck_share"]),
                 SimGammaMin=fmt(s5["gamma_min"], 1), SimHandoverLimitLow=fmt(s5["handover_limit_g8"], 1),
                 SimHandoverLimitHigh=fmt(s5["handover_limit_g11"], 1), SimGammaOnlyTraps=str(s5["gamma_only_traps"]),
                 SimRemoveGamma=fmt(r["gamma"]["value"], 1) if r["gamma"] else "--",
                 SimHopfGamma=fmt(s5["hopf_gamma"], 1),
                 SimRemoveKappa=fmt(r["kappa"]["value"], 1), SimRemoveCse=fmt(r["c_SE"]["value"], 1))
    if s6:
        st, c = s6["settings"], s6["conditions"]
        m.update(SimRestSubjects=str(st["subjects"]), SimRestSeconds=fmt(st["seconds"], 0), SimRestSigma=fmt(st["sigma"]),
                 SimRestTr=fmt(st["tr"], 0))
        for tag, name in [("Healthy", "Healthy-like"), ("Two", "Two changes"), ("Three", "Three changes")]:
            q = c[name]
            m.update({f"SimRest{tag}DmnSn": fmt(q["dmn_sn"]), f"SimRest{tag}DmnCen": fmt(q["dmn_cen"]),
                      f"SimRest{tag}SnCen": fmt(q["sn_cen"]), f"SimRest{tag}Rituals": fmt(q["rituals"], 1),
                      f"SimRest{tag}Bold": fmt(q["directed"]["bold"]), f"SimRest{tag}Neural": fmt(q["directed"]["neural"]),
                      f"SimRest{tag}Stuck": pct(q["stuck_share"])})
    return m


def write_macros():
    lines = ["% Generated by run_all.py. Do not edit."]
    lines += [f"\\newcommand{{\\{k}}}{{{v}}}" for k, v in macros().items()]
    (style.RES_DIR / "macros.tex").write_text("\n".join(lines) + "\n")
    print(len(lines) - 1, "macros")


if __name__ == "__main__":
    if "--macros" not in sys.argv:
        for name in SIMS:
            print("running", name, flush=True)
            importlib.import_module(name).main()
    write_macros()
