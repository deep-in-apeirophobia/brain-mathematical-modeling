"""Reproduce every figure and JSON file and generate the numbers quoted in the report.

Run: cd simulations && nix-shell --run "python run_all.py"   (about 10 minutes)
Use --macros to regenerate only results/macros.tex from the existing JSON.
"""

import importlib
import json
import sys

import style

SIMS = ["sim1_circuit", "sim2_course", "sim3_sweep", "sim4_scans", "sim5_tasks", "sim6_tracking"]


def load(name):
    path = style.RES_DIR / f"{name}.json"
    return json.loads(path.read_text()) if path.exists() else None


def fmt(x, digits=2):
    text = f"{x:.{digits}f}"
    if float(text) == 0:
        text = text.lstrip("-")
    return text.replace("-", "\\ensuremath{-}")


def pct(x, digits=0):
    return f"{100 * x:.{digits}f}"


def tag(name):
    return {"healthy": "Healthy", "baseline": "Base", "euthymic": "Eu", "manic": "Man", "depressed": "Dep"}[name]


REG = {"Amy": "Amy", "Hub": "Hub", "VS": "Vs", "AI": "Ai", "SG": "Sg", "HIP": "Hip", "TH": "Th", "VTA": "Vta"}
EDGE = {"Hub-VS": "HubVs", "Hub-Amy": "HubAmy", "Hub-SG": "HubSg", "SG-Amy": "SgAmy", "VS-VTA": "VsVta",
        "AI-Hub": "AiHub"}


def macros():
    s1, s2, s3, s4, s5, s6 = (load(n) for n in SIMS)
    m = {}
    if s1:
        m.update(SimHrDrop=pct(s1["hr_drop"]), SimHvRise=pct(s1["hv_rise"]), SimAmyRise=pct(s1["amy_rise"]),
                 SimShareZero=pct(s1["share0"]), SimShareSix=pct(s1["share6"]),
                 SimVtaRestBd=fmt(s1["vta0_bd"]), SimVtaRestHealthy=fmt(s1["vta0_healthy"]),
                 SimVtaSOne=fmt(s1["vta_s1_at0"]), SimBaseVta=pct(s1["bd_rest_ratio"]["VTA"] - 1))
        for st, v in s1["states"].items():
            t = tag(st)
            m[f"Sim{t}M"], m[f"Sim{t}S"], m[f"Sim{t}Day"] = fmt(v["m"]), fmt(v["s"]), f"{v['day']:.0f}"
            for r, k in REG.items():
                m[f"Sim{t}{k}"] = fmt(v["ratio"][r], 1)
                m[f"Sim{t}{k}Drop"] = pct(1 - v["ratio"][r])
    if s2:
        st = s2["stats"]
        m.update(SimGcrit=fmt(s2["g_crit"]), SimPeriod=fmt(s2["period_at_crit"], 0),
                 SimRefManic=pct(st["manic"]), SimRefDep=pct(st["depressed"]), SimRefEp=fmt(st["episodes_per_year"], 1),
                 SimRefManLen=fmt(st["manic_len"], 0), SimRefDepLen=fmt(st["depressed_len"], 0),
                 SimLenRatio=fmt(s2["len_ratio"], 1), SimNManic=str(s2["n_manic"]), SimNDep=str(s2["n_depressed"]),
                 SimManThenDep=pct(s2["mania_then_depression"]), SimSMaxManic=fmt(s2["s_max_manic"]))
    if s3:
        m.update(SimRuns=str(s3["runs"]), SimGFirstDep=fmt(s3["g_first_depression"], 1),
                 SimHealthyManic=pct(s3["healthy"]["manic"]))
        for k, v in s3["changes"].items():
            t = {"none": "None", "g12": "Gl", "g20": "Gh", "tau_a": "Tau", "stress": "Stress", "events": "Events",
                 "insula": "Insula", "kappa": "Kappa", "vH": "Vh", "vT": "Vt"}[k]
            m[f"Sw{t}Man"], m[f"Sw{t}Dep"] = pct(v["manic"]), pct(v["depressed"])
            m[f"Sw{t}Ep"] = fmt(v["episodes_per_year"], 1)
            m[f"Sw{t}ManLen"], m[f"Sw{t}DepLen"] = fmt(v["manic_len"], 0), fmt(v["depressed_len"], 0)
        g = dict(zip(s3["g"], s3["sweep"]))
        m.update(SwGOneMan=pct(g[1.0]["manic"], 1), SwGPeakDep=pct(g[2.4]["depressed"]))
    if s4:
        m["SimScanSeeds"] = str(s4["seeds"])
        for st, v in s4["conditions"].items():
            for e, k in EDGE.items():
                m[f"Rest{tag(st)}{k}"] = fmt(v["mean"][e])
    if s5:
        m["SimTaskSeeds"] = str(s5["seeds"])
        for st, v in s5["conditions"].items():
            t = tag(st)
            m[f"Task{t}HubVs"] = fmt(v["hub_vs_reward"])
            for r in ("Amy", "AI", "Hub"):
                m[f"Face{t}{REG[r]}"] = fmt(v["faces_ratio"][r])
            for r in ("VS", "Hub", "AI"):
                m[f"Rew{t}{REG[r]}"] = fmt(v["reward_ratio"][r])
    if s6:
        c, sb, ld = s6["confusion"], s6["share_by_label"], s6["lead"]
        m.update(TrSessions=str(s6["sessions"]), TrWindows=f"{s6['windows']:,}", TrAcc=pct(s6["accuracy"]),
                 TrChance=pct(s6["chance"]), TrEuOk=pct(c[0][0]), TrManOk=pct(c[1][1]), TrDepOk=pct(c[2][2]),
                 TrEuAsDep=pct(c[0][2]), TrEuSg=pct(sb["euthymic"][2]), TrManRew=pct(sb["manic"][1]),
                 TrDepSg=pct(sb["depressed"][2]),
                 TrRewLeadA=pct(ld["manic"]["bins"][0]), TrRewLeadB=pct(ld["manic"]["bins"][1]),
                 TrSgLeadA=pct(ld["depressed"]["bins"][0]), TrSgLeadB=pct(ld["depressed"]["bins"][1]),
                 TrSgLeadC=pct(ld["depressed"]["bins"][2]),
                 TrRewBase=pct(s6["baseline"]["reward"]), TrSgBase=pct(s6["baseline"]["sgacc"]),
                 TrNManOn=str(ld["manic"]["n_onsets"]), TrNDepOn=str(ld["depressed"]["n_onsets"]),
                 TrNEu=str(s6["label_counts"]["euthymic"]), TrNMan=str(s6["label_counts"]["manic"]),
                 TrNDep=str(s6["label_counts"]["depressed"]))
        for name, k in (("Reward-captured", "Rew"), ("sgACC-dominant", "Sg"), ("Balanced", "Bal")):
            for e, ek in EDGE.items():
                m[f"Tr{k}{ek}"] = fmt(s6["centroids"][name][e])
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
