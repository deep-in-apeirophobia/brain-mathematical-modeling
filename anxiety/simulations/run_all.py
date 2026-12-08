"""Reproduce every figure and JSON file and generate the numbers quoted in the report.

Run: cd simulations && nix-shell --run "python run_all.py"   (about 15 minutes)
Use --macros to regenerate only results/macros.tex from the existing JSON.
"""

import importlib
import json
import sys

import numpy as np

import style
import wc_anx as m

SIMS = ["sim1_threat", "sim2_lesions", "sim3_safety", "sim4_connectivity", "sim5_treatments", "sim6_table",
        "sim6_stress"]
FIGURES = ["model_connectivity"]


def load(name):
    path = style.RES_DIR / f"{name}.json"
    return json.loads(path.read_text()) if path.exists() else None


def fmt(x, digits=2):
    text = f"{x:.{digits}f}"
    if float(text) == 0:
        text = text.lstrip("-")
    return text.replace("-", "\\ensuremath{-}")


def pct(x):
    return f"{100 * x:.0f}"


def signed_pct(x):
    return ("+" if x > 0 else "\\ensuremath{-}") + f"{abs(x):.0f}"


def edge_rows():
    """Two projections per table row: source, target, kind, healthy and anxiety weight."""
    H, A = m.healthy(), m.anxiety()
    cells = []
    for src, tgt, onto, _ in m.EDGES:
        key = "W" if onto == "E" else "V"
        h, a = H[key][m.IDX[tgt], m.IDX[src]], A[key][m.IDX[tgt], m.IDX[src]]
        av = f"\\textbf{{{a:.2f}}}" if abs(a - h) > 1e-9 else f"{a:.2f}"
        cells.append(f"{src} & {tgt} & ${'w' if onto == 'E' else 'v'}$ & {h:.2f} & {av}")
    half = (len(cells) + 1) // 2
    rows = []
    for i in range(half):
        right = cells[half + i] if half + i < len(cells) else "& & & &"
        rows.append(f"{cells[i]} & {right}\\\\")
    return "\n".join(rows)


def macros():
    s1, s2, s3, s4, s5, s6 = (load(n) for n in ("sim1_threat", "sim2_lesions", "sim3_safety", "sim4_connectivity",
                                                 "sim5_treatments", "sim6_stress"))
    M = {}
    if s1:
        cu, th, pa, re = s1["cue"], s1["threat"], s1["path"], s1["rest"]
        st, nf = th["anxiety"]["state"], th["anxiety"]["state_nf"]
        ch = re["change_pct"]
        ns = s1["noise_scan"]
        M.update(SimTrials=str(s1["settings"]["trials"]),
                 SimCueCeaH=fmt(cu["healthy"]["peak"]["CeA"]), SimCueCeaA=fmt(cu["anxiety"]["peak"]["CeA"]),
                 SimCueBnstH=fmt(cu["healthy"]["peak"]["BNST"]), SimCueBnstA=fmt(cu["anxiety"]["peak"]["BNST"]),
                 SimCueDaccH=fmt(cu["healthy"]["peak"]["dACC"]), SimCueDaccA=fmt(cu["anxiety"]["peak"]["dACC"]),
                 SimCuePersistH=pct(cu["healthy"]["persist"]), SimCuePersistA=pct(cu["anxiety"]["persist"]),
                 SimThreatBnstH=fmt(th["healthy"]["during"]["BNST"]), SimThreatBnstA=fmt(th["anxiety"]["during"]["BNST"]),
                 SimThreatAiH=fmt(th["healthy"]["during"]["AI"]), SimThreatAiA=fmt(th["anxiety"]["during"]["AI"]),
                 SimThreatCeaH=fmt(th["healthy"]["during"]["CeA"]), SimThreatCeaA=fmt(th["anxiety"]["during"]["CeA"]),
                 SimThreatBlaH=fmt(th["healthy"]["during"]["BLA"]), SimThreatBlaA=fmt(th["anxiety"]["during"]["BLA"]),
                 SimThreatDaccH=fmt(th["healthy"]["during"]["dACC"]),
                 SimThreatDaccA=fmt(th["anxiety"]["during"]["dACC"]),
                 SimPersistH=pct(th["healthy"]["persist"]), SimPersistA=pct(th["anxiety"]["persist"]),
                 SimStateBnst=fmt(st["BNST"]), SimStateLc=fmt(st["LC"]), SimStateAi=fmt(st["AI"]),
                 SimStateVmpfc=fmt(st["vmPFC"]), SimStateBla=fmt(st["BLA"]), SimStateDacc=fmt(st["dACC"]),
                 SimNfBnst=fmt(nf["BNST"]), SimNfLc=fmt(nf["LC"]), SimNfAi=fmt(nf["AI"]),
                 SimRestVmpfcH=fmt(re["healthy"]["mean"]["vmPFC"]),
                 SimLambdaCrit=fmt(pa["lambda_crit"]), SimLambdaHalf=fmt(pa["lambda_half"]),
                 SimRestLc=signed_pct(ch["LC"]), SimRestAi=signed_pct(ch["AI"]), SimRestBla=signed_pct(ch["BLA"]),
                 SimRestVmpfc=signed_pct(ch["vmPFC"]), SimRestBnst=signed_pct(ch["BNST"]),
                 SimRestDacc=signed_pct(ch["dACC"]), SimRestCea=signed_pct(ch["CeA"]),
                 SimRestHpc=signed_pct(ch["HPC"]),
                 SimSpontH=pct(re["healthy"]["entered"]), SimSpontA=pct(re["anxiety"]["entered"]),
                 SimNoisePersistLow=pct(ns["0.75"]["persist"]), SimNoisePersistHigh=pct(ns["1.25"]["persist"]),
                 SimNoiseEnterLow=pct(ns["0.75"]["entered"]), SimNoiseEnterMid=pct(ns["1.0"]["entered"]),
                 SimNoiseEnterHigh=pct(ns["1.25"]["entered"]))
    if s2:
        keys = s2["keys"]
        rm = dict(zip(keys, s2["removed"]["persist"]))
        cue_rm = dict(zip(keys, s2["removed"]["cue"]))
        cue_add = dict(zip(keys, s2["added"]["cue"]))
        trip = sorted(s2["triples"], key=lambda d: -d["persist"])
        M.update(SimLesionTrials=str(s2["settings"]["trials"]), SimLesionSetTrials=str(s2["settings"]["pair_trials"]),
                 SimLesionFull=pct(s2["full"]["persist"]),
                 SimLesionNoBnst=pct(rm["bnst"]), SimLesionNoInsula=pct(rm["insula"]),
                 SimLesionNoVmpfc=pct(rm["vmpfc"]), SimLesionNoLc=pct(rm["lc"]), SimLesionNoHpc=pct(rm["hpc"]),
                 SimLesionNoBla=pct(rm["bla"]), SimLesionNoDacc=pct(rm["dacc"]),
                 SimLesionAloneMax=pct(max(s2["added"]["persist"])),
                 SimLesionPairMax=pct(max(d["persist"] for d in s2["pairs"])),
                 SimLesionTriplesHalf=str(sum(d["persist"] >= 0.5 for d in trip)),
                 SimLesionTripleMax=pct(trip[0]["persist"]), SimLesionTripleSecond=pct(trip[1]["persist"]),
                 SimLesionCueFull=fmt(s2["full"]["cue"][0]), SimLesionCueHealthy=fmt(s2["full"]["cue"][1]),
                 SimLesionCueNoVmpfc=fmt(cue_rm["vmpfc"]), SimLesionCueAddVmpfc=fmt(cue_add["vmpfc"]),
                 SimLesionCueAddBla=fmt(cue_add["bla"]),
                 SimLcRestH=fmt(s2["full"]["lc"][1]), SimLcRestA=fmt(s2["full"]["lc"][0]))
    if s3:
        cues, amps = s3["cues"], s3["amps"]
        cH, cA = s3["cue"]["healthy"], s3["cue"]["anxiety"]
        tA = s3["threat"]["anxiety"]
        se, sv = s3["safety_end"], s3["survival"]
        i06, i15 = cues.index(0.6), cues.index(1.5)
        M.update(SimGenCueWeakH=fmt(cH[i06]), SimGenCueWeakA=fmt(cA[i06]),
                 SimGenCueStrongH=fmt(cH[i15]), SimGenCueStrongA=fmt(cA[i15]),
                 SimGenThreatMin=fmt(amps[0], 1), SimGenThreatMinPersist=pct(tA[0]),
                 SimGenThreatLow=pct(tA[amps.index(0.3)]), SimGenThreatHealthyMax=pct(max(s3["threat"]["healthy"])),
                 SimGenThreatRangeLo=pct(min(tA[1:])), SimGenThreatRangeHi=pct(max(tA[1:])),
                 SimSafeNone=pct(se["anxiety"][0]), SimSafeMax=pct(max(se["anxiety"])),
                 SimSafeIntactNone=pct(se["anxiety_vmpfc_intact"][0]),
                 SimSafeIntactMax=pct(max(se["anxiety_vmpfc_intact"])),
                 SimSafeMaxInput=fmt(s3["safety"][-1], 1),
                 SimLifeA=f"{sv['median_s'][0]:.0f}", SimLifeIntact=f"{sv['median_s'][1]:.0f}",
                 SimLifeStates=str(sv["n_states"]))
    if s4:
        c, p = s4["counts"], s4["pairs"]
        M.update(SimFcRestQuiet=str(c["rest_quiet"]), SimFcRestTotal=str(c["rest_total"]),
                 SimFcStateKept=str(c["state_stayed"]), SimFcStateTotal=str(c["state_total"]),
                 SimFcRestShare=pct(s4["rest_state_share"]), SimFcTrials=str(s4["settings"]["trials"]))
        for pair, name in (("AI-BLA", "AiBla"), ("AI-dACC", "AiDacc"), ("BLA-dACC", "BlaDacc"),
                           ("BLA-vmPFC", "BlaVmpfc"), ("BNST-vmPFC", "BnstVmpfc"), ("AI-BNST", "AiBnst"),
                           ("BNST-LC", "BnstLc")):
            M[f"SimFc{name}H"] = fmt(p[pair]["healthy"])
            M[f"SimFc{name}R"] = fmt(p[pair]["anxiety_rest"])
            M[f"SimFc{name}S"] = fmt(p[pair]["anxiety_state"])
    if s5:
        k = s5["keys"]
        for i, name in enumerate(("None", "Ssri", "Benzo", "Cbt", "Combo")):
            M[f"SimTx{name}"] = pct(s5["persist"][i])
            M[f"SimTx{name}End"] = pct(s5["ended"][i])
            M[f"SimTx{name}Cue"] = fmt(s5["cue"][i])
        M["SimTxHealthyCue"] = fmt(s5["cue"][len(k)])
        M["SimTxStates"] = str(s5["n_states"])
    if s6:
        g = s6["grid"]
        D, S = g["durations"], g["strengths"]
        sh = lambda s, d: pct(g["share"][S.index(s)][D.index(d)])
        co = s6["courses"]
        M.update(SimStressSeven=sh(0.8, 7), SimStressTwoWeeks=sh(0.8, 14), SimStressThreeWeeks=sh(0.8, 21),
                 SimStressWeakThree=sh(0.6, 21), SimStressWeakFour=sh(0.6, 28), SimStressWeakSix=sh(0.6, 42),
                 SimStressStrongSeven=sh(1.0, 7), SimStressStrongTwo=sh(1.0, 14),
                 SimStressNoYTwo=pct(g["share_no_y"][D.index(14)]), SimStressNoYThree=pct(g["share_no_y"][D.index(21)]),
                 SimHassleShare=pct(s6["hassles"]["share"]),
                 SimOnsetWeak=f"{s6['onset']['0.6']['median']:.0f}", SimOnsetMid=f"{s6['onset']['0.8']['median']:.0f}",
                 SimOnsetStrong=f"{s6['onset']['1.0']['median']:.0f}",
                 SimYEndStress=fmt(co["56"]["y_end_stress"]), SimYEight=fmt(co["56"]["y_8wk"]),
                 SimCourseTwoShare=pct(co["14"]["share_end"]),
                 SimLatePersistAnx=pct(co["56"]["persist_late_anx"]), SimLateLoadAnx=fmt(co["56"]["load_late_anx"]),
                 SimSubjects=str(s6["params"]["subjects"]))
        z = np.load(style.RES_DIR / "sim6_table.npz")
        M.update(SimTableLoadHealthy=fmt(z["load"][0, 0, 1]), SimTableLoadFull=fmt(z["load"][-1, 0, 1]),
                 SimTableLoadStress=fmt(z["load"][0, 0, 4]), SimTableTrials=str(int(z["trials"])))
    M["SimEdgeRows"] = edge_rows()
    M["SimEdgeCount"] = str(len(m.EDGES))
    lines = ["% Generated by simulations/run_all.py. Do not edit."]
    for key, val in M.items():
        lines.append(f"\\newcommand{{\\{key}}}{{{val}}}")
    (style.RES_DIR / "macros.tex").write_text("\n".join(lines) + "\n")
    print(f"{len(M)} macros written")


def main():
    if "--macros" not in sys.argv:
        for name in FIGURES + SIMS:
            print("running", name, flush=True)
            importlib.import_module(name).main()
    macros()


if __name__ == "__main__":
    main()
