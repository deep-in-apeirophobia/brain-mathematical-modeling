"""Reproduce every figure and JSON file and generate the numbers quoted in the report.

Run: cd simulations && nix-shell --run "python run_all.py"   (about 10 minutes)
Use --macros to regenerate only results/macros.tex from the existing JSON.
"""

import importlib
import json
import sys

import style

SIMS = ["sim1_latch", "sim2_behaviour", "sim3_neurons", "sim4_latent", "sim5_kernels", "sim6_latch_perturb"]
RESULTS = {"sim6_latch_perturb": "sim6_latch"}


def load(name):
    path = style.RES_DIR / f"{RESULTS.get(name, name)}.json"
    return json.loads(path.read_text()) if path.exists() else None


def fmt(x, digits=2):
    text = f"{x:.{digits}f}"
    if float(text) == 0:
        text = text.lstrip("-")
    return text.replace("-", "\\ensuremath{-}")


def pct(x, digits=0):
    return fmt(100 * x, digits)


def ms(x):
    return f"{1000 * x:.0f}"


def macros():
    s1, s2, s3, s4, s5, s6 = (load(n) for n in SIMS)
    m = {}
    if s1:
        m.update(SimIgnSharp=fmt(s1["ign_sharp"]), SimIgnSoft=fmt(s1["ign_soft"]),
                 SimIgnOffSharp=fmt(s1["ign_offset_sharp"]), SimIgnOffSoft=fmt(s1["ign_offset_soft"]),
                 SimHzSlopeSharp=fmt(s1["hazard_slope_sharp"], 0), SimHzSlopeSoft=fmt(s1["hazard_slope_soft"], 1),
                 SimHzThetaSharp=fmt(s1["hazard_at_theta_sharp"]), SimHzThetaSoft=fmt(s1["hazard_at_theta_soft"]),
                 SimFracClick=pct(s1["frac_click"]), SimVarClick=fmt(s1["var_click"], 1),
                 SimVarNet=fmt(s1["var_net"]))
        hz = s1["hazard_sharp"]
        low = [h["hazard"] for h in hz if h["k1"] <= 1.0 + 1e-9]
        m["SimHzFloor"] = fmt(sum(low) / len(low), 3)
        top = [h["hazard"] for h in hz if h["k1"] >= 1.9]
        m["SimHzMax"] = fmt(sum(top) / len(top), 0)
    if s2:
        b = {row["gamma"]: row for row in s2["beh"]}
        for g, tag in [(-3.0, "MThree"), (-1.5, "MOne"), (-0.5, "MHalf"), (0.5, "Half"), (1.5, "One"), (3.0, "Three")]:
            m[f"SimP{tag}"] = fmt(b[g]["p_right"])
            m[f"SimRt{tag}"] = fmt(b[g]["rt"])
        m.update(SimRtMin=fmt(s2["rt_min"]), SimRtMax=fmt(s2["rt_max"]), SimAccHalf=pct(s2["acc"]["0.5"]),
                 SimAccOne=pct(s2["acc"]["1.5"]), SimAccThree=pct(s2["acc"]["3.0"]),
                 SimRtCorrWeak=fmt(s2["rt_corr_weak"]), SimRtErrWeak=fmt(s2["rt_err_weak"]),
                 SimNoResp=pct(s2["no_resp"], 1), SimFracPrem=pct(s2["frac_prem"], 1), SimAccPrem=pct(s2["acc_prem"]),
                 SimAccRest=pct(s2["acc_rest"]), SimPremEarly=pct(s2["prem_by_t"][0], 1),
                 SimPremLate=pct(s2["prem_by_t"][2], 1), SimAccEarly=pct(s2["acc_by_t"][0]),
                 SimAccLate=pct(s2["acc_by_t"][2]), SimKOneMean=fmt(s2["k1_commit_mean"]),
                 SimKOneSd=fmt(s2["k1_commit_sd"]), SimLogSlope=fmt(s2["logistic_slope"]),
                 SimNTrials=f"{s2['n_trials']:,}".replace(",", "{,}"))
    if s3:
        m.update(SimNSel=str(s3["n_selective"]), SimNSelRamp=str(s3["n_ramp_type_sel"]),
                 SimNSelStep=str(s3["n_step_type_sel"]), SimStepFrac=pct(s3["frac_step"]),
                 SimStepFracRamp=pct(s3["frac_step_ramp_type"]), SimStepFracStep=pct(s3["frac_step_step_type"]),
                 SimStepPreFrac=pct(s3["frac_step_pre"]), SimStepPreRamp=pct(s3["frac_step_pre_ramp_type"]),
                 SimStepPreStep=pct(s3["frac_step_pre_step_type"]), SimRiseRamp=fmt(s3["rise_ramp"]),
                 SimRiseStep=fmt(s3["rise_step"]), SimStepJump=fmt(s3["step_jump"], 0),
                 SimMaxRamp=fmt(s3["max_rate_ramp"], 0), SimMaxStep=fmt(s3["max_rate_step"], 0),
                 SimBaseRate=fmt(s3["base_rate"], 1), SimNeurTrials=str(s3["n_trials"]))
    if s4:
        m.update(SimFracLatched=pct(s4["frac_latched"]), SimAngleSpk=fmt(s4["angle_spikes"], 0),
                 SimAngleRate=fmt(s4["angle_rates"], 0), SimUcMTwo=fmt(s4["load"]["uc_m2"]),
                 SimUcMOne=fmt(s4["load"]["uc_m1"]), SimUinMOne=fmt(s4["load"]["uin_m1"]),
                 SimUinMTwo=fmt(s4["load"]["uin_m2"]), SimNtcHit=pct(s4["nTc_hit"], 1),
                 SimNtcFalse=pct(s4["nTc_false"]), SimNtcErr=ms(s4["nTc_median_abs_err"]),
                 SimNtcBias=ms(s4["nTc_mean_err"]), SimNtcCorr=fmt(s4["nTc_corr"]),
                 SimLatchMed=fmt(s4["latch_median"]), SimLatchQTen=fmt(s4["latch_q10"]),
                 SimLatchQNinety=fmt(s4["latch_q90"]), SimAccLatched=pct(s4["acc_latched"]),
                 SimAccUnlatched=pct(s4["acc_unlatched"]))
    if s5:
        m.update(SimPeakLatch=ms(-s5["peak_latch"]), SimPeakResp=ms(-s5["peak_resp"]),
                 SimPreLatch=fmt(s5["pre_latch"], 1), SimPostLatch=fmt(s5["post_latch"], 1),
                 SimEarly=fmt(s5["early"], 1), SimLate=fmt(s5["late"], 1), SimEarlyCtrl=fmt(s5["early_ctrl"], 1),
                 SimLateCtrl=fmt(s5["late_ctrl"], 1), SimLateRatio=pct(s5["late_over_early"]),
                 SimLateRatioCtrl=pct(s5["late_over_early_ctrl"]), 
                 SimAccFixed=pct(s5["acc_fixed"]), SimPreNtc=fmt(s5["pre_nTc"], 1),
                 SimPostNtc=fmt(s5["post_nTc"], 1), SimPostTrue=fmt(s5["post_true"], 1),
                 SimAccFixedWeak=pct(s5["acc_fixed_weak"], 1), SimAccCtrlWeak=pct(s5["acc_ctrl"], 1),
                 SimFracLatchedWeak=pct(s5["frac_latched_weak"]))
    if s6:
        rows = {r["beta"]: r for r in s6["rows"]}
        for b, tag in [(1.5, "OneHalf"), (2.5, "TwoHalf"), (12, "Twelve"), (24, "TwentyFour")]:
            m[f"SimSdGiven{tag}"] = fmt(rows[b]["given"]["sd"])
            m[f"SimSdMatched{tag}"] = fmt(rows[b]["matched"]["sd"])
            m[f"SimMeanGiven{tag}"] = fmt(rows[b]["given"]["mean"])
            m[f"SimAccMatched{tag}"] = pct(rows[b]["matched"]["acc_weak"])
            m[f"SimRtMatched{tag}"] = fmt(rows[b]["matched"]["rt"])
            m[f"SimPremMatched{tag}"] = pct(rows[b]["matched"]["prem"])
            m[f"SimThetaMatched{tag}"] = fmt(rows[b]["theta_matched"])
        m.update(SimInvC=fmt(s6["c_inv"]), SimFloor=fmt(s6["floor"]), SimInvDev=pct(s6["max_rel_dev"]))
        pert = {p["bias"]: p for p in s6["pert"]}
        for b, tag in [(-3.0, "Inh"), (-1.5, "InhHalf"), (0.0, "Ctl"), (1.5, "Exc")]:
            p = pert[b]
            m[f"SimPert{tag}Xz"] = fmt(p["x0"])
            m[f"SimPert{tag}RtL"] = fmt(p["rt_left_weak"])
            m[f"SimPert{tag}RtR"] = fmt(p["rt_right_weak"])
            m[f"SimPert{tag}KL"] = fmt(p["k1_left"])
            m[f"SimPert{tag}KR"] = fmt(p["k1_right"])
            m[f"SimPert{tag}Slope"] = fmt(p["slope"])
    lines = ["% Generated by simulations/run_all.py. Do not edit."]
    lines += [f"\\newcommand{{\\{k}}}{{{v}}}" for k, v in sorted(m.items())]
    (style.RES_DIR / "macros.tex").write_text("\n".join(lines) + "\n")
    print(f"{len(m)} macros written")


if __name__ == "__main__":
    if "--macros" not in sys.argv:
        for name in SIMS:
            print("==", name, flush=True)
            importlib.import_module(name).main()
    macros()
