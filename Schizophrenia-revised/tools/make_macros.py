"""Write macros.tex: one \\newcommand per number that the LaTeX reports (English and Persian) print.

    cd Schizophrenia-revised && ./py tools/make_macros.py

Every value is read from results/*.json (and two counts from data/README_ucla.md's source table are NOT
included: numbers that exist in no result file have no macro). Values are plain number text: a leading zero,
an ASCII minus for negative values, no plus sign, no thousands separator, no words. In the English report
\\num{} typesets them in math mode; the Persian report's \\num{} wraps them left to right.

Rules for names: <quantity><Model><Cohort>, then Lo / Hi (95% bootstrap interval over people), Wins (people
in whom the first model is better) or P (permutation p value). Cohort suffixes:
    Cobre      COBRE, all 114 regions, 5-fold cross-validation over people
    CobreCx    COBRE, the 100 cortical regions only
    Within     UCLA, 5-fold cross-validation over UCLA people
    Transfer   UCLA people scored with models fitted on COBRE only
    ScanA / ScanB   UCLA scanner 35343 / 35426
Macro names never change once LATEX_SHARED_READY exists; new ones may be added.
"""

import json
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
RES = ROOT / "results"
OUT = []          # (name, value, description)
SEEN = set()
DIGITS = {"1": "One", "2": "Two", "3": "Three", "4": "Four", "5": "Five", "6": "Six", "10": "Ten", "20": "Twenty",
          "40": "Forty"}


def load(name):
    return json.loads((RES / f"{name}.json").read_text())


def f(x, nd=4):
    s = f"{x:.{nd}f}"
    if float(s) == 0:
        s = s.lstrip("-")
    return s


def pval(p):
    return f(p, 4) if p < 0.001 else f(p, 3) if p < 0.1 else f(p, 2)


def add(name, value, desc):
    assert re.fullmatch(r"[A-Za-z]+", name), name
    assert name not in SEEN, name
    SEEN.add(name)
    OUT.append((name, str(value), desc))


def stat(name, d, desc, nd=4, wins=True):
    """mean with interval (and wins) of a bootstrap summary {mean, lo, hi, n, wins}."""
    add(name, f(d["mean"], nd), desc)
    add(name + "Lo", f(d["lo"], nd), "lower bound")
    add(name + "Hi", f(d["hi"], nd), "upper bound")
    if wins:
        add(name + "Wins", d["wins"], "people in whom it is positive")
        add(name + "N", d["n"], "people scored")


def test(name, d, desc, nd=4):
    """regression coefficient of the patient column with its permutation p value."""
    add(name, f(d["beta"], nd), desc)
    add(name + "P", pval(d["p"]), "permutation p")


def main():
    cb, cx, uc = load("controls_cobre"), load("controls_cobre100"), load("controls_ucla")
    rp = load("replication_ucla")
    tr = rp["transfer"]
    cohorts = (("Cobre", cb, "COBRE 114 regions"), ("CobreCx", cx, "COBRE cortex"), ("Within", uc, "UCLA within"))

    # ------------------------------------------------------------------ cohorts
    add("nPatCobre", cb["n_patient"], "COBRE patients")
    add("nConCobre", cb["n_control"], "COBRE controls")
    add("nCobre", cb["n_patient"] + cb["n_control"], "COBRE people")
    add("nPatUcla", uc["n_patient"], "UCLA patients (60-frame rule)")
    add("nConUcla", uc["n_control"], "UCLA controls")
    add("nUcla", uc["n_patient"] + uc["n_control"], "UCLA people")
    add("scanA", "35343", "serial number of UCLA scanner A")
    add("scanB", "35426", "serial number of UCLA scanner B")
    for tag, key in (("ScanA", "35343"), ("ScanB", "35426")):
        s = rp["cohort"]["by_scanner"][key]
        add("nPat" + tag, s["patient"], f"UCLA patients on scanner {key}")
        add("nCon" + tag, s["control"], f"UCLA controls on scanner {key}")
        add("n" + tag, s["patient"] + s["control"], f"UCLA people on scanner {key}")
    add("nRegCobre", cb["n_regions"], "regions in COBRE (cortex + deep)")
    add("nRegCx", cx["n_regions"], "cortical regions")
    add("nRegDeep", cb["n_regions"] - cx["n_regions"], "deep structures in COBRE")
    add("nPairs", cx["n_regions"] * (cx["n_regions"] - 1) // 2, "cortical region pairs")
    add("radiusMm", f(cb["radius_mm"], 0), "near/far radius in mm")
    add("tieMargin", f(cb["tie_margin"], 3), "tie margin of the frozen plan (R2)")
    for tag, src in (("Cobre", cb["person_level"]), ("Ucla", uc["person_level"])):
        add("framesPat" + tag, f(src["frames"]["patient"], 0), "mean kept frames, patients")
        add("framesCon" + tag, f(src["frames"]["control"], 0), "mean kept frames, controls")
        add("fdPat" + tag, f(src["fd"]["patient"], 2), "mean framewise displacement (mm), patients")
        add("fdCon" + tag, f(src["fd"]["control"], 2), "mean framewise displacement (mm), controls")
        add("gsAmpPat" + tag, f(src["gs_amp"]["patient"], 2), "global-signal amplitude, patients")
        add("gsAmpCon" + tag, f(src["gs_amp"]["control"], 2), "global-signal amplitude, controls")
    add("agePatUcla", f(rp["cohort"]["age"]["patient"], 1), "mean age, UCLA patients")
    add("ageConUcla", f(rp["cohort"]["age"]["control"], 1), "mean age, UCLA controls")

    # ------------------------------------------------------------------ R2 levels and gains over own history
    names = {"var2": "", "var_tuned": "Tuned", "gs": "Gs", "pc1": "PcOne", "pc3": "PcThree", "pc5": "PcFive",
             "pc10": "PcTen", "pc20": "PcTwenty", "pc40": "PcForty", "sep_tuned": "Sep", "near": "Near", "far": "Far"}
    label = {"var2": "VAR(2), ridge .05", "var_tuned": "tuned VAR(2)", "gs": "AR(2) + global signal",
             "pc1": "AR(2) + 1 component", "pc3": "AR(2) + 3 components", "pc5": "AR(2) + 5 components",
             "pc10": "AR(2) + 10 components", "pc20": "AR(2) + 20 components", "pc40": "AR(2) + 40 components",
             "sep_tuned": "tuned pooled (separable) model", "near": "AR(2) + regions nearer than 40 mm",
             "far": "AR(2) + regions farther than 40 mm"}
    for tag, d, what in cohorts:
        h = d["h1"]
        add("rsqAr" + tag, f(h["models"]["ar2"]["mean"], 3), f"AR(2) R2, {what}")
        add("rsqVar" + tag, f(h["models"]["var2"]["mean"], 3), f"VAR(2) R2, {what}")
        add("rsqArPat" + tag, f(h["models"]["ar2"]["patient"], 3), f"AR(2) R2 of patients, {what}")
        add("rsqArCon" + tag, f(h["models"]["ar2"]["control"], 3), f"AR(2) R2 of controls, {what}")
        for m, nm in names.items():
            stat("gain" + nm + tag, h["gain_over_ar2"][m], f"gain over AR(2): {label[m]}, {what}")
        add("gsShare" + tag, f(100 * d["verdict"]["global_signal_share_of_gain"], 1),
            f"global-signal gain as % of the tuned VAR gain, {what}")
        stat("tunedMinusPc" + tag, h["var_tuned_minus_pc_tuned"], f"tuned VAR minus tuned components, {what}")
        stat("tunedMinusSep" + tag, h["var_tuned_minus_sep_tuned"], f"tuned VAR minus tuned pooled model, {what}")
        stat("gainPat" + tag, h["gain_patient"], f"VAR(2) gain in patients, {what}")
        stat("gainCon" + tag, h["gain_control"], f"VAR(2) gain in controls, {what}")
        # longer own history (same frames for every order)
        lh = d["long_history"]
        add("rsqArSix" + tag, f(lh["models"]["ar6"]["mean"], 3), f"AR(6) R2 on the long-history frames, {what}")
        add("rsqArTwoLong" + tag, f(lh["models"]["ar2"]["mean"], 3), f"AR(2) R2 on the same frames, {what}")
        stat("sharedOverArSix" + tag, lh["shared_gain_at_order"]["6"], f"20 components added to AR(6), {what}")
        stat("sharedOverArTwo" + tag, lh["shared_gain_at_order"]["2"], f"20 components added to AR(2), {what}")
        stat("varMinusArSix" + tag, lh["var2_minus_ar_tuned"], f"VAR(2) minus tuned AR (order 6), {what}")
        # global signal regressed out first
        g = d["global_signal_regressed"]["gain_over_ar2"]
        stat("gainGsr" + tag, g["var2"], f"VAR(2) gain after global signal regression, {what}")
        stat("gainSepGsr" + tag, g["sep_tuned"], f"pooled-model gain after global signal regression, {what}")
        # direction of time
        ll = d["lead_lag"]
        v, a = ll["var"], ll["ar2"]
        fwd, rev = v["forward"] - a["forward"], v["reversed"] - a["forward"]
        add("fwdGain" + tag, f(fwd), f"forward fit minus AR(2), {what}")
        add("revGain" + tag, f(rev, 3), f"fit on time-reversed scans minus AR(2), {what}")
        stat("symGain" + tag, v["symmetric_minus_ar2"], f"direction-blind fit minus AR(2), {what}")
        stat("leadLag" + tag, v["forward_minus_symmetric"], f"forward minus direction-blind fit, {what}")
        sym = v["symmetric_minus_ar2"]["mean"]
        add("symShare" + tag, f(100 * sym / fwd, 0), f"% of the forward gain that is direction-blind, {what}")
        add("leadLagShare" + tag, f(100 - float(f(100 * sym / fwd, 0)), 0), f"% that needs the direction of time, {what}")
        add("leadLagGroupP" + tag, pval(ll["group_difference_in_lead_lag_gain"]["p"]),
            f"p of the group difference in lead-lag gain, {what}")
        pt = ll["pattern"]
        add("firstPairShare" + tag, f(100 * pt["share_first_pair"], 0), f"% of lead-lag in the first singular pair, {what}")
        add("splitHalfR" + tag, f(pt["split_half_r"]["mean"], 2), f"split-half r of the lead-lag matrix, {what}")
        add("patConR" + tag, f(pt["patient_control_r"], 2), f"patient v control r of the lead-lag matrix, {what}")
        for b, x in pt["lag_score_by_block"].items():
            add("lagScore" + b.capitalize() + tag, f(x, 3), f"mean lag score of block {b} (negative = leads), {what}")
        # forecast 4 s ahead
        h2 = d["h2"]
        add("rsqArFourSec" + tag, f(h2["models"]["ar2"]["mean"], 3), f"AR(2) R2 4 s ahead, {what}")
        stat("gainFourSec" + tag, h2["gain_over_ar2"]["var_tuned"], f"tuned VAR gain 4 s ahead, {what}")
        # person level
        pl = d["person_level"]
        r = pl["r2_ar2"]
        add("fcastD" + tag, f(r["d"], 2), f"Cohen d, patient v control AR(2) R2, {what}")
        test("fcastUnadj" + tag, r["unadjusted"], f"unadjusted patient-control difference in AR(2) R2, {what}", 3)
        test("fcastAdj" + tag, r["adjusted"], f"the same adjusted for age, sex, motion, frames (and scanner), {what}", 3)
        test("fcastAdjGs" + tag, r["adjusted_plus_gs"], f"the same with global-signal amplitude added, {what}", 3)
        test("fcastLowMotion" + tag, r["low_motion_half"], f"adjusted difference in the quieter half, {what}", 3)
        add("nPatLowMotion" + tag, r["low_motion_half"]["n_patient"], "patients in the quieter half")
        add("nConLowMotion" + tag, r["low_motion_half"]["n_control"], "controls in the quieter half")
        add("fcastMotionShare" + tag, f(100 * (1 - r["adjusted"]["beta"] / r["unadjusted"]["beta"]), 0),
            f"% of the unadjusted difference removed by adjustment, {what}")
        add("fcastCorrGs" + tag, f(r["corr"]["gs_amp"], 2), f"r of AR(2) R2 with global-signal amplitude, {what}")
        add("fcastCorrFd" + tag, f(r["corr"]["fd"], 2), f"r of AR(2) R2 with motion, {what}")
        add("fcastCorrFrames" + tag, f(r["corr"]["frames"], 2), f"r of AR(2) R2 with kept frames, {what}")
        add("pooledGainD" + tag, f(pl["gain_pooled"]["d"], 2), f"Cohen d of the pooled gain, {what}")
        test("pooledGainAdj" + tag, pl["gain_pooled"]["adjusted"], f"adjusted group difference in pooled gain, {what}")
        test("varGainUnadj" + tag, pl["gain_var"]["unadjusted"], f"unadjusted group difference in VAR gain, {what}")
        test("varGainAdj" + tag, pl["gain_var"]["adjusted"], f"adjusted group difference in VAR gain, {what}")
        add("pooledGainCorrFd" + tag, f(pl["gain_pooled"]["corr"]["fd"], 2), f"r of pooled gain with motion, {what}")
        add("pooledGainCorrFrames" + tag, f(pl["gain_pooled"]["corr"]["frames"], 2), f"r of pooled gain with frames, {what}")

    # UCLA inside each scanner (within-cohort folds)
    for tag, key in (("ScanA", "35343"), ("ScanB", "35426")):
        w = uc["person_level"]["r2_ar2"]["within_stratum"][key]
        test("fcast" + tag, w, f"adjusted patient-control difference in AR(2) R2 inside scanner {key}", 3)
        add("rsqArPat" + tag, f(w["patient"], 3), f"AR(2) R2 of patients on scanner {key}")
        add("rsqArCon" + tag, f(w["control"], 3), f"AR(2) R2 of controls on scanner {key}")

    # ------------------------------------------------------------------ transfer COBRE -> UCLA
    g = tr["gain_over_ar2"]
    add("rsqArTransfer", f(tr["models"]["ar2"]["all"]["mean"], 3), "AR(2) R2, COBRE model on UCLA people")
    add("rsqVarTransfer", f(tr["models"]["var2"]["all"]["mean"], 3), "VAR(2) R2, COBRE model on UCLA people")
    for m, nm in (("var2", ""), ("var_tuned", "Tuned"), ("gs", "Gs"), ("pc20", "PcTwenty"), ("sep_tuned", "Sep")):
        stat("gain" + nm + "Transfer", g[m]["all"], f"gain over AR(2): {label[m]}, transfer")
    stat("gainTransferScanA", g["var2"]["scanner_35343"], "VAR(2) gain, transfer, scanner 35343")
    stat("gainTransferScanB", g["var2"]["scanner_35426"], "VAR(2) gain, transfer, scanner 35426")
    stat("gainPatTransfer", g["var2"]["patient"], "VAR(2) gain, transfer, patients")
    stat("gainConTransfer", g["var2"]["control"], "VAR(2) gain, transfer, controls")
    add("gsShareTransfer", f(100 * g["gs"]["all"]["mean"] / g["var_tuned"]["all"]["mean"], 1),
        "global-signal gain as % of the tuned VAR gain, transfer")
    stat("tunedMinusSepTransfer", tr["var_tuned_minus_sep_tuned"], "tuned VAR minus pooled model, transfer")
    stat("tunedMinusPcTransfer", tr["var_tuned_minus_pc20"], "tuned VAR minus 20 components, transfer")
    stat("leadLagTransfer", tr["lead_lag_gain"]["all"], "forward minus direction-blind fit, transfer")
    stat("symGainTransfer", tr["symmetric_gain"]["all"], "direction-blind fit minus AR(2), transfer")
    gt = tr["group_tests"]
    add("fcastDTransfer", f(gt["r2_ar2"]["d"], 2), "Cohen d, patient v control AR(2) R2, transfer")
    test("fcastUnadjTransfer", gt["r2_ar2"]["unadjusted"], "unadjusted patient-control difference in AR(2) R2, transfer", 3)
    test("fcastAdjTransfer", gt["r2_ar2"]["adjusted"], "adjusted (age, sex, motion, frames, scanner), transfer", 3)
    test("pooledGainAdjTransfer", gt["gain_pooled"]["adjusted"], "adjusted group difference in pooled gain, transfer")
    test("varGainUnadjTransfer", gt["gain_var"]["unadjusted"], "unadjusted group difference in VAR gain, transfer", 3)
    test("varGainAdjTransfer", gt["gain_var"]["adjusted"], "adjusted group difference in VAR gain, transfer")
    test("leadLagGroupAdjTransfer", gt["lead_lag_gain"]["adjusted"], "adjusted group difference in lead-lag gain, transfer")

    # ------------------------------------------------------------------ lead-lag pattern across cohorts
    p = rp["pattern"]
    add("patternR", f(p["r"], 2), "r of COBRE and UCLA lead-lag matrices over region pairs")
    add("patternP", pval(p["p_perm"]), "its region-permutation p")
    add("patternNull", f(p["null_95"], 2), "95th percentile of the permutation null")
    add("patternRScanA", f(p["r_by_scanner"]["35343"], 2), "the same r, UCLA scanner 35343 only")
    add("patternRScanB", f(p["r_by_scanner"]["35426"], 2), "the same r, UCLA scanner 35426 only")
    add("patternRPat", f(p["r_patients"], 2), "the same r, UCLA patients only")
    add("patternRCon", f(p["r_controls"], 2), "the same r, UCLA controls only")
    add("lagScoreR", f(p["lag_score_r"], 2), "r of the 100 regional lag scores, COBRE v UCLA")

    # ------------------------------------------------------------------ thalamus
    tc, tu = load("thalamus_cobre"), load("thalamus_ucla")
    add("nPatThalUcla", tu["n_patient"], "patients in the UCLA release with the thalamus")
    add("nConThalUcla", tu["n_control"], "controls in that release")
    add("nRegThalUcla", tu["settings"]["n_regions"], "regions in that release")
    add("thalThreshold", f(tc["settings"]["threshold"], 1), "z threshold of the opposition state")
    add("thalSurrogates", tc["settings"]["n_surr"], "surrogates per person")
    add("thalPerms", tc["settings"]["n_perm"], "permutations per test")
    for ctag, d, test_key in (("Cobre", tc, "group"), ("Ucla", tu, "group")):
        for vtag, v in (("Raw", "raw"), ("Cen", "centred")):
            m = d["versions"][v]["measures"]
            x = m["r"][test_key]
            what = f"{ctag} {v}"
            add(f"thalRPat{vtag}{ctag}", f(x["mean_patient"], 2), f"thalamus-sensorimotor r, patients, {what}")
            add(f"thalRCon{vtag}{ctag}", f(x["mean_control"], 2), f"thalamus-sensorimotor r, controls, {what}")
            add(f"thalD{vtag}{ctag}", f(x["d"], 2), f"Cohen d of r, {what}")
            add(f"thalDLo{vtag}{ctag}", f(x["d_ci"][0], 2), "lower bound of d")
            add(f"thalDHi{vtag}{ctag}", f(x["d_ci"][1], 2), "upper bound of d")
            add(f"thalP{vtag}{ctag}", pval(x["p"]), f"permutation p of the group difference in r, {what}")
            for q, qn in (("occ", "Occ"), ("dwell", "Dwell")):
                y = m[q][test_key]
                nd = 3 if q == "occ" else 2
                add(f"thal{qn}Pat{vtag}{ctag}", f(y["mean_patient"], nd), f"{q} of the opposition state, patients, {what}")
                add(f"thal{qn}Con{vtag}{ctag}", f(y["mean_control"], nd), f"{q}, controls, {what}")
                add(f"thal{qn}P{vtag}{ctag}", pval(y["p"]), f"p of the group difference in {q}, {what}")
                e = m[f"{q}_excess_surr"][test_key]
                add(f"thal{qn}ExcessP{vtag}{ctag}", pval(e["p"]), f"p of the group difference in {q} excess over surrogates, {what}")
                add(f"thal{qn}ExcessD{vtag}{ctag}", f(e["d"], 2), f"d of that difference, {what}")
    for vtag, v in (("Raw", "raw"), ("Cen", "centred")):
        m = tu["versions"][v]["measures"]
        add(f"thalPScanner{vtag}Ucla", pval(m["r"]["group_stratum_covariate"]["p"]), f"p of r with scanner as covariate, UCLA {v}")
        add(f"thalDScanA{vtag}Ucla", f(m["r"]["within_stratum"]["35343"]["d"], 2), f"d of r inside scanner 35343, UCLA {v}")
        add(f"thalDScanB{vtag}Ucla", f(m["r"]["within_stratum"]["35426"]["d"], 2), f"d of r inside scanner 35426, UCLA {v}")
        add(f"thalOccExcessPScanner{vtag}Ucla", pval(m["occ_excess_surr"]["group_stratum_covariate"]["p"]),
            f"p of occupancy excess with scanner, UCLA {v}")
        add(f"thalDwellExcessPScanner{vtag}Ucla", pval(m["dwell_excess_surr"]["group_stratum_covariate"]["p"]),
            f"p of dwell excess with scanner, UCLA {v}")
    w = tu["versions"]["raw"]["measures"]["r"]["within_stratum"]
    add("nPatThalScanA", w["35343"]["n_patient"], "thalamus release: patients on scanner 35343")
    add("nConThalScanA", w["35343"]["n_control"], "thalamus release: controls on scanner 35343")
    add("nPatThalScanB", w["35426"]["n_patient"], "thalamus release: patients on scanner 35426")
    add("nConThalScanB", w["35426"]["n_control"], "thalamus release: controls on scanner 35426")
    gsg = tc["proxies"]["gs_amp"]["group"]
    add("thalGsAmpD", f(gsg["d"], 2), "Cohen d of global-signal amplitude, patients v controls, COBRE")
    add("thalGsAmpP", pval(gsg["p"]), "its permutation p")

    # ------------------------------------------------------------------ additions after the adversarial review
    # 4 s ahead (secondary outcome fixed in the plan) and person-level numbers the review asked to be reported
    for tag, d, what in cohorts:
        h2 = d["h2"]
        stat("gainVarFourSec" + tag, h2["gain_over_ar2"]["var2"], f"VAR(2) gain 4 s ahead, {what}")
        stat("gainPatFourSec" + tag, h2["gain_patient"], f"VAR(2) gain 4 s ahead, patients, {what}")
        stat("gainConFourSec" + tag, h2["gain_control"], f"VAR(2) gain 4 s ahead, controls, {what}")
        stat("tunedMinusSepFourSec" + tag, h2["var_tuned_minus_sep_tuned"], f"tuned VAR minus pooled model 4 s ahead, {what}")
        stat("tunedMinusPcFourSec" + tag, h2["var_tuned_minus_pc_tuned"], f"tuned VAR minus tuned components 4 s ahead, {what}")
        add("nLongHistory" + tag, d["long_history"]["var2_minus_ar_tuned"]["n"], f"people scored in the long-history analysis, {what}")
        pl = d["person_level"]
        add("varGainCorrFd" + tag, f(pl["gain_var"]["corr"]["fd"], 2), f"r of VAR gain with motion, {what}")
        add("varGainCorrFrames" + tag, f(pl["gain_var"]["corr"]["frames"], 2), f"r of VAR gain with kept frames, {what}")
        test("vmpAdj" + tag, pl["var_minus_pooled"]["adjusted"], f"adjusted group difference in tuned VAR minus pooled, {what}")
        test("vmpLowMotion" + tag, pl["var_minus_pooled"]["low_motion_half"], f"the same in the quieter half, {what}")
        rv = pl["r2_var2"]
        add("fcastVarD" + tag, f(rv["d"], 2), f"Cohen d, patient v control VAR(2) R2, {what}")
        test("fcastVarAdj" + tag, rv["adjusted"], f"adjusted patient-control difference in VAR(2) R2, {what}", 3)
        test("fcastVarAdjGs" + tag, rv["adjusted_plus_gs"], f"the same with global-signal amplitude added, {what}", 3)
        test("fcastVarLowMotion" + tag, rv["low_motion_half"], f"the same in the quieter half, {what}", 3)
    for tag, key in (("ScanA", "35343"), ("ScanB", "35426")):
        test("fcastVar" + tag, uc["person_level"]["r2_var2"]["within_stratum"][key],
             f"adjusted patient-control difference in VAR(2) R2 inside scanner {key}", 3)
    add("leadLagShareTransfer", f(100 * tr["lead_lag_gain"]["all"]["mean"] / g["var_tuned"]["all"]["mean"], 0),
        "% of the transfer gain (tuned VAR) that needs the direction of time")

    # post hoc supplement (supplement.py; every number here was added after the UCLA outcomes were seen)
    if (RES / "supplement_ucla.json").exists():
        sp = load("supplement_ucla")
        to = sp["transfer_group_tests"]["outcomes"]
        for key, nm, what in (("r2_ar2", "Fcast", "AR(2) R2"), ("r2_var2", "FcastVar", "VAR(2) R2"),
                              ("gain_var2", "VarGain", "VAR(2) gain"), ("gain_var_tuned", "TunedGain", "tuned VAR gain"),
                              ("gain_pooled", "PooledGain", "pooled gain")):
            o = to[key]
            nd = 3 if key.startswith("r2") else 4
            add(f"supp{nm}DTransfer", f(o["d"], 2), f"post hoc: Cohen d, {what}, transfer")
            for sub, snm, swhat in (("unadjusted", "Unadj", "unadjusted"), ("adjusted", "Adj", "adjusted"),
                                    ("adjusted_plus_gs", "AdjGs", "adjusted + global-signal amplitude"),
                                    ("low_motion_half", "LowMotion", "quieter half"),
                                    ("scanner_35343", "ScanA", "inside scanner 35343"),
                                    ("scanner_35426", "ScanB", "inside scanner 35426")):
                test(f"supp{nm}{snm}Transfer", o[sub], f"post hoc: patient minus control, {what}, transfer, {swhat}", nd)
        hb = sp["harder_baseline"]
        stat("suppHardGain", hb["cobre_var2_minus_ucla_ar2"]["all"], "post hoc: COBRE-fitted VAR(2) minus UCLA-fitted AR(2)")
        stat("suppHardGainPat", hb["cobre_var2_minus_ucla_ar2"]["patient"], "post hoc: the same, patients")
        stat("suppHardGainCon", hb["cobre_var2_minus_ucla_ar2"]["control"], "post hoc: the same, controls")
        stat("suppHardGainTuned", hb["cobre_var_tuned_minus_ucla_ar2"], "post hoc: COBRE-fitted tuned VAR minus UCLA-fitted AR(2)")
        h3 = sp["h3"]
        stat("suppTunedMinusPcTwentyWithin", h3["within_ucla"]["var_tuned_minus_pc20"],
             "post hoc: tuned VAR minus the pre-specified 20 components, UCLA within")
        stat("suppTunedMinusPcTwentyCobreCx", h3["within_cobre100"]["var_tuned_minus_pc20"],
             "post hoc: tuned VAR minus 20 components, COBRE cortex")
        gh = sp["ghost"]
        for gname, gt_ in (("Pat", "patient"), ("Con", "control")):
            c = gh["counts"][gt_]
            add("suppGhost" + gname, c["flagged"], f"post hoc: analysed UCLA {gt_}s with the ghost flag")
            add("suppGhostPct" + gname, f(100 * c["flagged"] / (c["flagged"] + c["not_flagged"]), 0), "as % of the group")
        test("suppFcastAdjGhost", gh["within_ucla_r2_ar2"]["adjusted_plus_ghost"],
             "post hoc: adjusted AR(2) R2 difference with the ghost flag as covariate, UCLA within", 3)
        test("suppVarGainAdjGhostTransfer", gh["transfer_gain_var2_adjusted_plus_ghost"],
             "post hoc: adjusted VAR gain difference with the ghost flag as covariate, transfer")
        md = sp["medication"]
        add("suppMedPat", md["at_least_one_named_medication"]["patient"]["yes"], "post hoc: analysed UCLA patients with a named medication")
        add("suppMedCon", md["at_least_one_named_medication"]["control"]["yes"], "post hoc: analysed UCLA controls with a named medication")
        add("suppAntipsyPat", md["at_least_one_antipsychotic"]["patient"]["yes"], "post hoc: analysed UCLA patients with a named antipsychotic")
        add("suppAntipsyCon", md["at_least_one_antipsychotic"]["control"]["yes"], "post hoc: analysed UCLA controls with a named antipsychotic")
        la = sp["low_autocorrelation"]
        add("suppLowAcN", la["n_flagged"], "post hoc: UCLA scans with median lag-1 autocorrelation below .2")
        add("suppLowAcPat", la["flagged_by_group"]["patient"], "of them patients")
        add("suppLowAcCon", la["flagged_by_group"]["control"], "of them controls")
        stat("suppGainNoLowAc", la["transfer_gain_var2"]["without_flagged"], "post hoc: transfer VAR(2) gain without those scans")
        test("suppFcastAdjNoLowAc", la["within_ucla_r2_ar2_adjusted"]["without_flagged"],
             "post hoc: adjusted AR(2) R2 difference without those scans, UCLA within", 3)
        test("suppFcastAdjNoLowAcTransfer", la["transfer_r2_ar2_adjusted_without_flagged"],
             "post hoc: adjusted AR(2) R2 difference without those scans, transfer", 3)
        test("suppVarGainAdjNoLowAcTransfer", la["transfer_gain_var2_adjusted_without_flagged"],
             "post hoc: adjusted VAR gain difference without those scans, transfer")
        ls = sp["lookahead_simulation"]
        add("suppSimArRsq", f(ls["confounds_regressed"]["ar2_r2"]["mean"], 3),
            "simulation: AR(2) R2 on white noise after whole-scan confound regression")
        add("suppSimArRsqNoReg", f(ls["no_regression"]["ar2_r2"]["mean"], 3), "simulation: the same without regression")
        add("suppSimGain", f(ls["confounds_regressed"]["var2_minus_ar2"]["mean"], 3),
            "simulation: VAR(2) minus AR(2) on white noise after regression")
        add("suppSimGainNoReg", f(ls["no_regression"]["var2_minus_ar2"]["mean"], 3), "simulation: the same without regression")

    # ------------------------------------------------------------------ mechanistic models (optional extension)
    try:
        sys.path.insert(0, str(Path(__file__).resolve().parent))
        import mech_macros
        mech_macros.add_all(add, stat, f, pval, load)
    except ImportError:
        pass

    lines = ["% Written by tools/make_macros.py from results/*.json. Do not edit: re-run the script.",
             "% Values are plain number text (ASCII minus, leading zero). Wrap them in \\num{} in running text.", "%"]
    width = max(len(n) for n, _, _ in OUT)
    lines += [f"% \\{n:<{width}}  {v:>8}  {d}" for n, v, d in OUT]
    lines += ["%", ""]
    lines += [f"\\newcommand{{\\{n}}}{{{v}}}" for n, v, _ in OUT]
    (ROOT / "macros.tex").write_text("\n".join(lines) + "\n")
    print(f"macros.tex: {len(OUT)} macros")


if __name__ == "__main__":
    main()
