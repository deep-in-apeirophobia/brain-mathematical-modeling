"""Write macros-results.tex: the numbers of sections 04 to 07 that macros.tex does not have.

    cd Schizophrenia-revised && ./py tools/make_macros_results.py

Same conventions as tools/make_macros.py: every value is read from results/*.json and is plain number text
(leading zero, ASCII minus, no plus sign, no thousands separator). Every name starts with \\x so it cannot
clash with macros.tex. Suffix Cx = the 100 cortical regions of COBRE; no suffix = all 114 regions.

Mechanistic models (results/mechanistic_cobre.json, mechanistic_cobre_cortex.json):
    \\xMech<Model><Q>    table of models. Q: Par (free parameters), Rsq, VsAr / VsVar (paired difference
                         with Lo, Hi, Wins)
    \\xNull<Model><Null><Q>   real connectome against a null. Q: N, P, Diff, DiffLo, DiffHi, Wins
    \\xDmf...            fit quality and parameters of the mean field model
    \\xSim...            gain inside the fitted model (simulation only)
    \\xObs...            observed patient minus control numbers the mechanisms are compared with
    \\xPc<Mechanism><Q>  one-parameter change. Q: Factor, DAr, DVar, DGain, Err, FcR, FcRLo, FcRHi, FcP,
                         FcMean, ThalSmn
Thalamus (results/thalamus_cobre.json, thalamus_ucla.json): \\xThal...
"""

import json
import math
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
RES = ROOT / "results"
OUT = []
SEEN = set()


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
    assert re.fullmatch(r"x[A-Za-z]+", name), name
    assert name not in SEEN, name
    SEEN.add(name)
    OUT.append((name, str(value), desc))


def stat(name, d, desc, nd=4):
    add(name, f(d["mean"], nd), desc)
    add(name + "Lo", f(d["lo"], nd), "lower bound")
    add(name + "Hi", f(d["hi"], nd), "upper bound")
    add(name + "Wins", d["wins"], "people in whom it is positive")


MODELS = {
    "AR(2)": "Ar",
    "VAR(2), ridge .05": "Var",
    "Own history + global signal": "Gs",
    "b1 global gain, raw connectome": "BoneRaw",
    "b2 regional gain, raw connectome": "BtwoRaw",
    "b1 global gain, norm connectome": "BoneNorm",
    "b2 regional gain, norm connectome": "BtwoNorm",
    "b3 connectome edges only": "Bthree",
    "b3 null mask: labels permuted (mean of 100)": "BthreePerm",
    "b3 null mask: random, same edges per region (mean of 100)": "BthreeRand",
    "b3 null mask: distance-matched (mean of 100)": "BthreeDist",
    "Dynamic mean field model": "Dmf",
    "Dynamic mean field model, own history only": "DmfOwn",
    "Dynamic mean field model, connectome labels permuted (mean of 9)": "DmfPerm",
}
NULLS = {"permuted_labels": "Perm", "distance_rank": "Dist", "distance_matched": "Dist",
         "random_same_degree": "Rand"}
MECHS = {
    "Global coupling G": "G",
    "Recurrent excitation, all regions": "Exc",
    "Recurrent excitation, association areas": "ExcAssoc",
    "Inhibition onto excitatory pool (J)": "Inh",
    "Excitatory drive to inhibitory pool": "DriveInh",
    "Local noise amplitude": "LocalNoise",
    "Shared drive kappa": "Kappa",
    "Measurement noise eta": "Eta",
    "Measurement noise added to the controls' data (no brain model)": "Noise",
}


def mechanistic(d, sfx, what):
    rows = {r["model"]: r for r in d["table"]}
    for model, tag in MODELS.items():
        r = rows[model]
        add(f"xMech{tag}Par{sfx}", r["params"], f"free parameters of {model}, {what}")
        add(f"xMech{tag}Rsq{sfx}", f(r["r2"], 3), f"held-out R2 of {model}, {what}")
        if tag != "Ar":
            stat(f"xMech{tag}VsAr{sfx}", r["vs_ar"], f"{model} minus AR(2), {what}")
        if tag != "Var":
            stat(f"xMech{tag}VsVar{sfx}", r["vs_var"], f"{model} minus VAR(2), {what}")
    var_gain = rows["VAR(2), ridge .05"]["vs_ar"]["mean"]
    add(f"xEdgeDensity{sfx}", f(100 * d["edge_density"], 0) if not sfx else
        f(100 * rows["b3 connectome edges only"]["params"] / rows["VAR(2), ridge .05"]["params"], 0),
        f"% of region pairs with a connectome edge (b3 coefficients as % of VAR(2) coefficients), {what}")
    for tag in ("Bthree", "BthreeRand", "BthreeDist"):
        model = next(m for m, t in MODELS.items() if t == tag)
        add(f"xMech{tag}Share{sfx}", f(100 * rows[model]["vs_ar"]["mean"] / var_gain, 0),
            f"gain of {model} as % of the VAR(2) gain, {what}")

    for model, nulls in d["nulls"].items():
        tag = MODELS[model]
        for null, x in nulls.items():
            nt = NULLS[null]
            if "n" in x:
                add(f"xNull{tag}{nt}N{sfx}", x["n"], f"number of {null} nulls for {model}, {what}")
                add(f"xNull{tag}{nt}P{sfx}", pval(x["p_one_sided"]), "one-sided p of the real connectome")
            stat(f"xNull{tag}{nt}Diff{sfx}", x["real_minus_null"], f"real minus {null} null, {model}, {what}")
    x = d["nulls"]["b3 connectome edges only"]["distance_matched"]["real_minus_null"]["mean"]
    add(f"xAnatomyShare{sfx}", f(100 * x / var_gain, 0),
        f"b3 real minus distance-matched mask as % of the VAR(2) gain, {what}")
    x = d["nulls"]["Dynamic mean field model"]["permuted_labels"]
    add(f"xDmfLossReal{sfx}", f(x["fit_loss_real"], 3), f"covariance loss of the mean field fit, {what}")
    add(f"xDmfLossNullLo{sfx}", f(min(x["fit_loss_null"]), 3), "smallest loss with a permuted connectome")
    add(f"xDmfLossNullHi{sfx}", f(max(x["fit_loss_null"]), 3), "largest loss with a permuted connectome")
    add(f"xDmfNullRsqLo{sfx}", f(min(x["null_means"]), 3), "smallest R2 with a permuted connectome")
    add(f"xDmfNullRsqHi{sfx}", f(max(x["null_means"]), 3), "largest R2 with a permuted connectome")
    add(f"xDmfNullBetter{sfx}", sum(v > x["real"] for v in x["null_means"]),
        "permuted connectomes that forecast better than the real one")

    dm = d["dmf"]
    add(f"xDmfPar{sfx}", dm["n_fitted"], f"fitted parameters of the mean field model, {what}")
    cf = dm["controls_fit"]
    add(f"xDmfRLagZero{sfx}", f(cf["r_lag0"], 2), f"model v data correlation over region pairs, lag 0, {what}")
    add(f"xDmfRLagOne{sfx}", f(cf["r_lag1"], 2), "the same at lag 1")
    add(f"xDmfAcOneModel{sfx}", f(cf["mean_autocorr_lag1"]["model"], 2), "mean lag-1 autocorrelation, model")
    add(f"xDmfAcOneData{sfx}", f(cf["mean_autocorr_lag1"]["data"], 2), "mean lag-1 autocorrelation, data")
    add(f"xDmfAcTwoModel{sfx}", f(cf["mean_autocorr_lag2"]["model"], 2), "mean lag-2 autocorrelation, model")
    add(f"xDmfAcTwoData{sfx}", f(cf["mean_autocorr_lag2"]["data"], 2), "mean lag-2 autocorrelation, data")
    tc = dm["slowest_time_constant_s"]
    add(f"xDmfSlowLo{sfx}", f(min(tc), 2), "slowest mode of the linearised model (s), smallest over folds")
    add(f"xDmfSlowHi{sfx}", f(max(tc), 2), "slowest mode (s), largest over folds")
    p = dm["params"]
    add(f"xDmfEtaCortex{sfx}", f(math.exp(p["log_eta_cortex"]["mean"]), 2),
        "fitted measurement noise variance of cortex as a share of mean signal variance")
    if "log_eta_deep" in p and not sfx:
        add(f"xDmfEtaDeep{sfx}", f(math.exp(p["log_eta_deep"]["mean"]), 2), "the same for deep structures")
    add(f"xDmfStretch{sfx}", f(math.exp(p["log_hrf_stretch"]["mean"]), 2), "fitted haemodynamic stretch")
    add(f"xDmfGLo{sfx}", f(p["G"]["min"], 2), "global coupling G, smallest over folds")
    add(f"xDmfGHi{sfx}", f(p["G"]["max"], 2), "global coupling G, largest over folds")
    add(f"xDmfGControls{sfx}", f(cf["params"]["G"], 2), "global coupling G, fit to all controls")

    g = dm["gain_in_model"]
    for tag, key, desc in (("", "fitted", "fitted model"), ("NoNoise", "measurement_noise_removed",
                                                              "measurement noise removed")):
        add(f"xSimAr{tag}{sfx}", f(g[key]["ar_c"], 3), f"simulation: own-history R2, {desc}, {what}")
        add(f"xSimVar{tag}{sfx}", f(g[key]["var_c"], 3), f"simulation: all-region R2, {desc}")
        add(f"xSimGain{tag}{sfx}", f(g[key]["var_c"] - g[key]["ar_c"], 4), f"simulation: gain, {desc}")
    add(f"xSimNotSeparable{sfx}", f(100 * g["lag1_not_separable"], 1),
        "simulation: lag-1 covariance minus rho C(0), % of its norm, noise removed")
    add(f"xSimAsymmetry{sfx}", f(100 * g["lag1_asymmetry"], 1), "simulation: asymmetry of lag-1 covariance, %")

    pc = d["patient_control"]
    o = pc["observed"]
    add(f"xObsArCon{sfx}", f(o["ar_c"], 3), f"observed AR(2) R2, controls, {what}")
    add(f"xObsVarCon{sfx}", f(o["var_c"], 3), "observed VAR(2) R2, controls")
    add(f"xObsGainCon{sfx}", f(o["var_c"] - o["ar_c"], 3), "observed VAR(2) gain, controls")
    add(f"xObsDAr{sfx}", f(o["d_ar"], 4), f"observed patient minus control AR(2) R2, {what}")
    add(f"xObsDVar{sfx}", f(o["d_var"], 4), "observed patient minus control VAR(2) R2")
    add(f"xObsDGain{sfx}", f(o["d_gain"], 4), "observed patient minus control gain")
    add(f"xObsPatShare{sfx}", f(100 * o["patient_frame_share"], 0), "% of frames that come from patients")
    fo = pc["fc_observed"]
    add(f"xObsFcMean{sfx}", f(fo["mean"], 3), "observed mean connectivity change (Fisher z)")
    add(f"xObsFcPairs{sfx}", len(fo["pairs"]), "network-block pairs in the connectivity test")
    if fo.get("thalamus_somatomotor") is not None:
        add(f"xObsThalSmn{sfx}", f(fo["thalamus_somatomotor"], 3), "observed thalamus-somatomotor change (z)")
        add(f"xObsThalSmnLo{sfx}", f(fo["thalamus_somatomotor_ci"][0], 3), "lower bound")
        add(f"xObsThalSmnHi{sfx}", f(fo["thalamus_somatomotor_ci"][1], 3), "upper bound")
        add(f"xObsThalSmnAdj{sfx}", f(fo["thalamus_somatomotor_adjusted"], 3), "the same adjusted for covariates")
    errs = []
    for mech, tag in MECHS.items():
        m = pc["mechanisms"][mech]
        add(f"xPc{tag}Factor{sfx}", f(m["factor"], 2), f"fitted factor: {mech}, {what}")
        add(f"xPc{tag}DAr{sfx}", f(m["d_ar"], 4), "predicted change of AR(2) R2")
        add(f"xPc{tag}DVar{sfx}", f(m["d_var"], 4), "predicted change of VAR(2) R2")
        add(f"xPc{tag}DGain{sfx}", f(m["d_gain"], 4), "predicted change of the gain")
        add(f"xPc{tag}Err{sfx}", f(m["fit_error"], 3), "fit error on the two numbers")
        add(f"xPc{tag}FcR{sfx}", f(m["fc_r"], 2), "correlation of predicted with observed connectivity change")
        add(f"xPc{tag}FcRLo{sfx}", f(m["fc_r_lo"], 2), "lower bound")
        add(f"xPc{tag}FcRHi{sfx}", f(m["fc_r_hi"], 2), "upper bound")
        add(f"xPc{tag}FcP{sfx}", pval(m["fc_r_perm_p"]), "its permutation p")
        add(f"xPc{tag}FcMean{sfx}", f(m["mean_fc_change"], 3), "predicted mean connectivity change (z)")
        if m.get("thalamus_somatomotor") is not None:
            add(f"xPc{tag}ThalSmn{sfx}", f(m["thalamus_somatomotor"], 3), "predicted thalamus-somatomotor change (z)")
        if tag not in ("Noise",):
            errs.append(m["fit_error"])
    add(f"xPcModelErrLo{sfx}", f(min(errs), 3), f"smallest fit error of a change inside the mean field model, {what}")
    add(f"xPcModelErrHi{sfx}", f(max(errs), 3), "largest fit error of a change inside the mean field model")
    bio = [pc["mechanisms"][k]["fit_error"] for k, t in MECHS.items() if t not in ("Noise", "Eta")]
    add(f"xPcBioErrLo{sfx}", f(min(bio), 3), f"smallest fit error of a biological one-parameter change, {what}")
    add(f"xPcBioErrHi{sfx}", f(max(bio), 3), "largest fit error of a biological one-parameter change")


def thalamus(t, ctag, what):
    s = t["settings"]
    add(f"xThalNTh{ctag}", s["n_thalamus"], f"thalamic regions, {what}")
    add(f"xThalNSm{ctag}", s["n_sensorimotor"], f"sensorimotor regions, {what}")
    for v, vtag in (("raw", "Raw"), ("centred", "Cen"), ("netcentred", "Net")):
        if v not in t["versions"]:
            continue
        ver = t["versions"][v]
        m = ver["measures"]
        w = f"{what} {v}"
        if vtag == "Net":
            x = m["r"]["group"]
            add(f"xThalRPat{vtag}{ctag}", f(x["mean_patient"], 2), f"thalamus-sensorimotor r, patients, {w}")
            add(f"xThalRCon{vtag}{ctag}", f(x["mean_control"], 2), f"thalamus-sensorimotor r, controls, {w}")
            add(f"xThalD{vtag}{ctag}", f(x["d"], 2), f"Cohen d of r, {w}")
            add(f"xThalP{vtag}{ctag}", pval(x["p"]), f"permutation p of the group difference in r, {w}")
            for q, qn in (("occ", "Occ"), ("dwell", "Dwell")):
                add(f"xThal{qn}ExcessP{vtag}{ctag}", pval(m[q + "_excess_surr"]["group"]["p"]),
                    f"p of the group difference in {q} excess over surrogates, {w}")
            continue
        add(f"xThalRzP{vtag}{ctag}", pval(m["r_z"]["group"]["p"]), f"p of the group difference in Fisher z of r, {w}")
        add(f"xThalRzGsP{vtag}{ctag}", pval(m["r_z"]["group_gs"]["p"]),
            f"the same with global-signal amplitude as covariate, {w}")
        for q, qn, scale, nd in (("occ", "Occ", 100, 1), ("dwell", "Dwell", 1, 2)):
            x = m[q]["group"]
            add(f"xThal{qn}Pat{vtag}{ctag}", f(scale * x["mean_patient"], nd),
                f"{q} ({'% of frames' if scale == 100 else 'frames'}), patients, {w}")
            add(f"xThal{qn}Con{vtag}{ctag}", f(scale * x["mean_control"], nd), f"{q}, controls, {w}")
            add(f"xThal{qn}Diff{vtag}{ctag}", f(scale * x["diff"], nd), f"{q}, patients minus controls, {w}")
            y = m[q + "_surr"]["group"]
            add(f"xThal{qn}SurrPat{vtag}{ctag}", f(scale * y["mean_patient"], nd),
                f"{q} expected from surrogates, patients, {w}")
            add(f"xThal{qn}SurrCon{vtag}{ctag}", f(scale * y["mean_control"], nd),
                f"{q} expected from surrogates, controls, {w}")
            add(f"xThal{qn}SurrDiff{vtag}{ctag}", f(scale * y["diff"], nd),
                f"{q} expected from surrogates, patients minus controls, {w}")
            e = m[q + "_excess_surr"]["group"]
            nde = nd + 1
            add(f"xThal{qn}ExcessDiff{vtag}{ctag}", f(scale * e["diff"], nde),
                f"{q} excess over surrogates, patients minus controls, {w}")
            add(f"xThal{qn}ExcessDiffLo{vtag}{ctag}", f(scale * e["diff_ci"][0], nde), "lower bound")
            add(f"xThal{qn}ExcessDiffHi{vtag}{ctag}", f(scale * e["diff_ci"][1], nde), "upper bound")
            z = ver["excess_vs_zero"][q + "_excess_surr"]["all"]
            add(f"xThal{qn}ExcessAll{vtag}{ctag}", f(scale * z["mean"], nde),
                f"{q} excess over surrogates, all people, {w}")
            add(f"xThal{qn}ExcessAllP{vtag}{ctag}", pval(z["p"]), "its sign-flip p")
        g = m["occ_gauss"]["group"]
        add(f"xThalOccGaussDiff{vtag}{ctag}", f(100 * g["diff"], 1),
            f"occupancy expected from a Gaussian with the person's r, patients minus controls, {w}")
        h = ver["halves"]["r_z"]["first"]
        add(f"xThalFirstHalfD{vtag}{ctag}", f(h["d"], 2), f"d of Fisher z of r in the first half of the scan, {w}")
        add(f"xThalFirstHalfP{vtag}{ctag}", pval(h["p"]), "its permutation p")
        dg = ver["halves"]["r_z"]["drift_group"]
        add(f"xThalDriftGroupP{vtag}{ctag}", pval(dg["p"]), f"p of the group difference in the drift of r_z, {w}")
        sh = ver["split_half"]
        add(f"xThalSplitR{vtag}{ctag}", f(100 * sh["r_z"]["share_both_halves_same_sign_as_full"], 0),
            f"% of 200 splits of people where both halves keep the sign of the r_z difference, {w}")
        add(f"xThalSplitOccExcess{vtag}{ctag}", f(100 * sh["occ_excess_surr"]["share_both_halves_same_sign_as_full"], 0),
            f"the same for the occupancy excess, {w}")
        pr = ver["proxy_corr"]["r_z"]["gs_amp"]["all"]
        add(f"xThalRzGsCorr{vtag}{ctag}", f(pr["r"], 2), f"r across people of r_z with global-signal amplitude, {w}")
    gs = t["proxies"]["gs_amp"]["group"]
    add(f"xThalGsAmpPat{ctag}", f(gs["mean_patient"], 2), f"global-signal amplitude, patients, {what}")
    add(f"xThalGsAmpCon{ctag}", f(gs["mean_control"], 2), f"global-signal amplitude, controls, {what}")
    dr = t["drop_rule"]
    add(f"xThalRuleOne{ctag}", "yes" if dr["i_no_group_difference_in_excess"] else "no",
        f"drop rule (i) triggered, {what} (word, not a number)")
    add(f"xThalRuleTwo{ctag}", "yes" if dr["ii_difference_only_after_centring"] else "no",
        f"drop rule (ii) triggered, {what} (word, not a number)")


def test(name, d, desc, nd=4):
    add(name, f(d["beta"], nd), desc)
    add(name + "P", pval(d["p"]), "permutation p")


def forecasting():
    """Secondary numbers of sections 04 and 05 that macros.tex does not have."""
    cohorts = (("Cobre", load("controls_cobre"), "COBRE 114 regions"),
               ("CobreCx", load("controls_cobre100"), "COBRE cortex"),
               ("Within", load("controls_ucla"), "UCLA within"))
    for tag, d, what in cohorts:
        h = d["h2"]
        stat(f"xFourSecVar{tag}", h["gain_over_ar2"]["var2"], f"VAR(2), ridge .05, gain over AR(2) 4 s ahead, {what}")
        stat(f"xFourSecSep{tag}", h["gain_over_ar2"]["sep_tuned"], f"tuned pooled model gain 4 s ahead, {what}")
        stat(f"xFourSecTunedMinusSep{tag}", h["var_tuned_minus_sep_tuned"],
             f"tuned VAR minus tuned pooled model 4 s ahead, {what}")
        stat(f"xFourSecTunedMinusPc{tag}", h["var_tuned_minus_pc_tuned"],
             f"tuned VAR minus tuned components 4 s ahead, {what}")
        ranks = sorted(set(d["h1"]["tuned"]["pc_rank"]))
        add(f"xPcRank{tag}", " or ".join(str(r) for r in ranks),
            f"number of components chosen by the inner folds at 2 s, {what} (may be two values)")
        pl = d["person_level"]
        add(f"xVarGainCorrFd{tag}", f(pl["gain_var"]["corr"]["fd"], 2), f"r of the VAR(2) gain with motion, {what}")
        add(f"xVarGainCorrFrames{tag}", f(pl["gain_var"]["corr"]["frames"], 2),
            f"r of the VAR(2) gain with kept frames, {what}")
        add(f"xVarGainCorrGs{tag}", f(pl["gain_var"]["corr"]["gs_amp"], 2),
            f"r of the VAR(2) gain with global-signal amplitude, {what}")
        add(f"xPooledGainCorrGs{tag}", f(pl["gain_pooled"]["corr"]["gs_amp"], 2),
            f"r of the pooled gain with global-signal amplitude, {what}")
        test(f"xVarMinusPooledAdj{tag}", pl["var_minus_pooled"]["adjusted"],
             f"adjusted group difference in tuned VAR minus pooled, {what}")
        test(f"xRsqVarAdj{tag}", pl["r2_var2"]["adjusted"], f"adjusted group difference in VAR(2) R2, {what}", 3)
        test(f"xRsqVarAdjGs{tag}", pl["r2_var2"]["adjusted_plus_gs"],
             f"the same with global-signal amplitude added, {what}", 3)
        test(f"xVarGainLowMotion{tag}", pl["gain_var"]["low_motion_half"],
             f"group difference in VAR(2) gain in the quieter half, {what}")
    pl = cohorts[2][1]["person_level"]
    for key, stag in (("35343", "ScanA"), ("35426", "ScanB")):
        for q, qn, what in (("gain_var", "VarGain", "VAR(2) gain"), ("gain_pooled", "PooledGain", "pooled gain"),
                            ("var_minus_pooled", "VarMinusPooled", "tuned VAR minus pooled")):
            s = pl[q]["within_stratum"][key]
            add(f"x{qn}Pat{stag}Within", f(s["patient"], 4), f"{what}, patients, UCLA within, scanner {key}")
            add(f"x{qn}Con{stag}Within", f(s["control"], 4), f"{what}, controls, UCLA within, scanner {key}")
            test(f"x{qn}{stag}Within", s, f"adjusted group difference in {what} inside scanner {key}, UCLA within")
    tr = load("replication_ucla")["transfer"]
    g = tr["gain_over_ar2"]["var2"]
    for key, stag in (("35343", "ScanA"), ("35426", "ScanB")):
        stat(f"xGainTransferPat{stag}", g[f"scanner_{key}_patient"], f"VAR(2) gain, transfer, patients on scanner {key}")
        stat(f"xGainTransferCon{stag}", g[f"scanner_{key}_control"], f"VAR(2) gain, transfer, controls on scanner {key}")
    add("xLeadLagShareTransfer", f(100 * tr["lead_lag_gain"]["all"]["mean"] / tr["gain_over_ar2"]["var_forward"]["all"]["mean"], 0),
        "% of the forward gain that needs the direction of time, transfer")
    add("xPooledGainDTransfer", f(tr["group_tests"]["gain_pooled"]["d"], 2), "Cohen d of the pooled gain, transfer")
    add("xVarGainDTransfer", f(tr["group_tests"]["gain_var"]["d"], 2), "Cohen d of the VAR(2) gain, transfer")


def supplement():
    """Post hoc numbers (results/supplement_ucla.json, written by supplement.py after the UCLA outcomes were seen)."""
    path = RES / "supplement_ucla.json"
    if not path.exists():
        return
    s = json.loads(path.read_text())
    hb = s["harder_baseline"]
    stat("xHardBase", hb["cobre_var2_minus_ucla_ar2"]["all"],
         "post hoc: COBRE-fitted VAR(2) minus UCLA-fitted AR(2), UCLA people")
    add("xHardBaseN", hb["cobre_var2_minus_ucla_ar2"]["all"]["n"], "people scored")
    stat("xHardBasePat", hb["cobre_var2_minus_ucla_ar2"]["patient"], "post hoc: the same, patients")
    stat("xHardBaseCon", hb["cobre_var2_minus_ucla_ar2"]["control"], "post hoc: the same, controls")
    stat("xHardBaseTuned", hb["cobre_var_tuned_minus_ucla_ar2"], "post hoc: COBRE-fitted tuned VAR minus UCLA-fitted AR(2)")
    h3 = s["h3"]
    stat("xTunedMinusPcTwentyWithin", h3["within_ucla"]["var_tuned_minus_pc20"],
         "post hoc: tuned VAR minus the pre-specified 20 components, UCLA within")
    stat("xTunedMinusPcTwentyCobreCx", h3["within_cobre100"]["var_tuned_minus_pc20"],
         "post hoc: tuned VAR minus 20 components, COBRE cortex")
    tg = s["transfer_group_tests"]["outcomes"]
    for key, tag, what, nd in (("r2_ar2", "Fcast", "AR(2) R2", 3), ("r2_var2", "RsqVar", "VAR(2) R2", 3),
                               ("gain_var2", "VarGain", "VAR(2) gain", 4),
                               ("gain_var_tuned", "TunedGain", "tuned VAR gain", 4),
                               ("gain_pooled", "PooledGain", "pooled gain", 4)):
        o = tg[key]
        for sub, stag, sw in (("adjusted", "Adj", "adjusted"), ("adjusted_plus_gs", "AdjGs", "adjusted + global-signal amplitude"),
                              ("low_motion_half", "LowMotion", "quieter half"), ("scanner_35343", "ScanA", "inside scanner 35343"),
                              ("scanner_35426", "ScanB", "inside scanner 35426")):
            test(f"x{tag}{stag}Transfer", o[sub], f"post hoc: group difference in {what}, transfer, {sw}", nd)
    g = s["ghost"]
    for grp, gt in (("patient", "Pat"), ("control", "Con")):
        c = g["counts"][grp]
        add(f"xGhost{gt}", c["flagged"], f"post hoc: UCLA {grp}s with the ghosting flag")
        add(f"xGhost{gt}Pct", f(100 * c["flagged"] / (c["flagged"] + c["not_flagged"]), 0), "as % of the group")
    test("xFcastAdjGhostWithin", g["within_ucla_r2_ar2"]["adjusted_plus_ghost"],
         "post hoc: adjusted group difference in AR(2) R2 with the ghost flag added, UCLA within", 3)
    la = s["low_autocorrelation"]
    add("xLowAcN", la["n_flagged"], "post hoc: UCLA scans with median lag-1 autocorrelation below 0.2")
    add("xLowAcPat", la["flagged_by_group"]["patient"], "of these, patients")
    add("xLowAcCon", la["flagged_by_group"]["control"], "of these, controls")
    stat("xGainTransferNoLowAc", la["transfer_gain_var2"]["without_flagged"],
         "post hoc: VAR(2) gain, transfer, without the low-autocorrelation scans")
    add("xGainTransferNoLowAcN", la["transfer_gain_var2"]["without_flagged"]["n"], "people scored")
    test("xFcastAdjNoLowAcWithin", la["within_ucla_r2_ar2_adjusted"]["without_flagged"],
         "post hoc: adjusted group difference in AR(2) R2 without those scans, UCLA within", 3)
    test("xFcastAdjNoLowAcTransfer", la["transfer_r2_ar2_adjusted_without_flagged"],
         "post hoc: the same, transfer", 3)
    lk = s["lookahead_simulation"]
    add("xLookaheadAr", f(lk["bias_from_regression"]["ar2_r2"], 3),
        "simulation, post hoc: AR(2) R2 that whole-scan confound regression creates on white noise")
    add("xLookaheadGain", f(lk["bias_from_regression"]["var2_minus_ar2"], 3),
        "simulation, post hoc: change of the VAR(2) gain on white noise caused by the regression")
    md = s["medication"]
    add("xMedPat", md["at_least_one_named_medication"]["patient"]["yes"], "post hoc: UCLA patients with a named medication")
    add("xMedCon", md["at_least_one_named_medication"]["control"]["yes"], "post hoc: UCLA controls with a named medication")

    # from the pre-specified result files, used next to the post hoc numbers
    uc = load("controls_ucla")["person_level"]
    test("xVarMinusPooledLowMotionWithin", uc["var_minus_pooled"]["low_motion_half"],
         "group difference in tuned VAR minus pooled, quieter half, UCLA within")
    test("xRsqVarLowMotionWithin", uc["r2_var2"]["low_motion_half"],
         "group difference in VAR(2) R2, quieter half, UCLA within", 3)
    for key, stag in (("35343", "ScanA"), ("35426", "ScanB")):
        test(f"xRsqVar{stag}Within", uc["r2_var2"]["within_stratum"][key],
             f"adjusted group difference in VAR(2) R2 inside scanner {key}, UCLA within", 3)
    for tag, name in (("Cobre", "controls_cobre"), ("CobreCx", "controls_cobre100"), ("Within", "controls_ucla")):
        h = load(name)["h2"]
        stat(f"xFourSecVarPat{tag}", h["gain_patient"], f"VAR(2) gain 4 s ahead, patients, {name}")
        stat(f"xFourSecVarCon{tag}", h["gain_control"], f"VAR(2) gain 4 s ahead, controls, {name}")


def main():
    forecasting()
    supplement()
    mechanistic(load("mechanistic_cobre"), "", "COBRE 114 regions")
    mechanistic(load("mechanistic_cobre_cortex"), "Cx", "COBRE cortex")
    thalamus(load("thalamus_cobre"), "Cobre", "COBRE")
    thalamus(load("thalamus_ucla"), "Ucla", "UCLA")

    width = max(len(n) for n, _, _ in OUT) + 1
    lines = ["% Written by tools/make_macros_results.py from results/*.json. Do not edit: re-run the script.",
             "% Values are plain number text (ASCII minus, leading zero). Names start with \\x.", "%"]
    for n, v, dsc in OUT:
        lines.append(f"% \\{n:<{width}} {v:>9}  {dsc}")
    lines.append("%")
    for n, v, _ in OUT:
        lines.append(f"\\newcommand{{\\{n}}}{{{v}}}")
    (ROOT / "macros-results.tex").write_text("\n".join(lines) + "\n")
    print(f"{len(OUT)} macros written to macros-results.tex")


if __name__ == "__main__":
    main()
