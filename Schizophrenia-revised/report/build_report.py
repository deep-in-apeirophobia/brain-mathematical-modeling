"""Build the standalone interactive HTML report from the result files.

    ./py report/build_report.py        writes report/index.html

Every number on the page is read from results/*.json or results/leadlag_*.npy. Only group-level aggregates are
embedded: no participant-level rows.
"""

import json
import shutil
from pathlib import Path

import numpy as np

import sys
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import core as K  # noqa: E402

R = K.RESULTS
THEME = Path(__file__).with_name("theme.css")


def load(name):
    return json.loads((R / name).read_text())


LABEL = dict(gs="Own history + global signal", pc1="+ 1 shared component", pc3="+ 3 shared components",
             pc5="+ 5 shared components", pc10="+ 10 shared components", pc20="+ 20 shared components",
             pc40="+ 40 shared components", near="+ regions nearer than 40 mm", far="+ regions farther than 40 mm",
             sep_tuned="Pooled model (one lag profile)", var2="All regions, VAR(2), ridge .05",
             var_tuned="All regions, VAR(2), tuned ridge")
ORDER = ["gs", "pc1", "pc3", "pc5", "pc10", "pc20", "pc40", "near", "far", "sep_tuned", "var2", "var_tuned"]
KIND = dict(gs="shared", pc1="shared", pc3="shared", pc5="shared", pc10="shared", pc20="shared", pc40="shared",
            near="space", far="space", sep_tuned="pooled", var2="free", var_tuned="free")


def ci(v):
    return dict(mean=v["mean"], lo=v["lo"], hi=v["hi"], wins=v.get("wins"), n=v.get("n"))


def ladder_within(res, h):
    g = res[h]["gain_over_ar2"]
    return dict(base=res[h]["models"]["ar2"]["mean"], frames=res[h]["frames"],
                rows=[dict(key=k, label=LABEL[k], kind=KIND[k], **ci(g[k])) for k in ORDER if k in g])


def ladder_transfer(t):
    g = t["gain_over_ar2"]
    return dict(base=t["models"]["ar2"]["all"]["mean"], frames=None,
                rows=[dict(key=k, label=LABEL[k], kind=KIND[k], **ci(g[k]["all"])) for k in ORDER if k in g])


def group_rows(pl, key):
    """Patient minus control, as coefficient with a normal-theory interval from the t value."""
    r = pl[key]

    def row(label, o, note=""):
        se = abs(o["beta"] / o["t"]) if o["t"] else 0
        return dict(label=label, mean=o["beta"], lo=o["beta"] - 1.98 * se, hi=o["beta"] + 1.98 * se, p=o["p"], n=o.get("n"), note=note)

    rows = [row("Unadjusted", r["unadjusted"]), row("Adjusted: age, sex, motion, frames" + (", scanner" if "within_stratum" in r else ""), r["adjusted"]),
            row("Adjusted + global-signal amplitude", r["adjusted_plus_gs"]),
            row("Quieter half of the cohort", r["low_motion_half"], f"{r['low_motion_half']['n_patient']} patients, {r['low_motion_half']['n_control']} controls")]
    for u, w in r.get("within_stratum", {}).items():
        if not w.get("too_few"):
            rows.append(row(f"Inside scanner {u}", w, f"{w['n_patient']} patients, {w['n_control']} controls"))
    return dict(d=r["d"], rows=rows)


def thal_rows(res):
    out = []
    names = dict(r_z="Thalamus-sensorimotor correlation (Fisher z)", occ="Opposition occupancy", dwell="Opposition dwell",
                 occ_excess_surr="Excess occupancy over surrogates", dwell_excess_surr="Excess dwell over surrogates")
    for ver in ("raw", "centred"):
        if ver not in res["versions"]:
            continue
        for k, lab in names.items():
            e = res["versions"][ver]["measures"][k]
            g = e.get("group_stratum_covariate", e["group"])
            g0 = e["group"]
            out.append(dict(version=ver, key=k, label=lab, mean=g0["d"], lo=g0["d_ci"][0], hi=g0["d_ci"][1], p=g["p"],
                            control=g0["mean_control"], patient=g0["mean_patient"]))
    rr = {ver: dict(control=res["versions"][ver]["measures"]["r"]["group"]["mean_control"],
                    patient=res["versions"][ver]["measures"]["r"]["group"]["mean_patient"]) for ver in res["versions"]}
    rcov = {ver: dict(p=res["versions"][ver]["measures"]["r"].get("group_stratum_covariate", res["versions"][ver]["measures"]["r"]["group"])["p"])
            for ver in res["versions"]}
    return dict(rows=out, r=rr, rcov=rcov, n_patient=res["n_patient"], n_control=res["n_control"])


def _f(v, k=3):
    """Signed number without a leading zero, as the rest of the page prints them."""
    s = f"{v:+.{k}f}".replace("-", "−")
    return s.replace("0.", ".", 1)


def _u(v, k=3):
    return f"{v:.{k}f}".replace("0.", ".", 1).replace("-", "−")


NULL_NAME = dict(permuted_labels="region labels permuted", random_same_degree="random edges, same number per region",
                 distance_matched="random edges matched for distance")
MECH_NOTE = {
    "Global coupling G": "predicts a smaller gain and a connectivity drop about three times the observed one",
    "Recurrent excitation, all regions": "predicts a smaller gain; wrong thalamic sign",
    "Recurrent excitation, association areas": "the earlier report's mechanism: predicts a smaller gain; wrong thalamic sign",
    "Inhibition onto excitatory pool (J)": "predicts a smaller gain; wrong thalamic sign",
    "Excitatory drive to inhibitory pool": "predicts a smaller gain; wrong thalamic sign",
    "Local noise amplitude": "right thalamic sign, but too much gain and an opposite connectivity pattern",
    "Shared drive kappa": "cannot reach the target: best value at the edge of the scanned range",
    "Measurement noise eta": "fits forecastability second best; opposite connectivity pattern inside the model",
    "Measurement noise added to the controls' data (no brain model)": "best fit to forecastability; connectivity pattern not confirmed; wrong thalamic sign",
}


def mechanistic():
    f = R / "mechanistic_cobre.json"
    if not f.exists():
        return None
    m, mc = json.loads(f.read_text()), load("mechanistic_cobre_cortex.json")
    T = {r["model"]: r for r in m["table"]}
    Tc = {r["model"]: r for r in mc["table"]}
    keep = ["VAR(2), ridge .05", "b3 connectome edges only", "b3 null mask: distance-matched (mean of 100)",
            "b3 null mask: random, same edges per region (mean of 100)", "b2 regional gain, norm connectome",
            "b1 global gain, norm connectome", "Own history + global signal", "Dynamic mean field model, own history only",
            "Dynamic mean field model, connectome labels permuted (mean of 9)", "Dynamic mean field model"]
    short = {"VAR(2), ridge .05": "All regions, free (VAR(2))", "b3 connectome edges only": "Free, connectome edges only (b3)",
             "b3 null mask: distance-matched (mean of 100)": "b3 on distance-matched random edges",
             "b3 null mask: random, same edges per region (mean of 100)": "b3 on random edges",
             "b2 regional gain, norm connectome": "One gain per region on connectome input (b2)",
             "b1 global gain, norm connectome": "One gain on connectome input (b1)",
             "Own history + global signal": "Own history + global signal (no anatomy)",
             "Dynamic mean field model, own history only": "Mean field model, own history only",
             "Dynamic mean field model, connectome labels permuted (mean of 9)": "Mean field model, connectome permuted",
             "Dynamic mean field model": "Mean field model"}
    kind = lambda r: "mf" if "mean field" in r["model"].lower() else "sc" if r["model"].startswith("b") else "free"
    table = [dict(model=short[k], kind=kind(T[k]), r2=T[k]["r2"], d_ar=T[k]["vs_ar"], params=T[k]["params"]) for k in keep]
    nulls = []
    for model, N in m["nulls"].items():
        for nk, v in N.items():
            if "null_mean" in v:
                nulls.append(dict(model=model, real=v["real"], null_mean=v["null_mean"], null_hi=v["null_hi"],
                                  p=v["p_one_sided"], null=f"{NULL_NAME[nk]} ({v['n']})", diff=v["real_minus_null"]))
    pc = m["patient_control"]
    ob = pc["observed"]
    patient = [dict(mechanism="Observed, patients minus controls (real data)", fit_err=None, fc_r=None, fc_lo=None, fc_hi=None,
                    tha_smn=pc["fc_observed"]["thalamus_somatomotor"], d_ar=ob["d_ar"], d_var=ob["d_var"], d_gain=ob["d_gain"],
                    factor=None, note="what each row below tries to reproduce")]
    for k, v in sorted(pc["mechanisms"].items(), key=lambda kv: kv[1]["fit_error"]):
        patient.append(dict(mechanism=k, fit_err=v["fit_error"], fc_r=v["fc_r"], fc_lo=v["fc_r_lo"], fc_hi=v["fc_r_hi"],
                            tha_smn=v["thalamus_somatomotor"], d_ar=v["d_ar"], d_var=v["d_var"], d_gain=v["d_gain"],
                            factor=v["factor"], p=v["fc_r_perm_p"], note=MECH_NOTE.get(k, "")))
    b3, var, ar, mf = T["b3 connectome edges only"], T["VAR(2), ridge .05"], T["AR(2)"], T["Dynamic mean field model"]
    gain = var["vs_ar"]["mean"]
    rnd = T["b3 null mask: random, same edges per region (mean of 100)"]["vs_ar"]["mean"] / gain
    dm = T["b3 null mask: distance-matched (mean of 100)"]["vs_ar"]["mean"] / gain
    dmn = m["nulls"]["b3 connectome edges only"]["distance_matched"]["real_minus_null"]
    mfn = m["nulls"]["Dynamic mean field model"]["permuted_labels"]
    g = m["dmf"]["gain_in_model"]
    gf, g0 = g["fitted"]["var_c"] - g["fitted"]["ar_c"], g["measurement_noise_removed"]["var_c"] - g["measurement_noise_removed"]["ar_c"]
    errs = sorted(v["fit_error"] for k, v in pc["mechanisms"].items() if not k.startswith("Measurement noise"))
    noise = pc["mechanisms"]["Measurement noise added to the controls' data (no brain model)"]
    noise_cx = mc["patient_control"]["mechanisms"]["Measurement noise added to the controls' data (no brain model)"]
    cf = m["dmf"]["controls_fit"]
    ci_ = lambda v: f"{_f(v['lo'], 4)} to {_f(v['hi'], 4)}"
    intro = [
        "Three kinds of model forecast the same held-out COBRE frames: the free linear model, linear models restricted "
        f"by the structural connectome (an HCP group connectome, {m['edge_density'] * 100:.0f}% of region pairs connected), and a dynamic "
        "mean field model whose 8 parameters are fitted to the training people's covariances and never to the forecast. "
        "This part was run on COBRE only, by a delegate with no access to UCLA outcomes.",
    ]
    conclusions = [
        f"<b>The free model stays the best forecast.</b> Restricting it to connectome edges (b3) costs {_f(b3['vs_var']['mean'], 4)} "
        f"({ci_(b3['vs_var'])}) with 114 regions and {_f(Tc['b3 connectome edges only']['vs_var']['mean'], 4)} "
        f"({ci_(Tc['b3 connectome edges only']['vs_var'])}) on cortex alone.",
        f"<b>Anatomy helps, by very little.</b> The real connectome beats every null, but a random {m['edge_density'] * 100:.0f}% of pairs already "
        f"gives {rnd * 100:.0f}% of the gain and a distance-matched set gives {dm * 100:.0f}%. Anatomy beyond distance adds {_f(dmn['mean'], 4)} "
        f"({ci_(dmn)}), about {dmn['mean'] / gain * 100:.0f}% of the gain.",
        f"<b>The mean field model forecasts worse than own history</b> (R² {_u(mf['r2'])} against {_u(ar['r2'])}; better in {mf['vs_ar']['wins']} of "
        f"{mf['vs_ar']['n']} people), and slightly better with the connectome's labels permuted ({_u(mfn['null_mean'])}). It reproduces the "
        f"controls' connectivity only moderately (r = {_u(cf['r_lag0'], 2)} over region pairs at lag 0, {_u(cf['r_lag1'], 2)} at lag 1). "
        "The claim that a mean field model on the connectome forecasts the signal is dropped as it stands.",
        f"<b>Simulation:</b> inside the fitted mean field model, all regions beat own history by {_f(gf)} with measurement noise and by "
        f"{_f(g0, 4)} with the noise removed. There the whole gain is averaging out independent noise on shared slow signals. "
        "This does not prove the data's gain is denoising; it shows that a gain of this size needs no directed coupling.",
        f"<b>No parameter change is supported as the reason patients are less forecastable.</b> White noise added to the controls' data, "
        f"with no brain model, fits the two forecastability numbers best (error {_u(noise['fit_error'])}); every biological change fits worse "
        f"({_u(errs[0])} to {_u(errs[-1])}). None predicts the connectivity difference it was not fitted to: the noise account reaches "
        f"r = {_f(noise['fc_r'], 2)} (permutation p = {_u(noise['fc_r_perm_p'], 2)}; {_f(noise_cx['fc_r'], 2)} on cortex) and gives the wrong sign "
        "for thalamus–somatomotor connectivity.",
    ]
    return dict(intro=intro, table=table, nulls=nulls, patient=patient, conclusions=conclusions,
                chart_caption="Held-out R² minus own history (AR(2)), COBRE, 114 regions, with 95% bootstrap intervals over people. "
                              "Null rows are means over their permutations.")


def collect():
    c114, c100, u, rep = load("controls_cobre.json"), load("controls_cobre100.json"), load("controls_ucla.json"), load("replication_ucla.json")
    t = rep["transfer"]
    at = K.atlas()
    A, B = np.load(R / "leadlag_cobre100.npy"), np.load(R / "leadlag_ucla.npy")
    short = [n.replace("7Networks_", "").replace("_", " ") for n in at["names"][:100]]
    d = dict(
        cohorts=dict(cobre=dict(np=c114["n_patient"], nc=c114["n_control"]), ucla=rep["cohort"]),
        ladder=dict(cobre114=dict(h1=ladder_within(c114, "h1"), h2=ladder_within(c114, "h2")),
                    cobre100=dict(h1=ladder_within(c100, "h1"), h2=ladder_within(c100, "h2")),
                    ucla=dict(h1=ladder_within(u, "h1"), h2=ladder_within(u, "h2")),
                    transfer=dict(h1=ladder_transfer(t))),
        tuned=dict(cobre114=c114["h1"]["tuned"], cobre100=c100["h1"]["tuned"], ucla=u["h1"]["tuned"]),
        decomp=[dict(label="COBRE, 114 regions", sym=ci(c114["lead_lag"]["var"]["symmetric_minus_ar2"]), ll=ci(c114["lead_lag"]["var"]["forward_minus_symmetric"]), rev=c114["lead_lag"]["var"]["reversed"] - c114["lead_lag"]["ar2"]["forward"]),
                dict(label="COBRE, cortex", sym=ci(c100["lead_lag"]["var"]["symmetric_minus_ar2"]), ll=ci(c100["lead_lag"]["var"]["forward_minus_symmetric"]), rev=c100["lead_lag"]["var"]["reversed"] - c100["lead_lag"]["ar2"]["forward"]),
                dict(label="UCLA, refit within cohort", sym=ci(u["lead_lag"]["var"]["symmetric_minus_ar2"]), ll=ci(u["lead_lag"]["var"]["forward_minus_symmetric"]), rev=u["lead_lag"]["var"]["reversed"] - u["lead_lag"]["ar2"]["forward"]),
                dict(label="UCLA, models from COBRE", sym=ci(t["symmetric_gain"]["all"]), ll=ci(t["lead_lag_gain"]["all"]), rev=None)],
        long={k: dict(models={m: v["mean"] for m, v in r["long_history"]["models"].items()},
                      gain={o: ci(v) for o, v in r["long_history"]["shared_gain_at_order"].items()}, frames=r["long_history"]["frames"])
              for k, r in (("cobre114", c114), ("cobre100", c100), ("ucla", u))},
        gsr={k: {m: ci(v) for m, v in r["global_signal_regressed"]["gain_over_ar2"].items()} for k, r in (("cobre114", c114), ("cobre100", c100), ("ucla", u))},
        pattern=dict(rep["pattern"], cobre=c100["lead_lag"]["pattern"], ucla=u["lead_lag"]["pattern"], cobre114=c114["lead_lag"]["pattern"]),
        lag=dict(names=short, block=list(at["block"][:100]), cobre=[round(float(x) * 1000, 3) for x in A.mean(1)], ucla=[round(float(x) * 1000, 3) for x in B.mean(1)]),
        blocks=[b for b in K.BLOCKS if b in set(at["block"][:100])],
        group=dict(cobre={k: group_rows(c114["person_level"], k) for k in ("r2_ar2", "gain_pooled", "gain_var")},
                   cobre100={k: group_rows(c100["person_level"], k) for k in ("r2_ar2", "gain_pooled", "gain_var")},
                   ucla={k: group_rows(u["person_level"], k) for k in ("r2_ar2", "gain_pooled", "gain_var")}),
        groupmeans=dict(cobre=c114["h1"]["models"], cobre100=c100["h1"]["models"], ucla=u["h1"]["models"],
                        transfer={k: {g: v[g]["mean"] for g in v} for k, v in t["models"].items()}),
        person=dict(cobre=c114["person_level"], ucla=u["person_level"]),
        transfer=dict(h1=ci(t["gain_over_ar2"]["var2"]["all"]), by={k: ci(v) for k, v in t["gain_over_ar2"]["var2"].items()},
                      var_minus_sep=ci(t["var_tuned_minus_sep_tuned"]), var_minus_pc20=ci(t["var_tuned_minus_pc20"]),
                      group=t["group_tests"], ll=ci(t["lead_lag_gain"]["all"]), n=t["n_scored"]),
        within=dict(var_minus_pc=ci(u["h1"]["var_tuned_minus_pc_tuned"]), var_minus_sep=ci(u["h1"]["var_tuned_minus_sep_tuned"]),
                    cobre_var_minus_sep=ci(c100["h1"]["var_tuned_minus_sep_tuned"]), cobre_var_minus_pc=ci(c100["h1"]["var_tuned_minus_pc_tuned"]),
                    ll_group=dict(cobre=c114["lead_lag"]["group_difference_in_lead_lag_gain"], ucla=u["lead_lag"]["group_difference_in_lead_lag_gain"])),
        byblock=dict(cobre=c114["by_block"], ucla=u["by_block"]),
        thalamus=dict(cobre=thal_rows(load("thalamus_cobre.json")), ucla=thal_rows(load("thalamus_ucla.json"))),
        mech=mechanistic(),
        h2={k: dict(var2=ci(r["h2"]["gain_over_ar2"]["var2"]), var_minus_sep=ci(r["h2"]["var_tuned_minus_sep_tuned"]))
            for k, r in (("cobre114", c114), ("cobre100", c100), ("ucla", u))},
        supp=load("supplement_ucla.json"),
    )
    return d


PDFS = dict(en=("atrin-hojjat-schizophrenia-revised-en.pdf", "English report (PDF)"),
            fa=("atrin-hojjat-schizophrenia-revised.pdf", "Persian report (PDF)"))


def main():
    """./py report/build_report.py [--publish DIR [en] [fa]]

    With --publish, also writes DIR/index.html and copies the named PDF reports next to it, linked from the page.
    """
    d = collect()
    here = Path(__file__).parent
    tpl = (here / "template.html").read_text()
    html = tpl.replace("/*THEME*/", THEME.read_text()).replace("/*DATA*/", json.dumps(d, separators=(",", ":")).replace("</", "<\\/"))
    (here / "index.html").write_text(html.replace("<!--PDFS-->", ""))
    print("wrote", here / "index.html", len(html), "bytes")
    if "--publish" in sys.argv:
        i = sys.argv.index("--publish")
        out, which = Path(sys.argv[i + 1]), [a for a in sys.argv[i + 2:] if a in PDFS]
        out.mkdir(parents=True, exist_ok=True)
        links = []
        for k in which:
            name, label = PDFS[k]
            shutil.copyfile(here.parent / name, out / name)
            links.append(f'<a href="{name}">{label}</a>')
        line = f'<p class="sub">{" · ".join(links)}</p>' if links else ""
        (out / "index.html").write_text(html.replace("<!--PDFS-->", line))
        print("published copy in", out, which)


if __name__ == "__main__":
    main()
