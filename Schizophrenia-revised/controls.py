"""Is the gain of the all-region forecast over own history real network coupling? (real data)

Run on one cohort:  ./py controls.py cobre      (writes results/controls_cobre.json)
                    ./py controls.py ucla       (only after PLAN_FROZEN.md is written)

The all-region model, VAR(2), is compared with simpler explanations of its gain over own history, AR(2):

  1. a shared signal: own history plus the global mean, or plus the first q principal components;
  2. longer own history, AR(p) up to p = 6, with the same tuning budget as the other tuned models;
  3. spatial blur: own history plus only the regions nearer than 40 mm, or only those farther away;
     and the separable model (core.Separable), in which every other region acts with the target region's own
     lag profile; and a lead-lag test (models fitted on time-reversed scans);
  4. the global signal regressed out of every region before forecasting;
  5. motion, kept frames and global-signal amplitude as person-level predictors of the gain and of the
     patient-control difference in forecastability.

Hand-set, not fitted: 2 lags, ridge .05, the 40 mm radius, the candidate grids, 5 outer and 4 inner folds.
Fitted on training people only: all regression coefficients, the principal components, every tuned choice.
"""

import json
import sys

import numpy as np

import core as K

LAMS = [0.005, 0.02, 0.05, 0.1, 0.2, 0.5]       # six candidates per tuned family
RANKS = [1, 3, 5, 10, 20, 40]
ORDERS = [1, 2, 3, 4, 5, 6]
RADIUS = 40.0                                    # mm between region centroids
TIE = 0.005                                      # smallest R2 difference we would call a real advantage


def paired(a, b):
    """Mean of a - b over people with a bootstrap interval, and in how many people a wins."""
    return K.boot_mean(a - b)


def summary(scores, patient):
    return {k: dict(mean=float(np.nanmean(v)), patient=float(np.nanmean(v[patient])),
                    control=float(np.nanmean(v[~patient]))) for k, v in scores.items()}


def main_models(co):
    D = np.linalg.norm(K.atlas()["centroid"][co["regions"]][:, None] - K.atlas()["centroid"][co["regions"]][None], axis=2)
    return {
        "ar2": lambda: K.AR(2),
        "var2": lambda: K.VAR(2, 0.05),
        "var_tuned": lambda: K.Tuned([lambda l=l: K.VAR(2, l) for l in LAMS]),
        "gs": lambda: K.Shared(2, "gs"),
        **{f"pc{q}": (lambda q=q: K.Shared(2, q)) for q in RANKS},
        "pc_tuned": lambda: K.Tuned([lambda q=q: K.Shared(2, q) for q in RANKS]),
        "sep": lambda: K.Separable(2, 0.05),
        "sep_tuned": lambda: K.Tuned([lambda l=l: K.Separable(2, l) for l in LAMS]),
        "near": lambda: K.Subset(D < RADIUS),
        "far": lambda: K.Subset(D >= RADIUS),
    }


def strata_covariates(co):
    """Dummy columns for a grouping such as scanner (co['strata']), to be added to every person-level regression."""
    if co.get("strata") is None:
        return []
    lab = np.asarray(co["strata"]).astype(str)
    return [(lab == u).astype(float) for u in np.unique(lab)[1:]]


def person_level(co, scores):
    """Does motion, scan length or global-signal amplitude explain the gain or the group difference?

    With co['strata'] (scanner), the stratum enters every adjusted model as a covariate and the adjusted group
    difference is also reported inside each stratum.
    """
    sub, p = co["sub"], co["patient"]
    extra = strata_covariates(co)
    gs_amp = np.array([x.mean(1).std() for x in co["series"]])
    out = dict(gs_amp=dict(patient=float(gs_amp[p].mean()), control=float(gs_amp[~p].mean())),
               fd=dict(patient=float(sub["fd"][p].mean()), control=float(sub["fd"][~p].mean())),
               frames=dict(patient=float(sub["frames"][p].mean()), control=float(sub["frames"][~p].mean())))
    ys = dict(r2_ar2=scores["ar2"], r2_var2=scores["var2"], gain_var=scores["var2"] - scores["ar2"],
              gain_shared=scores["pc_tuned"] - scores["ar2"], gain_pooled=scores["sep_tuned"] - scores["ar2"],
              var_minus_pooled=scores["var_tuned"] - scores["sep_tuned"])
    for name, y in ys.items():
        r = dict(d=K.cohen_d(y[p], y[~p]),
                 unadjusted=K.ols(y, np.column_stack([np.ones(len(y)), p.astype(float)])),
                 adjusted=K.ols(y, K.design(sub, extra)),
                 adjusted_plus_gs=K.ols(y, K.design(sub, [*extra, gs_amp])),
                 corr=dict(fd=float(np.corrcoef(y, sub["fd"])[0, 1]), frames=float(np.corrcoef(y, sub["frames"])[0, 1]),
                           gs_amp=float(np.corrcoef(y, gs_amp)[0, 1]), age=float(np.corrcoef(y, sub["age"])[0, 1])))
        low = (sub["fd"] <= sub["fd"].median()).to_numpy()            # the quieter half of the cohort
        r["low_motion_half"] = dict(n_patient=int((p & low).sum()), n_control=int((~p & low).sum()),
                                    **K.ols(y[low], K.design(sub[low].reset_index(drop=True), [e[low] for e in extra])))
        if co.get("strata") is not None:
            lab = np.asarray(co["strata"]).astype(str)
            r["within_stratum"] = {}
            for u in np.unique(lab):
                m = lab == u
                if min((p & m).sum(), (~p & m).sum()) >= 8:
                    r["within_stratum"][u] = dict(n_patient=int((p & m).sum()), n_control=int((~p & m).sum()),
                                                  patient=float(np.nanmean(y[p & m])), control=float(np.nanmean(y[~p & m])),
                                                  **K.ols(y[m], K.design(sub[m].reset_index(drop=True))))
                else:
                    r["within_stratum"][u] = dict(n_patient=int((p & m).sum()), n_control=int((~p & m).sum()), too_few=True)
        out[name] = r
    return out


def run(co, out_name, seed=0):
    p = co["patient"]
    extra_cov = strata_covariates(co)
    res = dict(cohort=co["name"], n_patient=int(p.sum()), n_control=int((~p).sum()), n_regions=int(len(co["regions"])),
               tie_margin=TIE, radius_mm=RADIUS)

    # 1, 3: same held-out frames for every model; forecast 2 s (h = 1) and 4 s (h = 2) ahead
    for h in (1, 2):
        W = K.cohort_windows(co, h, 2)
        scores, choices = K.cross_validate(W, p, main_models(co), seed)
        block = dict(frames=int(sum(len(w[1]) for w in W)), models=summary(scores, p),
                     tuned=dict(var_lambda=[LAMS[c] for c in choices["var_tuned"]], pc_rank=[RANKS[c] for c in choices["pc_tuned"]],
                                sep_lambda=[LAMS[c] for c in choices["sep_tuned"]]),
                     gain_over_ar2={k: paired(scores[k], scores["ar2"]) for k in scores if k != "ar2"},
                     var2_minus={k: paired(scores["var2"], scores[k]) for k in scores if k not in ("var2", "ar2")},
                     var_tuned_minus_pc_tuned=paired(scores["var_tuned"], scores["pc_tuned"]),
                     var_tuned_minus_sep_tuned=paired(scores["var_tuned"], scores["sep_tuned"]),
                     gain_patient=paired(scores["var2"][p], scores["ar2"][p]), gain_control=paired(scores["var2"][~p], scores["ar2"][~p]))
        res[f"h{h}"] = block
        if h == 1:
            res["person_level"] = person_level(co, scores)
            keep, W1 = scores, W

    # 2: longer own history, on the frames that have six past frames available. The gain from other regions is
    # measured against own history of the SAME length: AR(k) versus AR(k) plus 20 shared components (2 lags).
    W6 = K.cohort_windows(co, 1, 6)
    long_models = {**{f"ar{k}": (lambda k=k: K.AR(k)) for k in ORDERS},
                   "ar_tuned": lambda: K.Tuned([lambda k=k: K.AR(k) for k in ORDERS]),
                   **{f"ar{k}_pc20": (lambda k=k: K.Shared(k, 20, 2)) for k in (2, 4, 6)},
                   "var2": lambda: K.VAR(2, 0.05),
                   "var_tuned": lambda: K.Tuned([lambda l=l: K.VAR(2, l) for l in LAMS]),
                   "sep_tuned": lambda: K.Tuned([lambda l=l: K.Separable(2, l) for l in LAMS])}
    s6, c6 = K.cross_validate(W6, p, long_models, seed)
    res["long_history"] = dict(frames=int(sum(len(w[1]) for w in W6)), models=summary(s6, p),
                               tuned=dict(ar_order=[ORDERS[c] for c in c6["ar_tuned"]]),
                               var2_minus_ar_tuned=paired(s6["var2"], s6["ar_tuned"]),
                               var_tuned_minus_ar_tuned=paired(s6["var_tuned"], s6["ar_tuned"]),
                               sep_tuned_minus_ar_tuned=paired(s6["sep_tuned"], s6["ar_tuned"]),
                               ar_tuned_minus_ar2=paired(s6["ar_tuned"], s6["ar2"]),
                               shared_gain_at_order={k: paired(s6[f"ar{k}_pc20"], s6[f"ar{k}"]) for k in (2, 4, 6)})

    # 4: global signal regressed out of every region first
    g = K.global_signal_regressed(co)
    Wg = K.cohort_windows(g, 1, 2)
    m = main_models(g)
    sg, cg = K.cross_validate(Wg, p, {k: m[k] for k in ("ar2", "var2", "var_tuned", "pc_tuned", "sep_tuned", "near", "far")}, seed)
    res["global_signal_regressed"] = dict(models=summary(sg, p), gain_over_ar2={k: paired(sg[k], sg["ar2"]) for k in sg if k != "ar2"},
                                          var2_minus_pc_tuned=paired(sg["var2"], sg["pc_tuned"]),
                                          var_tuned_minus_sep_tuned=paired(sg["var_tuned"], sg["sep_tuned"]),
                                          tuned=dict(pc_rank=[RANKS[c] for c in cg["pc_tuned"]]))

    # lead-lag test. A process with no lead or lag between regions looks the same run backwards. Three fits of
    # the same model are scored on the same forward held-out windows: fitted forwards, fitted on time-reversed
    # training scans, and fitted on both directions at once ("symmetric": the best forecast that ignores the
    # direction of time, which keeps what regions share at the same instant and drops who leads whom).
    #   symmetric gain = symmetric fit - AR(2): information other regions hold about a region's present state
    #   lead-lag gain  = forward fit - symmetric fit: information that exists only because some regions lead
    Wr = K.cohort_windows(co, 1, 2, reverse=True)
    make = dict(ar2=lambda: K.AR(2), var=lambda: K.VAR(2, 0.1), sep=lambda: K.Separable(2, 0.1))
    fwd, rev, sym = [{k: np.full(len(p), np.nan) for k in make} for _ in range(3)]
    for tr, te in K.folds(p, seed):
        for k, mk in make.items():
            fits = (mk().fit([W1[i] for i in tr]), mk().fit([Wr[i] for i in tr]), mk().fit([W1[i] for i in tr] + [Wr[i] for i in tr]))
            for i in te:
                fwd[k][i], rev[k][i], sym[k][i] = [K.r2(W1[i][1], m.predict(W1[i][0])) for m in fits]
    res["lead_lag"] = {k: dict(forward=float(fwd[k].mean()), reversed=float(rev[k].mean()), symmetric=float(sym[k].mean()),
                               forward_minus_reversed=paired(fwd[k], rev[k]), forward_minus_symmetric=paired(fwd[k], sym[k]),
                               symmetric_minus_ar2=paired(sym[k], fwd["ar2"]),
                               lead_lag_gain_patient=paired(fwd[k][p], sym[k][p]), lead_lag_gain_control=paired(fwd[k][~p], sym[k][~p]))
                       for k in make}
    res["lead_lag"]["group_difference_in_lead_lag_gain"] = K.ols(fwd["var"] - sym["var"], K.design(co["sub"], extra_cov))
    # the pattern itself: who leads whom, and is it the same in two random halves of the people and in both groups?
    Wl = K.cohort_windows(co, 1, 1)
    A = K.lead_lag_matrix(Wl)
    iu = np.triu_indices(len(A), 1)
    rng = np.random.default_rng(seed)
    halves = []
    for _ in range(50):
        q = rng.permutation(len(p))
        halves.append(np.corrcoef(K.lead_lag_matrix(Wl, q[:len(q) // 2])[iu], K.lead_lag_matrix(Wl, q[len(q) // 2:])[iu])[0, 1])
    sv = np.linalg.svd(A, compute_uv=False) ** 2
    lag = A.mean(1)                                   # positive: the region follows the others
    blk = K.atlas()["block"][co["regions"]]
    res["lead_lag"]["pattern"] = dict(
        split_half_r=dict(mean=float(np.mean(halves)), min=float(np.min(halves))),
        patient_control_r=float(np.corrcoef(K.lead_lag_matrix(Wl, np.flatnonzero(p))[iu], K.lead_lag_matrix(Wl, np.flatnonzero(~p))[iu])[0, 1]),
        share_first_pair=float(sv[:2].sum() / sv.sum()),
        lag_score_by_block={b: float(lag[blk == b].mean()) for b in K.BLOCKS if (blk == b).any()},
        lag_score_r_with_xyz=[float(np.corrcoef(lag, K.atlas()["centroid"][co["regions"]][:, k])[0, 1]) for k in range(3)])
    np.save(K.RESULTS / f"leadlag_{out_name}.npy", A)          # region-level group average, no personal data

    # where in the brain: gain of the pooled model over own history, averaged within the ten network blocks
    names = ("ar2", "var_tuned", "sep_tuned")
    sr, _ = K.cross_validate(W1, p, {k: main_models(co)[k] for k in names}, seed, by_region=True)
    block = K.atlas()["block"][co["regions"]]
    res["by_block"] = {b: {k: dict(mean=float(sr[k][:, block == b].mean()), patient=float(sr[k][p][:, block == b].mean()),
                                   control=float(sr[k][~p][:, block == b].mean())) for k in names}
                       for b in K.BLOCKS if (block == b).any()}

    # verdicts on the pre-stated rules: a simpler model "ties" if the all-region model is not better by more than TIE
    h1 = res["h1"]
    res["verdict"] = dict(
        gain_replicates=bool(h1["gain_over_ar2"]["var2"]["lo"] > 0),
        global_signal_share_of_gain=h1["gain_over_ar2"]["gs"]["mean"] / h1["gain_over_ar2"]["var_tuned"]["mean"],
        shared_components_tie_or_win=bool(h1["var_tuned_minus_pc_tuned"]["lo"] < TIE),
        pooled_model_ties_or_wins=bool(h1["var_tuned_minus_sep_tuned"]["lo"] < TIE),
        gain_survives_longer_history=bool(res["long_history"]["shared_gain_at_order"][6]["lo"] > 0),
        gain_survives_global_signal_regression=bool(res["global_signal_regressed"]["gain_over_ar2"]["sep_tuned"]["lo"] > 0),
        far_regions_carry_gain=bool(h1["gain_over_ar2"]["far"]["lo"] > 0),
        lead_lag_detected=bool(res["lead_lag"]["var"]["forward_minus_symmetric"]["lo"] > 0),
        symmetric_part_helps=bool(res["lead_lag"]["var"]["symmetric_minus_ar2"]["lo"] > 0),
        lead_lag_gain_differs_between_groups=bool(res["lead_lag"]["group_difference_in_lead_lag_gain"]["p"] < 0.05),
        gain_differs_between_groups=bool(res["person_level"]["gain_pooled"]["adjusted"]["p"] < 0.05),
        forecastability_differs_after_adjustment=bool(res["person_level"]["r2_ar2"]["adjusted"]["p"] < 0.05))
    (K.RESULTS / f"controls_{out_name}.json").write_text(json.dumps(res, indent=1))
    (K.RESULTS / "per_subject").mkdir(exist_ok=True)
    np.savez(K.RESULTS / "per_subject" / f"controls_{out_name}.npz", **keep, patient=p)
    return res


def show(res):
    h = res["h1"]
    print(res["cohort"], res["n_patient"], "patients", res["n_control"], "controls", res["n_regions"], "regions")
    for k, v in h["models"].items():
        g = h["gain_over_ar2"].get(k)
        print(f"  {k:10s} R2 {v['mean']:.4f}  patients {v['patient']:.4f} controls {v['control']:.4f}" +
              (f"  gain {g['mean']:+.4f} [{g['lo']:+.4f}, {g['hi']:+.4f}] wins {g['wins']}/{g['n']}" if g else ""))
    print("  tuned", h["tuned"])
    print("  var_tuned - pc_tuned", h["var_tuned_minus_pc_tuned"], "\n  var_tuned - sep_tuned", h["var_tuned_minus_sep_tuned"])
    print("  4 s:", {k: round(v["mean"], 4) for k, v in res["h2"]["models"].items()})
    print("  4 s gains:", {k: (round(v["mean"], 4), round(v["lo"], 4), round(v["hi"], 4)) for k, v in res["h2"]["gain_over_ar2"].items()})
    lh = res["long_history"]
    print("  long history:", {k: round(v["mean"], 4) for k, v in lh["models"].items()}, lh["tuned"])
    for k, v in lh["shared_gain_at_order"].items():
        print("    gain of 20 shared components over AR(%s):" % k, round(v["mean"], 4), round(v["lo"], 4), round(v["hi"], 4), v["wins"])
    gs = res["global_signal_regressed"]
    print("  after global signal regression:", {k: round(v["mean"], 4) for k, v in gs["models"].items()},
          {k: (round(v["mean"], 4), round(v["lo"], 4), round(v["hi"], 4)) for k, v in gs["gain_over_ar2"].items()})
    pl = res["person_level"]
    ll = res["lead_lag"]
    for k in ("ar2", "var", "sep"):
        v = ll[k]
        print(f"  lead-lag {k}: forward {v['forward']:.4f} reversed {v['reversed']:.4f} symmetric {v['symmetric']:.4f} | lead-lag gain "
              f"{v['forward_minus_symmetric']['mean']:+.4f} [{v['forward_minus_symmetric']['lo']:+.4f}, {v['forward_minus_symmetric']['hi']:+.4f}] wins {v['forward_minus_symmetric']['wins']}"
              f" | symmetric gain {v['symmetric_minus_ar2']['mean']:+.4f} [{v['symmetric_minus_ar2']['lo']:+.4f}, {v['symmetric_minus_ar2']['hi']:+.4f}]"
              f" | patients {v['lead_lag_gain_patient']['mean']:+.4f} controls {v['lead_lag_gain_control']['mean']:+.4f}")
    print("  lead-lag pattern:", ll["pattern"], "\n  group difference in lead-lag gain:", ll["group_difference_in_lead_lag_gain"])
    print("  by block (ar2, sep_tuned):", {b: (round(v["ar2"]["mean"], 3), round(v["sep_tuned"]["mean"], 3)) for b, v in res["by_block"].items()})
    for k in ("r2_ar2", "r2_var2", "gain_var", "gain_shared", "gain_pooled", "var_minus_pooled"):
        r = pl[k]
        print(f"  {k:16s} d {r['d']:+.2f} unadj {r['unadjusted']['beta']:+.4f} p {r['unadjusted']['p']:.4f} | adj {r['adjusted']['beta']:+.4f} p {r['adjusted']['p']:.4f}"
              f" | +gs {r['adjusted_plus_gs']['beta']:+.4f} p {r['adjusted_plus_gs']['p']:.4f} | low motion {r['low_motion_half']['beta']:+.4f} p {r['low_motion_half']['p']:.4f}"
              f" | r fd {r['corr']['fd']:+.2f} frames {r['corr']['frames']:+.2f} gs {r['corr']['gs_amp']:+.2f}")
    print("  verdict", res["verdict"])


if __name__ == "__main__":
    which = sys.argv[1]
    if which == "cobre":
        show(run(K.load_cobre(), "cobre"))
    elif which == "cobre100":                       # cortex only: the regions the second cohort also has
        show(run(K.load_cobre(np.arange(K.N_CORTEX)), "cobre100"))
    elif which == "ucla":
        co = K.load_ucla()
        co["strata"] = co["sub"]["scanner"].astype(str).to_numpy()
        show(run(co, "ucla"))
