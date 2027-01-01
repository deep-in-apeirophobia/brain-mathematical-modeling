"""Replication on a cohort the analysis was not developed on (real data).

    ./py replicate.py          reads PLAN_FROZEN.md's rules; refuses to run if the plan file is missing

Three parts, all fixed in PLAN_FROZEN.md before any UCLA outcome was computed:

  transfer   every model is fitted on all COBRE people (100 cortical regions) and scored, with no refitting,
             on every UCLA person. This is the strictest test: nothing about UCLA can leak into the model.
  within     controls.run on UCLA alone (5 folds of people), with scanner as a covariate and stratum.
  pattern    the COBRE lead-lag matrix (who leads whom) is compared with the UCLA one, region pair by region pair.
"""

import json

import numpy as np

import controls
import core as K


def _by(v, co):
    p = co["patient"]
    out = dict(all=K.boot_mean(v), patient=K.boot_mean(v[p]), control=K.boot_mean(v[~p]))
    if co.get("strata") is not None:
        lab = np.asarray(co["strata"]).astype(str)
        for u in np.unique(lab):
            out[f"scanner_{u}"] = K.boot_mean(v[lab == u])
            for g, m in (("patient", p), ("control", ~p)):
                if (m & (lab == u)).sum() >= 5:
                    out[f"scanner_{u}_{g}"] = K.boot_mean(v[m & (lab == u)])
    return out


def transfer(train, test):
    """Fit on all training-cohort people, score every test-cohort person. Same models and settings as controls."""
    Wtr, Wte = K.cohort_windows(train, 1, 2), K.cohort_windows(test, 1, 2)
    Wrev = K.cohort_windows(train, 1, 2, reverse=True)
    models = {"ar2": lambda: K.AR(2), "var2": lambda: K.VAR(2, 0.05),
              "var_tuned": lambda: K.Tuned([lambda l=l: K.VAR(2, l) for l in controls.LAMS]),
              "gs": lambda: K.Shared(2, "gs"), "pc20": lambda: K.Shared(2, 20),
              "sep_tuned": lambda: K.Tuned([lambda l=l: K.Separable(2, l) for l in controls.LAMS])}
    ok = np.array([len(w[1]) >= K.MIN_WINDOWS for w in Wte])
    s = {}
    for name, make in models.items():
        m = make().fit(Wtr)
        s[name] = np.array([K.r2(w[1], m.predict(w[0])) if o else np.nan for w, o in zip(Wte, ok)])
    sym = K.VAR(2, 0.1).fit(Wtr + Wrev)                       # direction-of-time-blind fit
    fwd = K.VAR(2, 0.1).fit(Wtr)
    s["var_symmetric"] = np.array([K.r2(w[1], sym.predict(w[0])) if o else np.nan for w, o in zip(Wte, ok)])
    s["var_forward"] = np.array([K.r2(w[1], fwd.predict(w[0])) if o else np.nan for w, o in zip(Wte, ok)])
    out = dict(n_scored=int(ok.sum()), models={k: _by(v, test) for k, v in s.items()},
               gain_over_ar2={k: _by(v - s["ar2"], test) for k, v in s.items() if k != "ar2"},
               var_tuned_minus_sep_tuned=K.boot_mean(s["var_tuned"] - s["sep_tuned"]),
               var_tuned_minus_pc20=K.boot_mean(s["var_tuned"] - s["pc20"]),
               lead_lag_gain=_by(s["var_forward"] - s["var_symmetric"], test),
               symmetric_gain=_by(s["var_symmetric"] - s["ar2"], test))
    return out, s


def pattern(ref, test, n_perm=5000, seed=0):
    """Correlation between a reference lead-lag matrix and the test cohort's, with a region-permutation null."""
    W = K.cohort_windows(test, 1, 1)
    A = K.lead_lag_matrix(W)
    iu = np.triu_indices(len(A), 1)
    r = float(np.corrcoef(ref[iu], A[iu])[0, 1])
    rng = np.random.default_rng(seed)
    null = np.empty(n_perm)
    for k in range(n_perm):
        q = rng.permutation(len(A))
        null[k] = np.corrcoef(ref[iu], A[np.ix_(q, q)][iu])[0, 1]
    boot = []
    for _ in range(500):                                       # resample UCLA people
        boot.append(np.corrcoef(ref[iu], K.lead_lag_matrix(W, rng.integers(0, len(W), len(W)))[iu])[0, 1])
    out = dict(r=r, lo=float(np.quantile(boot, .025)), hi=float(np.quantile(boot, .975)),
               p_perm=float((1 + (null >= r).sum()) / (n_perm + 1)), null_95=float(np.quantile(null, .95)),
               lag_score_r=float(np.corrcoef(ref.mean(1), A.mean(1))[0, 1]))
    p = test["patient"]
    out["r_patients"] = float(np.corrcoef(ref[iu], K.lead_lag_matrix(W, np.flatnonzero(p))[iu])[0, 1])
    out["r_controls"] = float(np.corrcoef(ref[iu], K.lead_lag_matrix(W, np.flatnonzero(~p))[iu])[0, 1])
    if test.get("strata") is not None:
        lab = np.asarray(test["strata"]).astype(str)
        out["r_by_scanner"] = {u: float(np.corrcoef(ref[iu], K.lead_lag_matrix(W, np.flatnonzero(lab == u))[iu])[0, 1]) for u in np.unique(lab)}
    blk = K.atlas()["block"][test["regions"]]
    out["lag_score_by_block"] = {b: float(A.mean(1)[blk == b].mean()) for b in K.BLOCKS if (blk == b).any()}
    return out


def main():
    if not (K.HERE / "PLAN_FROZEN.md").exists():
        raise SystemExit("PLAN_FROZEN.md is missing: freeze the plan before looking at the second cohort")
    cobre = K.load_cobre(np.arange(K.N_CORTEX))
    ucla = K.load_ucla()
    ucla["strata"] = ucla["sub"]["scanner"].astype(str).to_numpy()
    p = ucla["patient"]
    sub = ucla["sub"]
    res = dict(cohort=dict(n_patient=int(p.sum()), n_control=int((~p).sum()),
                           by_scanner={u: dict(patient=int((p & (ucla["strata"] == u)).sum()), control=int((~p & (ucla["strata"] == u)).sum()))
                                       for u in np.unique(ucla["strata"])},
                           fd=dict(patient=float(sub["fd"][p].mean()), control=float(sub["fd"][~p].mean())),
                           frames=dict(patient=float(sub["frames"][p].mean()), control=float(sub["frames"][~p].mean())),
                           age=dict(patient=float(sub["age"][p].mean()), control=float(sub["age"][~p].mean()))))
    res["transfer"], scores = transfer(cobre, ucla)
    # person-level tests on the transferred scores (models never saw UCLA): group, adjusted for covariates and scanner
    extra = controls.strata_covariates(ucla)
    ok = np.isfinite(scores["ar2"])
    res["transfer"]["group_tests"] = {
        name: dict(d=K.cohen_d(y[p & ok], y[~p & ok]), unadjusted=K.ols(y, np.column_stack([np.ones(len(y)), p.astype(float)])),
                   adjusted=K.ols(y, K.design(sub, extra)))
        for name, y in dict(r2_ar2=scores["ar2"], gain_var=scores["var2"] - scores["ar2"], gain_pooled=scores["sep_tuned"] - scores["ar2"],
                            lead_lag_gain=scores["var_forward"] - scores["var_symmetric"]).items()}
    res["pattern"] = pattern(np.load(K.RESULTS / "leadlag_cobre100.npy"), ucla)
    (K.RESULTS / "replication_ucla.json").write_text(json.dumps(res, indent=1))
    t = res["transfer"]
    print("UCLA", res["cohort"])
    for k, v in t["models"].items():
        g = t["gain_over_ar2"].get(k, {}).get("all")
        print(f"  transfer {k:14s} R2 {v['all']['mean']:.4f} patients {v['patient']['mean']:.4f} controls {v['control']['mean']:.4f}" +
              (f" gain {g['mean']:+.4f} [{g['lo']:+.4f}, {g['hi']:+.4f}] wins {g['wins']}/{g['n']}" if g else ""))
    print("  transfer lead-lag gain", t["lead_lag_gain"]["all"], "\n  symmetric gain", t["symmetric_gain"]["all"])
    print("  gain by scanner", {k: (round(v["mean"], 4), round(v["lo"], 4), round(v["hi"], 4), v["n"]) for k, v in t["gain_over_ar2"]["var2"].items()})
    print("  group tests", json.dumps(t["group_tests"], indent=1))
    print("  pattern", res["pattern"])
    controls.show(controls.run(ucla, "ucla"))


if __name__ == "__main__":
    main()
