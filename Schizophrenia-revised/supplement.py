"""Post hoc supplement to the UCLA replication: numbers asked for by the adversarial review (REVIEW_FINDINGS.md).

    ./py supplement.py        writes results/supplement_ucla.json and results/supplement_ucla.log

EVERYTHING here was added AFTER the UCLA outcomes were seen. Nothing in this file is part of PLAN_FROZEN.md, and
every block of the output carries "post_hoc": true. The frozen code (core.py, controls.py, replicate.py) is
imported, never edited, so models, covariates (age, sex, mean framewise displacement, kept frames, and scanner in
UCLA), the Freedman-Lane permutation regression (core.ols, 5,000 permutations) and the bootstrap (core.boot_mean,
10,000 resamples of people) are identical to the planned analysis. Only group-level aggregates are written.

Blocks of the output (review finding in brackets):

  transfer_group_tests [2, 7]  models fitted on COBRE only, scored on each UCLA person (replicate.transfer, re-run;
                       the run stops if the means differ from results/replication_ucla.json). Patients minus
                       controls for AR(2) R2, VAR(2) R2 and three gains over AR(2): unadjusted; adjusted; adjusted
                       plus global-signal amplitude; inside each scanner; the low-motion half
                       (framewise displacement at or below the cohort median, as controls.person_level).
  harder_baseline [10] COBRE-fitted VAR(2) minus the UCLA-fitted, cross-validated AR(2) of the same person.
                       Person order of results/per_subject/controls_ucla.npz is checked twice: its `patient`
                       vector equals the loader's, and the within-UCLA AR(2) is recomputed here (same folds,
                       seed 0) and must equal the saved `ar2` person by person.
  h3 [3]               tuned VAR minus 20 components, 40 components, tuned components and the tuned pooled model,
                       within UCLA and within COBRE (100 regions), and the plan's drop rule: "tuned VAR beats both
                       simpler models [the pooled model and 20 shared components] by more than .005 (lower
                       interval bound above .005)", applied to transfer and to within-UCLA.
  ghost [9]            counts of the dataset's ghost flag by group; within-UCLA AR(2) R2 group difference with
                       the flag as an extra covariate.
  medication [1]       counts only, from the public phenotype/medication.tsv of OpenNeuro ds000030 (fetched into
                       data/ucla/ if absent). The table has one row per participant and, for up to 20 entries,
                       the columns med_nameK, med_dosK, med_useK, med_daysK, med_durK, med_prnK. Rule: a person
                       "has at least one named medication" if any med_name1..med_name20 cell is non-empty after
                       stripping, not counting the entry "ECT" (a procedure, not a drug). No column separates
                       antipsychotics; an entry counts as an antipsychotic if its name contains one of the
                       generic names in ANTIPSYCHOTICS (brand-only entries are mapped in BRAND_ONLY). Current
                       use, dose and duration are NOT taken into account.
  low_autocorrelation [9]  scans whose median (over regions) lag-1 autocorrelation is below .2, recomputed as in
                       data/prepare_ucla.py (adjacent kept frames of the z-scored series). The transfer gain and
                       the adjusted within-UCLA AR(2) difference are repeated without them.
  lookahead_simulation [12]  simulation, no cohort data: white noise of the COBRE scan length with a confound set
                       regressed out over the whole scan, then the project's cross-validated AR(2) and VAR(2),
                       against the same noise without regression (97 simulated people, as in COBRE).
"""

import json
import sys
import urllib.request

import numpy as np
import pandas as pd

import controls
import core as K
import replicate

NOTE = "Post hoc: added after the UCLA outcomes were seen; not part of PLAN_FROZEN.md."
MED_URL = "https://raw.githubusercontent.com/OpenNeuroDatasets/ds000030/1.0.0/phenotype/medication.tsv"
MED_FILE = K.DATA / "ucla" / "medication.tsv"
ANTIPSYCHOTICS = ["aripiprazole", "asenapine", "clozapine", "fluphenazine", "haloperidol", "iloperidone", "loxapine",
                  "olanzapine", "paliperidone", "quetiapine", "risperidone", "thiothixene", "ziprasidone"]
BRAND_ONLY = {"saphris": "asenapine"}              # entries that give a brand name without the generic name
NOT_A_DRUG = {"ect"}
LOW_LAG1 = 0.2
TOL = 1e-9


# ---------------------------------------------------------------- helpers

def block(**kw):
    return dict(post_hoc=True, note=NOTE, **kw)


def group_tests(y, co, gs_amp):
    """Patients minus controls for one person-level score, with the adjustments of controls.person_level.

    Each entry has beta, t, permutation p, n, n_patient and n_control. Inside a scanner the scanner dummies drop out.
    """
    y = np.asarray(y, float)
    sub, p = co["sub"], co["patient"]
    extra = controls.strata_covariates(co)
    ok = np.isfinite(y)

    def counts(m):
        return dict(n_patient=int((p & m & ok).sum()), n_control=int((~p & m & ok).sum()))

    every = np.ones(len(y), bool)
    out = dict(
        mean_patient=float(np.nanmean(y[p])), mean_control=float(np.nanmean(y[~p])), d=K.cohen_d(y[p & ok], y[~p & ok]),
        unadjusted=dict(K.ols(y, np.column_stack([np.ones(len(y)), p.astype(float)])), **counts(every)),
        adjusted=dict(K.ols(y, K.design(sub, extra)), **counts(every)),
        adjusted_plus_gs=dict(K.ols(y, K.design(sub, [*extra, gs_amp])), **counts(every)))
    low = (sub["fd"] <= sub["fd"].median()).to_numpy()
    out["low_motion_half"] = dict(K.ols(y[low], K.design(sub[low].reset_index(drop=True), [e[low] for e in extra])), **counts(low))
    if co.get("strata") is not None:
        lab = np.asarray(co["strata"]).astype(str)
        for u in np.unique(lab):
            m = lab == u
            out[f"scanner_{u}"] = dict(K.ols(y[m], K.design(sub[m].reset_index(drop=True))), **counts(m))
    return out


def adjusted_without(y, co, drop, extra_cov=()):
    """Adjusted group difference (with scanner) after leaving out the people marked in `drop`."""
    keep = ~np.asarray(drop, bool)
    sub, p = co["sub"], co["patient"]
    extra = [e[keep] for e in [*controls.strata_covariates(co), *extra_cov]]
    return dict(K.ols(np.asarray(y)[keep], K.design(sub[keep].reset_index(drop=True), extra)),
                n_patient=int((p & keep).sum()), n_control=int((~p & keep).sum()))


def lag1_median(series, frames):
    """Median over regions of the lag-1 autocorrelation of one scan, using only pairs of adjacent kept frames.

    As in data/prepare_ucla.py: the series is z-scored over kept frames, so the mean product of adjacent frames is used.
    """
    adj = np.diff(frames) == 1
    return float(np.median((series[:-1][adj] * series[1:][adj]).mean(0)))


def h3_drop(lo_pooled, lo_pc20, margin=controls.TIE):
    """The plan's H3 drop rule: tuned VAR beats BOTH simpler models with a lower interval bound above the margin."""
    return bool(lo_pooled > margin and lo_pc20 > margin)


def medication_flags(med):
    """Per row of the medication table: any named medication, any antipsychotic; and the antipsychotic names seen."""
    cols = sorted(c for c in med.columns if c.startswith("med_name"))
    named, anti, seen = [], [], set()
    for _, row in med[cols].iterrows():
        names = [str(v).strip().lower() for v in row if isinstance(v, str) and v.strip()]
        names = [n for n in names if n not in NOT_A_DRUG]
        hits = {a for n in names for a in ANTIPSYCHOTICS if a in n} | {g for n in names for b, g in BRAND_ONLY.items() if b in n}
        seen |= hits
        named.append(bool(names))
        anti.append(bool(hits))
    return np.array(named), np.array(anti), sorted(seen)


def fetch_medication(tries=6):
    if MED_FILE.exists() and MED_FILE.stat().st_size > 1000:
        return
    import time
    err = None
    for k in range(tries):
        try:
            MED_FILE.write_bytes(urllib.request.urlopen(MED_URL, timeout=60).read())
            return
        except Exception as e:                                  # 403, 5xx and timeouts are usually temporary
            err = e
            time.sleep(10 * (k + 1))
    raise SystemExit(f"could not fetch {MED_URL}: {err}")


def simulate_lookahead(n_people=97, n_frames=150, n_regions=100, n_cosine=6, seed=0):
    """White noise with whole-scan confound regression, scored with the project's cross-validation.

    Confounds per simulated person: intercept, n_cosine slow cosines (drift below .01 Hz at TR 2 s and 150 frames),
    6 motion parameters (random walks with coefficient .95), white-matter and ventricle signals (AR(1), .5).
    The data have no structure in time, so any held-out R2 above the no-regression control is look-ahead from the
    regression (each cleaned frame depends on the frames after it). No scrubbing is simulated.
    """
    rng = np.random.default_rng(seed)
    t = np.arange(n_frames)
    drift = np.column_stack([np.cos(np.pi * k * (2 * t + 1) / (2 * n_frames)) for k in range(1, n_cosine + 1)])

    def ar1(a, k):
        e = rng.standard_normal((n_frames, k))
        for i in range(1, n_frames):
            e[i] += a * e[i - 1]
        return e

    raw, clean = [], []
    for _ in range(n_people):
        x = rng.standard_normal((n_frames, n_regions))
        C = np.column_stack([np.ones(n_frames), drift, ar1(.95, 6), ar1(.5, 2)])
        r = x - C @ np.linalg.lstsq(C, x, rcond=None)[0]
        raw.append((x - x.mean(0)) / x.std(0))
        clean.append((r - r.mean(0)) / r.std(0))
    patient = np.arange(n_people) % 2 == 0                      # only used to stratify the folds
    out = dict(settings=dict(n_people=n_people, n_frames=n_frames, n_regions=n_regions, n_confounds=int(C.shape[1]),
                             confounds="intercept, %d slow cosines, 6 random-walk motion parameters (.95), 2 AR(1) tissue signals (.5)" % n_cosine,
                             models="AR(2) and VAR(2) ridge .05, 5 folds of people, 1 frame ahead", seed=seed, scrubbing=False))
    for name, series in (("confounds_regressed", clean), ("no_regression", raw)):
        co = dict(series=series, frames=[t] * n_people)
        s, _ = K.cross_validate(K.cohort_windows(co, 1, 2), patient, {"ar2": lambda: K.AR(2), "var2": lambda: K.VAR(2, 0.05)}, 0)
        out[name] = dict(ar2_r2=K.boot_mean(s["ar2"]), var2_r2=K.boot_mean(s["var2"]), var2_minus_ar2=K.boot_mean(s["var2"] - s["ar2"]))
    c, r = out["confounds_regressed"], out["no_regression"]
    out["bias_from_regression"] = dict(                      # regressed minus the no-regression control (same noise draws)
        ar2_r2=c["ar2_r2"]["mean"] - r["ar2_r2"]["mean"], var2_minus_ar2=c["var2_minus_ar2"]["mean"] - r["var2_minus_ar2"]["mean"],
        reading="AR(2) R2 that appears on pure noise; the VAR(2) gain is negative on noise with or without regression "
                "(overfitting), so the regression adds no spurious gain")
    return out


class Tee:
    def __init__(self, *streams):
        self.streams = streams

    def write(self, s):
        for f in self.streams:
            f.write(s)

    def flush(self):
        for f in self.streams:
            f.flush()


# ---------------------------------------------------------------- run

def main():
    log = open(K.RESULTS / "supplement_ucla.log", "w")
    sys.stdout = Tee(sys.__stdout__, log)
    print(NOTE)
    cobre = K.load_cobre(np.arange(K.N_CORTEX))
    ucla = K.load_ucla()
    ucla["strata"] = ucla["sub"]["scanner"].astype(str).to_numpy()
    sub, p = ucla["sub"], ucla["patient"]
    gs_amp = np.array([x.mean(1).std() for x in ucla["series"]])
    saved = json.loads((K.RESULTS / "replication_ucla.json").read_text())["transfer"]
    res = dict(post_hoc=True, note=NOTE, source="supplement.py", n_patient=int(p.sum()), n_control=int((~p).sum()))

    # 1. transfer scores, re-run and checked against the saved replication
    _, s = replicate.transfer(cobre, ucla)
    worst = 0.0
    for k, v in saved["models"].items():
        diff = abs(float(np.nanmean(s[k])) - v["all"]["mean"])
        worst = max(worst, diff)
        if not diff < TOL:
            raise SystemExit(f"transfer mean of {k} is {np.nanmean(s[k])!r} but replication_ucla.json has {v['all']['mean']!r}")
    ys = dict(r2_ar2=s["ar2"], r2_var2=s["var2"], gain_var2=s["var2"] - s["ar2"], gain_var_tuned=s["var_tuned"] - s["ar2"],
              gain_pooled=s["sep_tuned"] - s["ar2"])
    tests = {k: group_tests(y, ucla, gs_amp) for k, y in ys.items()}
    for mine, theirs in (("r2_ar2", "r2_ar2"), ("gain_var2", "gain_var"), ("gain_pooled", "gain_pooled")):
        for kind in ("unadjusted", "adjusted"):
            a, b = tests[mine][kind], saved["group_tests"][theirs][kind]
            if abs(a["beta"] - b["beta"]) > TOL or abs(a["p"] - b["p"]) > TOL:
                raise SystemExit(f"group test {mine} {kind} differs from replication_ucla.json: {a} against {b}")
    res["transfer_group_tests"] = block(
        what="Patients minus controls on transfer scores (models fitted on COBRE only). beta is the patient coefficient.",
        adjusted_for="age, sex, mean framewise displacement, kept frames, scanner (core.design, controls.strata_covariates)",
        check=dict(means_match_replication_ucla=True, largest_abs_difference=worst, tolerance=TOL,
                   group_tests_match_replication_ucla=True),
        outcomes=tests)
    print(f"1. transfer means match replication_ucla.json (largest difference {worst:.1e}); patients minus controls:")
    kinds = [k for k in tests["r2_ar2"] if isinstance(tests["r2_ar2"][k], dict)]
    for name, r in tests.items():
        print(f"  {name:15s} " + " | ".join(f"{k} {r[k]['beta']:+.4f} p {r[k]['p']:.4f} ({r[k]['n_patient']}/{r[k]['n_control']})" for k in kinds))

    # 2. harder baseline: COBRE-fitted VAR(2) against AR(2) fitted within UCLA
    z = np.load(K.RESULTS / "per_subject" / "controls_ucla.npz")
    W = K.cohort_windows(ucla, 1, 2)
    again, _ = K.cross_validate(W, p, {"ar2": lambda: K.AR(2)}, 0)
    order = dict(patient_vector_equal=bool(len(z["patient"]) == len(p) and (z["patient"] == p).all()),
                 recomputed_ar2_max_abs_difference=float(np.abs(again["ar2"] - z["ar2"]).max()),
                 r_with_transfer_ar2=float(np.corrcoef(z["ar2"], s["ar2"])[0, 1]))
    if not (order["patient_vector_equal"] and order["recomputed_ar2_max_abs_difference"] < 1e-8):
        raise SystemExit(f"person order of controls_ucla.npz does not match the loader: {order}")
    res["harder_baseline"] = block(
        what="COBRE-fitted VAR(2) R2 minus UCLA-fitted AR(2) R2 (5 folds within UCLA), same person",
        order_check=dict(order, how="patient vector identical; within-UCLA AR(2) recomputed with the same folds and equal person by person"),
        ucla_fitted_ar2=K.boot_mean(z["ar2"]), cobre_fitted_ar2=K.boot_mean(s["ar2"]),
        cobre_var2_minus_ucla_ar2=replicate._by(s["var2"] - z["ar2"], ucla),
        cobre_var_tuned_minus_ucla_ar2=K.boot_mean(s["var_tuned"] - z["ar2"]),
        cobre_var2_minus_cobre_ar2=K.boot_mean(s["var2"] - s["ar2"]))
    hb = res["harder_baseline"]["cobre_var2_minus_ucla_ar2"]["all"]
    print(f"2. COBRE VAR(2) minus UCLA-fitted AR(2): {hb['mean']:+.4f} [{hb['lo']:+.4f}, {hb['hi']:+.4f}] wins {hb['wins']}/{hb['n']}; order check {order}")

    # 3. H3 with the pre-specified baseline
    pairs = dict(var_tuned_minus_pc20="pc20", var_tuned_minus_pc40="pc40", var_tuned_minus_pc_tuned="pc_tuned",
                 var_tuned_minus_sep_tuned="sep_tuned")
    h3 = {}
    for name in ("ucla", "cobre100"):
        q = np.load(K.RESULTS / "per_subject" / f"controls_{name}.npz")
        h3[f"within_{name}"] = {k: controls.paired(q["var_tuned"], q[b]) for k, b in pairs.items()}
    lo_t = dict(pooled=saved["var_tuned_minus_sep_tuned"]["lo"], pc20=saved["var_tuned_minus_pc20"]["lo"])
    lo_w = dict(pooled=h3["within_ucla"]["var_tuned_minus_sep_tuned"]["lo"], pc20=h3["within_ucla"]["var_tuned_minus_pc20"]["lo"])
    lo_c = dict(pooled=h3["within_cobre100"]["var_tuned_minus_sep_tuned"]["lo"], pc20=h3["within_cobre100"]["var_tuned_minus_pc20"]["lo"])
    res["h3"] = block(
        rule="PLAN_FROZEN.md H3, dropped if: tuned VAR beats both simpler models (pooled and 20 shared components) by more than .005 (lower interval bound above .005)",
        margin=controls.TIE, **h3,
        transfer=dict(var_tuned_minus_sep_tuned=saved["var_tuned_minus_sep_tuned"], var_tuned_minus_pc20=saved["var_tuned_minus_pc20"],
                      source="results/replication_ucla.json"),
        drop_rule=dict(transfer=dict(dropped=h3_drop(lo_t["pooled"], lo_t["pc20"]), lower_bounds=lo_t),
                       within_ucla=dict(dropped=h3_drop(lo_w["pooled"], lo_w["pc20"]), lower_bounds=lo_w),
                       within_cobre100_for_reference=dict(dropped=h3_drop(lo_c["pooled"], lo_c["pc20"]), lower_bounds=lo_c)))
    print("3. H3, tuned VAR minus simpler model:")
    for c in ("within_ucla", "within_cobre100"):
        print(f"  {c}: " + " | ".join(f"{k[16:]} {v['mean']:+.4f} [{v['lo']:+.4f}, {v['hi']:+.4f}] {v['wins']}/{v['n']}" for k, v in h3[c].items()))
    print("  drop rule", json.dumps(res["h3"]["drop_rule"]))

    # 4. ghost flag
    ghost = sub["ghost"].to_numpy() == 1
    res["ghost"] = block(
        counts=dict(patient=dict(flagged=int((ghost & p).sum()), not_flagged=int((~ghost & p).sum())),
                    control=dict(flagged=int((ghost & ~p).sum()), not_flagged=int((~ghost & ~p).sum()))),
        within_ucla_r2_ar2=dict(adjusted=dict(K.ols(z["ar2"], K.design(sub, controls.strata_covariates(ucla))), n_patient=int(p.sum()), n_control=int((~p).sum())),
                                adjusted_plus_ghost=dict(K.ols(z["ar2"], K.design(sub, [*controls.strata_covariates(ucla), ghost.astype(float)])),
                                                         n_patient=int(p.sum()), n_control=int((~p).sum()))),
        transfer_gain_var2_adjusted_plus_ghost=dict(K.ols(ys["gain_var2"], K.design(sub, [*controls.strata_covariates(ucla), ghost.astype(float)])),
                                                    n_patient=int(p.sum()), n_control=int((~p).sum())))
    g = res["ghost"]
    print("4. ghost flag", g["counts"], "| within-UCLA AR(2) R2 with the flag as covariate:",
          f"{g['within_ucla_r2_ar2']['adjusted_plus_ghost']['beta']:+.4f} p {g['within_ucla_r2_ar2']['adjusted_plus_ghost']['p']:.4f}")

    # 5. medication (counts only)
    fetch_medication()
    med = pd.read_csv(MED_FILE, sep="\t", dtype=str)
    idx = pd.Series(np.arange(len(med)), index=med["participant_id"]).reindex(sub["id"])
    if idx.isna().any() or not med["participant_id"].is_unique:
        raise SystemExit(f"{int(idx.isna().sum())} analysed people are missing from medication.tsv, or ids repeat")
    named, anti, seen = medication_flags(med.iloc[idx.to_numpy(int)])      # analysed people only, in the loader's order

    def two(flag):
        return dict(patient=dict(yes=int((flag & p).sum()), no=int((~flag & p).sum())),
                    control=dict(yes=int((flag & ~p).sum()), no=int((~flag & ~p).sum())))

    res["medication"] = block(
        source=MED_URL, rule="at least one non-empty med_name1..med_name20 entry other than 'ECT'; current use, dose and duration not considered",
        at_least_one_named_medication=two(named), at_least_one_antipsychotic=two(anti),
        antipsychotic_names_counted=seen, antipsychotic_names_searched=ANTIPSYCHOTICS,
        antipsychotic_rule="entry name contains one of the generic names searched (or the brand-only name Saphris = asenapine); no column of the table marks drug class")
    print("5. medication: named", res["medication"]["at_least_one_named_medication"], "| antipsychotic", res["medication"]["at_least_one_antipsychotic"], seen)

    # 6. scans with abnormally low lag-1 autocorrelation
    lag1 = np.array([lag1_median(x, f) for x, f in zip(ucla["series"], ucla["frames"])])
    lowac = lag1 < LOW_LAG1
    keep = ~lowac
    res["low_autocorrelation"] = block(
        rule=f"median over regions of lag-1 autocorrelation (adjacent kept frames) below {LOW_LAG1}",
        n_flagged=int(lowac.sum()), matches_readme_count_of_7=bool(lowac.sum() == 7),
        flagged_by_group=dict(patient=int((lowac & p).sum()), control=int((lowac & ~p).sum())),
        lag1_median_over_people=float(np.median(lag1)), lag1_min=float(lag1.min()),
        transfer_gain_var2=dict(all_scans=K.boot_mean(ys["gain_var2"]), without_flagged=K.boot_mean(ys["gain_var2"][keep]),
                                flagged_only_mean=float(ys["gain_var2"][lowac].mean()) if lowac.any() else None),
        within_ucla_r2_ar2_adjusted=dict(all_scans=res["ghost"]["within_ucla_r2_ar2"]["adjusted"], without_flagged=adjusted_without(z["ar2"], ucla, lowac)),
        transfer_r2_ar2_adjusted_without_flagged=adjusted_without(ys["r2_ar2"], ucla, lowac),
        transfer_gain_var2_adjusted_without_flagged=adjusted_without(ys["gain_var2"], ucla, lowac))
    la = res["low_autocorrelation"]
    print(f"6. low autocorrelation: {la['n_flagged']} scans flagged {la['flagged_by_group']}; transfer gain without them",
          "{mean:+.4f} [{lo:+.4f}, {hi:+.4f}] wins {wins}/{n}".format(**la["transfer_gain_var2"]["without_flagged"]),
          "| within-UCLA AR(2) adjusted without them {beta:+.4f} p {p:.4f} ({n_patient}/{n_control})".format(**la["within_ucla_r2_ar2_adjusted"]["without_flagged"]))

    def save():
        (K.RESULTS / "supplement_ucla.json").write_text(json.dumps(res, indent=1))

    save()                                                       # items 1 to 6 are on disk before the simulation starts

    # 7. look-ahead from whole-scan confound regression (simulation)
    sim = simulate_lookahead(n_frames=int(np.load(K.DATA / "cobre_ts.npz")["ts"].shape[1]))
    res["lookahead_simulation"] = block(simulation=True, what="white noise, confounds regressed out over the whole scan; held-out R2 that appears", **sim)
    for k in ("confounds_regressed", "no_regression"):
        print(f"7. simulation, {k}: AR(2) R2 {sim[k]['ar2_r2']['mean']:+.4f} [{sim[k]['ar2_r2']['lo']:+.4f}, {sim[k]['ar2_r2']['hi']:+.4f}]"
              f" | VAR(2) minus AR(2) {sim[k]['var2_minus_ar2']['mean']:+.4f} [{sim[k]['var2_minus_ar2']['lo']:+.4f}, {sim[k]['var2_minus_ar2']['hi']:+.4f}]")
    print("7. simulation, regressed minus control: AR(2) R2 {ar2_r2:+.4f} | VAR(2) minus AR(2) {var2_minus_ar2:+.4f}".format(**sim["bias_from_regression"]))
    save()
    print("wrote results/supplement_ucla.json")


if __name__ == "__main__":
    main()
