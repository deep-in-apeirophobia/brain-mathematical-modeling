"""Thalamus versus sensorimotor cortex: one signed contrast fixed in advance, instead of data-driven states.

PRE-SPECIFIED DEFINITIONS. Written on 2027-01-01 before any patient-control difference of these measures was
computed. They are not to be changed afterwards; the same function runs unchanged on the second cohort.

Signals, per person, over the kept (low-motion) frames t = 1..n, x_i(t) z-scored per region:
    raw        T(t) = z[ mean_{i in thalamus} x_i(t) ],   S(t) = z[ mean_{i in sensorimotor} x_i(t) ]
    centred    the same after x_i(t) <- x_i(t) - mean_j x_j(t)   (mean over ALL regions at each frame)
    netcentred (COBRE only, continuity with the earlier review) regions are averaged into networks, the mean over
               the networks at each frame is subtracted, T and S are the thalamus and sensorimotor network signals
    z[.] = z-score over the person's kept frames. Only two index lists are needed (plus network labels for the
    third version), so any parcellation works.

Measures, per person and version:
    (a) r         = Pearson correlation of T and S over kept frames (ordinary static connectivity; the baseline).
                    Group tests use the Fisher transform r_z = atanh(r).
    (b) occ       = share of kept frames with  T > c and S < -c  (occ_up_down)  or  T < -c and S > c  (occ_down_up),
                    c = 0.5.  occ_asym = occ_up_down - occ_down_up.
    (c) dwell     = (opposition frames) / (opposition episodes), an episode being a maximal set of consecutive
                    opposition frames of either sign inside one run of consecutive kept frames. Undefined (dropped)
                    for a person with no opposition frame.
    (d) expected under "nothing but connectivity":
        occ_gauss = 2 P(X > c, Y < -c) for a bivariate standard Gaussian with the person's own r (exact integral)
        occ_surr, dwell_surr = mean over 500 phase-randomised surrogates: the same random phase is added to the
                    Fourier coefficients of T and S (Prichard and Theiler 1994), which keeps both power spectra and
                    the cross-spectrum, hence r exactly. The surrogate is built on the kept frames taken as one
                    series, and episodes are counted with the same run boundaries as in the data.
        EXCESS    occ_excess_gauss = occ - occ_gauss;  occ_excess_surr = occ - occ_surr;
                  dwell_excess_surr = dwell - dwell_surr.
    A state claim needs (1) an excess different from zero and (2) a patient-control difference in that excess.

Group tests: patient minus control, core.design covariates (age, sex, mean framewise displacement, kept frames),
core.ols Freedman-Lane permutation p (5000), Cohen's d, stratified bootstrap 95% interval of the raw difference.
Repeated with the global-signal amplitude added as a covariate.

Vigilance proxies (no eye tracking or EEG exists): gs_amp = SD over kept frames of the mean over regions of the
z-scored signals (its square is the mean of the whole correlation matrix, diagonal included, so it is also mean
connectivity); first versus second half of the scan (split at half the scan length in acquired frames; a half
needs at least 20 kept frames; T and S keep their whole-scan z-scores); correlations across people.

Primary state tests: occ_excess_surr and dwell_excess_surr, raw and centred (four tests, Bonferroni 0.0125).
Everything else is secondary. The drop rule is in THALAMUS.md.
"""

import json
import sys
from pathlib import Path

import numpy as np
from scipy import integrate, stats

import core

C_THR = 0.5          # opposition threshold in SD
N_SURR = 500         # surrogates per person and version
N_PERM = 5000        # permutations per group test
MIN_HALF = 20        # kept frames needed in a scan half
SEED = 2027
STATE = ("occ_excess_surr", "dwell_excess_surr")
MEASURES = ("r", "r_z", "occ", "occ_up_down", "occ_down_up", "occ_asym", "dwell", "occ_gauss", "occ_surr",
            "dwell_surr", "occ_excess_gauss", "occ_excess_surr", "dwell_excess_surr")
HALF_MEASURES = ("r_z", "occ", "occ_excess_surr")


# ---------------------------------------------------------------- signals and measures of one person

def zscore(x):
    x = np.asarray(x, float)
    sd = x.std(0)
    return (x - x.mean(0)) / np.where(sd > 0, sd, 1.0)


def contrast_signals(x, thal_idx, smn_idx, mode="raw", blocks=None):
    """T and S of one person. x: kept frames x regions. mode: raw, centred or netcentred."""
    x = zscore(x)
    if mode == "centred":
        x = x - x.mean(1, keepdims=True)
    if mode == "netcentred":
        blocks = np.asarray(blocks)
        bt, bs = blocks[thal_idx[0]], blocks[smn_idx[0]]
        if set(np.flatnonzero(blocks == bt)) != set(thal_idx) or set(np.flatnonzero(blocks == bs)) != set(smn_idx):
            raise ValueError("netcentred needs the thalamus and sensorimotor lists to be whole networks")
        labels = list(dict.fromkeys(blocks.tolist()))
        y = np.column_stack([x[:, blocks == b].mean(1) for b in labels])
        y = y - y.mean(1, keepdims=True)
        return zscore(y[:, labels.index(bt)]), zscore(y[:, labels.index(bs)])
    if mode not in ("raw", "centred"):
        raise ValueError(mode)
    return zscore(x[:, thal_idx].mean(1)), zscore(x[:, smn_idx].mean(1))


def opposition(T, S, c=C_THR):
    """Boolean frames: (T up, S down), (T down, S up)."""
    return (T > c) & (S < -c), (T < -c) & (S > c)


def dwell(ind, run_start):
    """Mean length of episodes of consecutive True frames. ind: (..., n). run_start: True at the first frame of a run."""
    ind = np.asarray(ind, bool)
    prev = np.zeros_like(ind)
    prev[..., 1:] = ind[..., :-1]
    starts = (ind & ~(prev & ~np.asarray(run_start, bool))).sum(-1)
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.where(starts > 0, ind.sum(-1) / np.maximum(starts, 1), np.nan)


def gauss_occupancy(r, c=C_THR):
    """2 P(X > c, Y < -c) for a standard bivariate Gaussian with correlation r."""
    r = float(np.clip(r, -0.999999, 0.999999))
    s = np.sqrt(1 - r * r)
    f = lambda x: stats.norm.pdf(x) * stats.norm.cdf((-c - r * x) / s)
    return 2 * integrate.quad(f, c, np.inf, epsabs=1e-10)[0]


def phase_surrogates(T, S, n, rng):
    """n surrogate pairs with the power spectra of T and S and their cross-spectrum (so their correlation) kept."""
    X = np.fft.rfft(np.stack([T - T.mean(), S - S.mean()]), axis=1)
    e = np.exp(2j * np.pi * rng.random((n, X.shape[1])))
    e[:, 0] = 1
    if len(T) % 2 == 0:
        e[:, -1] = rng.choice([-1.0, 1.0], n)
    return (np.fft.irfft(X[0] * e, len(T), axis=1) + T.mean(), np.fft.irfft(X[1] * e, len(T), axis=1) + S.mean())


def person_measures(x, frames, thal_idx, smn_idx, mode, blocks, half_at, n_surr, rng):
    T, S = contrast_signals(x, thal_idx, smn_idx, mode, blocks)
    run_start = np.r_[True, np.diff(frames) > 1]
    up, dn = opposition(T, S)
    opp = up | dn
    r = float(np.corrcoef(T, S)[0, 1])
    Ts, Ss = phase_surrogates(T, S, n_surr, rng)
    us, ds = opposition(Ts, Ss)
    opp_s = us | ds
    occ_s, dw_s = opp_s.mean(1), dwell(opp_s, run_start)
    dw_surr = float(np.nanmean(dw_s)) if np.isfinite(dw_s).any() else np.nan
    dw = float(dwell(opp, run_start))
    m = dict(r=r, r_z=float(np.arctanh(np.clip(r, -0.999999, 0.999999))), occ=float(opp.mean()),
             occ_up_down=float(up.mean()), occ_down_up=float(dn.mean()), occ_asym=float(up.mean() - dn.mean()),
             dwell=dw, occ_gauss=gauss_occupancy(r), occ_surr=float(occ_s.mean()), dwell_surr=dw_surr)
    m.update(occ_excess_gauss=m["occ"] - m["occ_gauss"], occ_excess_surr=m["occ"] - m["occ_surr"],
             dwell_excess_surr=dw - dw_surr,
             occ_outside95=float(not np.quantile(occ_s, .025) <= m["occ"] <= np.quantile(occ_s, .975)),
             dwell_outside95=(float(not np.nanquantile(dw_s, .025) <= dw <= np.nanquantile(dw_s, .975))
                              if np.isfinite(dw) and np.isfinite(dw_surr) else np.nan))
    for h, mask in (("h1", frames < half_at), ("h2", frames >= half_at)):
        ok = mask.sum() >= MIN_HALF
        rh = np.corrcoef(T[mask], S[mask])[0, 1] if ok else np.nan
        m[f"r_z_{h}"] = float(np.arctanh(np.clip(rh, -0.999999, 0.999999))) if ok else np.nan
        m[f"occ_{h}"] = float(opp[mask].mean()) if ok else np.nan
        m[f"occ_excess_surr_{h}"] = float(opp[mask].mean() - opp_s[:, mask].mean()) if ok else np.nan
    return m


def global_signal(x, frames, half_at):
    g = zscore(x).mean(1)
    out = dict(gs_amp=float(g.std()))
    for h, mask in (("h1", frames < half_at), ("h2", frames >= half_at)):
        out[f"gs_amp_{h}"] = float(g[mask].std()) if mask.sum() >= MIN_HALF else np.nan
    return out


# ---------------------------------------------------------------- statistics over people

def _design(sub, extra=()):
    """core.design, with covariates that are constant in this set of people dropped."""
    with np.errstate(invalid="ignore", divide="ignore"):
        X = core.design(sub, extra)
    return X[:, np.isfinite(X).all(0)]


def _boot_diff(a, b, n=10000, seed=SEED):
    rng = np.random.default_rng(seed)
    A, B = rng.choice(a, (n, len(a))), rng.choice(b, (n, len(b)))
    diff = A.mean(1) - B.mean(1)
    sp = np.sqrt(((len(a) - 1) * A.var(1, ddof=1) + (len(b) - 1) * B.var(1, ddof=1)) / (len(a) + len(b) - 2))
    with np.errstate(invalid="ignore", divide="ignore"):
        d = diff / sp
    q = lambda v: [float(np.nanquantile(v, .025)), float(np.nanquantile(v, .975))]
    return q(diff), q(d)


def group_test(y, sub, patient, extra=(), n_perm=N_PERM):
    """Patient minus control for one measure: adjusted coefficient, permutation p, Cohen's d, bootstrap interval."""
    y = np.asarray(y, float)
    ok = np.isfinite(y)
    a, b = y[ok & patient], y[ok & ~patient]
    if len(a) < 5 or len(b) < 5:
        return dict(n_patient=int(len(a)), n_control=int(len(b)), skipped="fewer than 5 people in a group")
    X = _design(sub[ok], [np.asarray(e, float)[ok] for e in extra])
    o = core.ols(y[ok], X, 1, n_perm)
    ci, dci = _boot_diff(a, b)
    return dict(n_patient=int(len(a)), n_control=int(len(b)), mean_patient=float(a.mean()), mean_control=float(b.mean()),
                diff=float(a.mean() - b.mean()), diff_ci=ci, d=core.cohen_d(a, b), d_ci=dci, beta=o["beta"], t=o["t"],
                p=o["p"] if n_perm else None)


def one_sample(y, n=10000, seed=SEED):
    """Mean over people against zero: bootstrap interval (core.boot_mean) and a sign-flip p value."""
    y = np.asarray(y, float)
    y = y[np.isfinite(y)]
    if len(y) < 5:
        return dict(n=int(len(y)), skipped="fewer than 5 people")
    out = core.boot_mean(y, n, seed)
    flips = np.random.default_rng(seed).choice([-1.0, 1.0], (n, len(y)))
    out["p"] = float(((np.abs((flips * y).mean(1)) >= abs(y.mean()) - 1e-15).sum() + 1) / (n + 1))
    return out


def _corr(a, b):
    ok = np.isfinite(a) & np.isfinite(b)
    if ok.sum() < 8:
        return dict(n=int(ok.sum()))
    r, p = stats.pearsonr(a[ok], b[ok])
    rho, ps = stats.spearmanr(a[ok], b[ok])
    return dict(n=int(ok.sum()), r=float(r), p=float(p), rho=float(rho), p_rho=float(ps))


def _by_group(fn, y, patient):
    return dict(all=fn(y), patient=fn(y[patient]), control=fn(y[~patient]))


def split_half(y, sub, patient, n_splits=200, seed=SEED):
    """Group effect in two disjoint halves of the people (stratified by diagnosis): the fixed-seed split, and the share
    of n_splits random splits in which both halves have the sign of the full-sample effect."""
    y = np.asarray(y, float)
    rng = np.random.default_rng(seed)
    full = group_test(y, sub, patient, n_perm=0)
    if "skipped" in full:
        return dict(skipped=full["skipped"])
    out, agree = {}, 0
    for k in range(n_splits):
        half = np.zeros(len(y), bool)
        for g in (True, False):
            idx = rng.permutation(np.flatnonzero(patient == g))
            half[idx[:len(idx) // 2]] = True
        res = [group_test(np.where(m, y, np.nan), sub, patient, n_perm=0) for m in (half, ~half)]
        if any("skipped" in q for q in res):
            continue
        if k == 0:
            out["fixed_seed"] = [dict(n_patient=q["n_patient"], n_control=q["n_control"], d=q["d"], beta=q["beta"],
                                      t=q["t"]) for q in res]
        agree += all(np.sign(q["beta"]) == np.sign(full["beta"]) for q in res)
    out["share_both_halves_same_sign_as_full"] = agree / n_splits
    return out


# ---------------------------------------------------------------- the frozen entry point

def run(co, thal_idx, smn_idx, out_name, strata=None, blocks=None, n_surr=N_SURR, n_perm=N_PERM, seed=SEED,
        out_dir=None, figures=True):
    """All measures and tests for one cohort.

    co: cohort dict as core.load_cobre() returns (series, frames, sub, patient). thal_idx, smn_idx: column indices of
    the thalamic and sensorimotor regions in co["series"]. strata: optional label per person (for example scanner);
    group tests are then also run inside each stratum and once with the stratum as a covariate. blocks: optional
    network label per region; adds the network-centred version. Writes results/<out_name>.json (aggregates only) and
    figures/<out_name>_*.png, and returns the result dict.
    """
    thal_idx, smn_idx = np.asarray(thal_idx, int), np.asarray(smn_idx, int)
    sub, patient = co["sub"].reset_index(drop=True), np.asarray(co["patient"], bool)
    n = len(co["series"])
    half_at = (max(int(f.max()) for f in co["frames"]) + 1) / 2
    modes = ["raw", "centred"] + (["netcentred"] if blocks is not None else [])
    per = {m: [] for m in modes}
    gs = []
    for i, (x, f) in enumerate(zip(co["series"], co["frames"])):
        gs.append(global_signal(x, f, half_at))
        for k, m in enumerate(modes):
            per[m].append(person_measures(x, f, thal_idx, smn_idx, m, blocks, half_at, n_surr,
                                          np.random.default_rng([seed, i, k])))
    col = lambda rows, key: np.array([q[key] for q in rows], float)
    gs_amp, gs_h1, gs_h2 = col(gs, "gs_amp"), col(gs, "gs_amp_h1"), col(gs, "gs_amp_h2")
    proxies = dict(gs_amp=gs_amp, gs_amp_drift=gs_h2 - gs_h1, fd=sub["fd"].to_numpy(float))
    if strata is not None:
        strata = np.asarray(strata).astype(str)
        levels = sorted(set(strata))
        dummies = [(strata == s).astype(float) for s in levels[1:]]

    res = dict(cohort=co["name"], n_patient=int(patient.sum()), n_control=int((~patient).sum()), out_name=out_name,
               settings=dict(threshold=C_THR, n_surr=n_surr, n_perm=n_perm, seed=seed, min_half=MIN_HALF,
                             half_at_frame=half_at, n_thalamus=int(len(thal_idx)), n_sensorimotor=int(len(smn_idx)),
                             n_regions=int(co["series"][0].shape[1]), versions=modes,
                             strata=None if strata is None else {s: int((strata == s).sum()) for s in levels}),
               proxies=dict(
                   gs_amp=dict(group=group_test(gs_amp, sub, patient, n_perm=n_perm)),
                   gs_amp_half=dict(first=group_test(gs_h1, sub, patient, n_perm=n_perm),
                                    second=group_test(gs_h2, sub, patient, n_perm=n_perm),
                                    drift=_by_group(one_sample, gs_h2 - gs_h1, patient),
                                    drift_group=group_test(gs_h2 - gs_h1, sub, patient, n_perm=n_perm)),
                   gs_amp_vs_fd=dict(
                       all=_corr(gs_amp, proxies["fd"]), patient=_corr(gs_amp[patient], proxies["fd"][patient]),
                       control=_corr(gs_amp[~patient], proxies["fd"][~patient]))),
               versions={})
    for m in modes:
        V = dict(measures={}, excess_vs_zero={}, halves={}, proxy_corr={}, split_half={})
        for key in MEASURES:
            y = col(per[m], key)
            e = dict(group=group_test(y, sub, patient, n_perm=n_perm),
                     group_gs=group_test(y, sub, patient, [gs_amp], n_perm=n_perm))
            if strata is not None:
                e["within_stratum"] = {s: group_test(np.where(strata == s, y, np.nan), sub, patient, n_perm=n_perm)
                                       for s in levels}
                e["group_stratum_covariate"] = group_test(y, sub, patient, dummies, n_perm=n_perm)
                e["group_stratum_gs"] = group_test(y, sub, patient, dummies + [gs_amp], n_perm=n_perm)
            V["measures"][key] = e
            V["proxy_corr"][key] = {name: dict(all=_corr(y, p), patient=_corr(y[patient], p[patient]),
                                               control=_corr(y[~patient], p[~patient]))
                                    for name, p in proxies.items()}
        for key in ("occ_excess_gauss", "occ_excess_surr", "dwell_excess_surr", "occ_asym"):
            V["excess_vs_zero"][key] = _by_group(one_sample, col(per[m], key), patient)
        V["outside_surrogate_95"] = {k: {g: float(np.nanmean(col(per[m], k)[msk])) for g, msk in
                                         (("all", np.ones(n, bool)), ("patient", patient), ("control", ~patient))}
                                     for k in ("occ_outside95", "dwell_outside95")}
        for key in HALF_MEASURES:
            h1, h2 = col(per[m], key + "_h1"), col(per[m], key + "_h2")
            V["halves"][key] = dict(first=group_test(h1, sub, patient, n_perm=n_perm),
                                    second=group_test(h2, sub, patient, n_perm=n_perm),
                                    first_gs=group_test(h1, sub, patient, [gs_h1], n_perm=n_perm),
                                    drift=_by_group(one_sample, h2 - h1, patient),
                                    drift_group=group_test(h2 - h1, sub, patient, n_perm=n_perm))
        for key in ("r_z", "occ") + STATE:
            V["split_half"][key] = split_half(col(per[m], key), sub, patient, seed=seed)
        res["versions"][m] = V
    res["drop_rule"] = drop_rule(res)

    out_dir = Path(out_dir) if out_dir is not None else core.HERE
    (out_dir / "results").mkdir(parents=True, exist_ok=True)
    (out_dir / "results" / f"{out_name}.json").write_text(json.dumps(_clean(res), indent=1))
    if figures:
        (out_dir / "figures").mkdir(parents=True, exist_ok=True)
        _figures(res, out_dir / "figures", out_name)
    return res


def drop_rule(res, alpha=0.05):
    """The within-cohort parts of the pre-stated drop rule (THALAMUS.md). Part (iii) needs the second cohort."""
    def sig(mode, key, which="group"):
        g = res["versions"].get(mode, {}).get("measures", {}).get(key, {}).get(which, {})
        return bool(g.get("p") is not None and g["p"] < alpha and not (g["diff_ci"][0] <= 0 <= g["diff_ci"][1]))

    which = "group_stratum_covariate" if res["settings"]["strata"] else "group"
    raw = {k: sig("raw", k, which) for k in STATE}
    cen = {m: {k: sig(m, k, which) for k in STATE} for m in res["versions"] if m != "raw"}
    excess = {k: {g: (lambda q: bool("p" in q and q["p"] < alpha))(res["versions"]["raw"]["excess_vs_zero"][k][g])
                  for g in ("all", "patient", "control")} for k in STATE}
    i = not any(raw.values())
    ii = i and any(v for c in cen.values() for v in c.values())
    return dict(test_used=which, raw_excess_group_difference=raw, centred_excess_group_difference=cen,
                raw_excess_differs_from_surrogates=excess,
                i_no_group_difference_in_excess=i, ii_difference_only_after_centring=ii,
                iii_second_cohort="not evaluable inside one cohort", triggered=bool(i or ii))


def _clean(o):
    if isinstance(o, dict):
        return {str(k): _clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [_clean(v) for v in o]
    if isinstance(o, (float, np.floating)):
        return float(o) if np.isfinite(o) else None
    if isinstance(o, (np.integer, np.bool_)):
        return o.item()
    return o


# ---------------------------------------------------------------- figures (group aggregates only)

def _figures(res, folder, out_name):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({"font.size": 8, "axes.spines.top": False, "axes.spines.right": False, "figure.dpi": 150,
                         "axes.titlesize": 9})
    CON, PAT, INK = "#3b6fb6", "#c0504d", "#333333"
    modes = list(res["versions"])
    title = dict(raw="Raw", centred="Centred over regions", netcentred="Centred over networks")

    def bar(a, xs, means, errs, cols, labels):
        a.bar(xs, means, 0.8, color=cols, yerr=errs, error_kw=dict(lw=.8, ecolor=INK))
        a.set_xticks(xs, labels, rotation=35, ha="right")

    # 1: observed against expected occupancy and dwell
    fig, ax = plt.subplots(2, len(modes), figsize=(3.1 * len(modes), 5.4), constrained_layout=True, squeeze=False)
    for j, m in enumerate(modes):
        M = res["versions"][m]["measures"]
        for row, keys, scale, ylab in ((0, ("occ", "occ_gauss", "occ_surr"), 100, "Opposition frames (%)"),
                                       (1, ("dwell", "dwell_surr"), 1, "Dwell (frames)")):
            a, xs, means, cols, labs = ax[row, j], [], [], [], []
            for k, key in enumerate(keys):
                g = M[key]["group"]
                for o, (grp, c) in enumerate((("control", CON), ("patient", PAT))):
                    xs.append(k * 2.4 + o * .85)
                    means.append(g[f"mean_{grp}"] * scale)
                    cols.append(c)
                    labs.append(("Observed", "Gaussian", "Surrogate")[k] if row == 0 else ("Observed", "Surrogate")[k])
            a.bar(xs, means, 0.8, color=cols)
            a.set_xticks([k * 2.4 + .42 for k in range(len(keys))], labs[::2])
            a.set_ylabel(ylab)
            a.set_title(title[m] if row == 0 else "")
            if row == 1:
                a.set_ylim(1, None)
    ax[1, -1].bar([0], [1], 0, color=CON, label="Controls")
    ax[1, -1].bar([0], [1], 0, color=PAT, label="Patients")
    ax[1, -1].legend(frameon=False, fontsize=7, loc="upper right")
    fig.suptitle(f"{res['cohort']}: thalamus-sensorimotor opposition, observed and expected from connectivity alone")
    fig.savefig(folder / f"{out_name}_observed_expected.png")
    plt.close(fig)

    # 2: effect sizes
    keys = ("r_z", "occ", "occ_up_down", "occ_down_up", "dwell", "occ_excess_gauss", "occ_excess_surr",
            "dwell_excess_surr")
    fig, ax = plt.subplots(1, len(modes), figsize=(3.3 * len(modes), 3.6), constrained_layout=True, sharey=True,
                           squeeze=False)
    for j, m in enumerate(modes):
        a = ax[0, j]
        for k, key in enumerate(keys):
            g = res["versions"][m]["measures"][key]["group"]
            if "d" not in g:
                continue
            a.plot(g["d_ci"], [k, k], color=INK, lw=1)
            a.plot(g["d"], k, "o", color=PAT if g["p"] < .05 else "#999999", ms=5)
        a.axvline(0, color=INK, lw=.6)
        a.axhspan(4.5, 7.5, color="#f1ece2", zorder=0)
        a.set_yticks(range(len(keys)), keys)
        a.invert_yaxis()
        a.set_title(title[m])
        a.set_xlabel("Cohen's d, patients − controls")
    fig.suptitle(f"{res['cohort']}: group differences (red: permutation p < 0.05; shaded: excess over expectation)")
    fig.savefig(folder / f"{out_name}_effects.png")
    plt.close(fig)

    # 3: first and second half of the scan
    fig, ax = plt.subplots(1, 3, figsize=(8.6, 2.9), constrained_layout=True)
    H = res["versions"]["raw"]["halves"]
    rows = (("r_z", H["r_z"], "T-S correlation (Fisher z)", 1), ("occ", H["occ"], "Opposition frames (%)", 100),
            ("gs", res["proxies"]["gs_amp_half"], "Global-signal amplitude", 1))
    for a, (_, h, lab, sc) in zip(ax, rows):
        for grp, c in (("control", CON), ("patient", PAT)):
            if "mean_" + grp in h["first"] and "mean_" + grp in h["second"]:
                a.plot([0, 1], [h["first"][f"mean_{grp}"] * sc, h["second"][f"mean_{grp}"] * sc], "-o", color=c,
                       label=dict(control="Controls", patient="Patients")[grp])
        a.set_xticks([0, 1], ["First half", "Second half"])
        a.set_xlim(-.3, 1.3)
        a.set_ylabel(lab)
    ax[0].legend(frameon=False, fontsize=7)
    fig.suptitle(f"{res['cohort']}: time in scan (raw signals, group means)")
    fig.savefig(folder / f"{out_name}_halves.png")
    plt.close(fig)


def null_calibration(co, reps=6, n_surr=300, seed=1, n_scan=None):
    """Bias of the excess measures when nothing but linear Gaussian dynamics exists (added after the COBRE run, as a
    check of the method; it uses no brain signal, only each person's pattern of kept frames).

    Pairs of AR(1) series with coefficient phi and innovation correlation rho are pushed through the same measures,
    once with the cohort's real scrubbing patterns and once with no frame removed. Prints and returns the mean excess.
    """
    rng = np.random.default_rng(seed)
    n_scan = n_scan or max(int(f.max()) for f in co["frames"]) + 1
    out = []
    for phi, rho in ((0.5, 0.35), (0.5, -0.25), (0.75, 0.35)):
        for label, gaps in (("real scrubbing", True), ("no scrubbing", False)):
            dw, oc = [], []
            for f in co["frames"]:
                for _ in range(reps):
                    e = rng.multivariate_normal([0, 0], [[1, rho], [rho, 1]], n_scan + 50)
                    x = np.zeros_like(e)
                    for t in range(1, len(e)):
                        x[t] = phi * x[t - 1] + e[t]
                    fr = f if gaps else np.arange(n_scan)
                    T, S = zscore(x[50:][fr, 0]), zscore(x[50:][fr, 1])
                    start = np.r_[True, np.diff(fr) > 1]
                    up, dn = opposition(T, S)
                    us, ds = opposition(*phase_surrogates(T, S, n_surr, rng))
                    dw.append(dwell(up | dn, start) - np.nanmean(dwell(us | ds, start)))
                    oc.append((up | dn).mean() - (us | ds).mean())
            dw, oc = np.array(dw, float), np.array(oc)
            row = dict(phi=phi, rho=rho, frames=label, dwell_excess=float(np.nanmean(dw)),
                       dwell_excess_se=float(np.nanstd(dw) / np.sqrt(np.isfinite(dw).sum())),
                       occ_excess=float(oc.mean()), occ_excess_se=float(oc.std() / np.sqrt(len(oc))))
            print(row, flush=True)
            out.append(row)
    return out


def main():
    a = core.atlas()
    co = core.load_cobre()
    if sys.argv[1:] == ["calibrate"]:
        null_calibration(co)
        return
    res = run(co, np.flatnonzero(a["block"] == "THA"), np.flatnonzero(a["block"] == "SMN"), "thalamus_cobre",
              blocks=a["block"])
    for m, V in res["versions"].items():
        print(m)
        for k, e in V["measures"].items():
            g, h = e["group"], e["group_gs"]
            print(f"  {k:18s} con {g['mean_control']:+.4f} pat {g['mean_patient']:+.4f} d {g['d']:+.2f} "
                  f"[{g['d_ci'][0]:+.2f},{g['d_ci'][1]:+.2f}] p {g['p']:.4f} | +GS p {h['p']:.4f} beta {h['beta']:+.4f}")
    print(json.dumps(_clean(res["drop_rule"]), indent=1))


if __name__ == "__main__":
    sys.exit(main())
