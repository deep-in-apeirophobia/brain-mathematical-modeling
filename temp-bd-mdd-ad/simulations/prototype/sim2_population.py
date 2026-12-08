"""Simulation 2: virtual population (sampled traits, sampled stress histories, 15 years).

Outputs: order of onset of AD and MDD, lag distribution, AD without MDD, MDD without prior AD, mediation
counterfactuals on matched subjects after AD is diagnosable (clamp excess threat output; restore reward exposure),
and the sensitivity of the ordering to the time scales of the two plasticity variables.

Usage: nix-shell --run "python prototype/sim2_population.py"
"""

import json
import os
import sys
import time
from multiprocessing import Pool
from pathlib import Path

sys.dont_write_bytecode = True
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import numpy as np  # noqa: E402
import matplotlib  # noqa: E402

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

import model_u1 as u1  # noqa: E402

P = u1.load_params(os.environ.get("U1_PARAMS"))
TAG = os.environ.get("U1_TAG", "")
N_SUBJ = 1000
CHUNK = 100
YEARS = 15
BURN = 365
DAYS = YEARS * 365
SEED = 2026
SMOKE = bool(os.environ.get("U1_SMOKE"))
if SMOKE:
    YEARS, CHUNK = 3, 20
    DAYS = YEARS * 365
DT = 0.2
WIN = 90  # days of slow signals kept before each depressive-episode onset
TH0 = P["fast"]["th_S_modelB_geometry"]
DELTA = P["fast"]["th_S_shift_H3"]
# name: (options, number of subjects). Sensitivity runs use the first 500 subjects of the primary run (paired).
CONFIGS = {
    "primary (no scaling)": ({}, 1000),
    "both x3": (dict(tau_q_scale=3.0, tau_p_scale=3.0), 500),
    "both x10": (dict(tau_q_scale=10.0, tau_p_scale=10.0), 500),
    "tau_p x0.1": (dict(tau_p_scale=0.1), 500),
    "tau_p x0.3": (dict(tau_p_scale=0.3), 500),
    "tau_p x3": (dict(tau_p_scale=3.0), 500),
    "tau_p x10": (dict(tau_p_scale=10.0), 500),
    "tau_p x30": (dict(tau_p_scale=30.0), 500),
    "S fold at Model B geometry": (dict(th_S_override=TH0), 500),
    "S fold half-way": (dict(th_S_override=TH0 - DELTA / 2), 500),
}
SIG_VARS = ("m", "q", "p", "N", "F", "D", "a", "v")


def chunk_inputs(c):
    rng = np.random.default_rng(SEED + c)
    tr = u1.sample_traits(P, CHUNK, rng)
    u, R, xi, chronic = u1.make_inputs(P, CHUNK, DAYS + BURN, rng, chronic=True, burn=BURN)
    return tr, u, R, xi, chronic


def analyse(rec, chronic, tr):
    eps = u1.readouts(P, rec)
    subj = []
    sig = []
    for b, e in enumerate(eps):
        ad, mde, man = u1.first(e["AD"]), u1.first(e["MDE"]), u1.first(e["MAN"])
        ch = chronic[b] > 0
        in_stress = lambda t: bool(t is not None and ch[max(t - 30, 0):t + 1].any())  # noqa: E731
        # AD that outlasts stress: qualifying run continues >= 90 days past the end of the last overlapping epoch
        ad_persist = False
        if e["AD"]:
            a0, L = e["AD"][0]
            s_ch = np.flatnonzero(ch[a0:a0 + L])
            last = a0 + s_ch[-1] if len(s_ch) else a0 - 1
            ad_persist = bool(a0 + L - last >= 90)
        subj.append(dict(AD=ad, MDE=mde, MAN=man, n_MDE=len(e["MDE"]), n_MAN=len(e["MAN"]),
                         MDE_len=[L for _, L in e["MDE"]], AD_len=[L for _, L in e["AD"]],
                         AD_in_stress=in_stress(ad), MDE_in_stress=in_stress(mde), AD_persist=ad_persist,
                         stress_days=int(ch.sum()), traits={k: float(v[b]) for k, v in tr.items()}))
        if not e["MAN"]:
            for t0, L in e["MDE"]:
                if t0 >= WIN:
                    sig.append(np.stack([rec[k][b, t0 - WIN:t0 + 1] for k in SIG_VARS]))
    return subj, (np.stack(sig) if sig else np.zeros((0, len(SIG_VARS), WIN + 1)))


def run_chunk(args):
    cname, c = args
    opts = u1.opts_with(**CONFIGS[cname][0])
    tr, u, R, xi, chronic = chunk_inputs(c)
    t0 = time.time()
    out = u1.simulate(P, tr, u, R, xi, opts=opts, dt=DT, record=("N", "S", "V", "D", "q", "p", "m", "a", "F", "v"),
                      record_from=BURN)
    rec = out["rec"]
    subj, sig = analyse(rec, chronic[:, BURN:], tr)
    keep = None
    if cname.startswith("primary") and c == 0:
        keep = {k: rec[k][:12].tolist() for k in ("N", "S", "V", "D", "q", "p", "m", "F")}
        keep["chronic"] = chronic[:12, BURN:].tolist()
    return dict(config=cname, chunk=c, subj=subj, sig=sig.astype(np.float32), keep=keep,
                unconverged=out["n_unconverged"], max_iter=out["max_iter"], secs=time.time() - t0)


def run_cf(args):
    """Counterfactual replays for one chunk: control, clamp excess N, restore reward exposure, both."""
    c, idx, t_int = args
    tr, u, R, xi, chronic = chunk_inputs(c)
    sel = np.array(idx)
    k = len(sel)
    tr4 = {key: np.tile(v[sel], 4) for key, v in tr.items()}
    u4, R4, xi4 = (np.tile(a[sel], (4, 1)) for a in (u, R, xi))
    t = np.array(t_int, float) + BURN
    inf = np.full(k, np.inf)
    clamp = np.concatenate([inf, t, inf, t])
    restore = np.concatenate([inf, inf, t, t])
    out = u1.simulate(P, tr4, u4, R4, xi4, dt=DT, record=("N", "S", "V", "D", "q", "p", "m"), record_from=BURN,
                      clampN_from=clamp, restoreR_from=restore)
    eps = u1.readouts(P, out["rec"])
    res = []
    for arm in range(4):
        for j in range(k):
            e = eps[arm * k + j]
            after = [s for s, _ in e["MDE"] if s >= t_int[j]]
            res.append(dict(arm=arm, chunk=c, idx=int(sel[j]), t_int=int(t_int[j]),
                            MDE_after=(after[0] if after else None),
                            N_mean_after=float(out["rec"]["N"][arm * k + j, t_int[j]:].mean()),
                            m_mean_after=float(out["rec"]["m"][arm * k + j, t_int[j]:].mean()),
                            q_mean_after=float(out["rec"]["q"][arm * k + j, t_int[j]:].mean())))
    return res


def stats(subj):
    n = len(subj)
    ad = np.array([s["AD"] is not None for s in subj])
    mde = np.array([s["MDE"] is not None and s["MAN"] is None for s in subj])  # unipolar MDE
    man = np.array([s["MAN"] is not None for s in subj])
    both = ad & mde
    ad_t = np.array([s["AD"] if s["AD"] is not None else -1 for s in subj])
    mde_t = np.array([s["MDE"] if s["MDE"] is not None else -1 for s in subj])
    ad_first = both & (ad_t < mde_t)
    mde_first = both & (mde_t < ad_t)
    lag = (mde_t - ad_t)[both]
    out = dict(n=n, AD=int(ad.sum()), MDD=int(mde.sum()), BD_like=int(man.sum()), both=int(both.sum()),
               AD_only=int((ad & ~mde).sum()), MDD_only=int((mde & ~ad).sum()),
               AD_first=int(ad_first.sum()), MDD_first=int(mde_first.sum()),
               same_day=int((both & (ad_t == mde_t)).sum()),
               P_AD_first_given_both=float(ad_first.sum() / max(both.sum(), 1)),
               P_MDD_given_AD=float(both.sum() / max(ad.sum(), 1)),
               P_MDD_without_prior_AD=float(((mde & ~ad) | mde_first).sum() / max(mde.sum(), 1)),
               lag_days_all=lag.tolist(),
               lag_days_AD_first=(mde_t - ad_t)[ad_first].tolist(),
               AD_in_stress=float(np.mean([s["AD_in_stress"] for s in subj if s["AD"] is not None])) if ad.any() else None,
               MDE_in_stress=float(np.mean([s["MDE_in_stress"] for s in subj if s["MDE"] is not None])) if mde.any() else None,
               AD_persisting_after_stress=int(sum(s["AD_persist"] for s in subj)),
               MDE_len_median=float(np.median(sum([s["MDE_len"] for s in subj if s["MAN"] is None], []) or [np.nan])),
               n_MDE_per_MDD_subject=float(np.mean([s["n_MDE"] for s, m in zip(subj, mde) if m])) if mde.any() else None)
    if ad_first.any():
        lg = np.array(out["lag_days_AD_first"])
        out["lag_AD_first_median_days"] = float(np.median(lg))
        out["lag_AD_first_IQR_days"] = [float(np.percentile(lg, 25)), float(np.percentile(lg, 75))]
    return out


def boot_ci(x, f, n=2000, seed=0):
    rng = np.random.default_rng(seed)
    x = np.asarray(x)
    vals = [f(x[rng.integers(0, len(x), len(x))]) for _ in range(n)]
    return [float(np.percentile(vals, 2.5)), float(np.percentile(vals, 97.5))]


def main():
    t0 = time.time()
    sizes = {k: (40 if SMOKE else v[1]) for k, v in CONFIGS.items()}
    if os.environ.get("U1_PRIMARY_ONLY"):
        sizes = {k: (v if k.startswith("primary") else 0) for k, v in sizes.items()}
    jobs = [(cname, c) for cname in CONFIGS for c in range(sizes[cname] // CHUNK)]
    with Pool(15) as pool:
        res = pool.map(run_chunk, jobs, chunksize=1)
    by = {cname: [r for r in res if r["config"] == cname] for cname in CONFIGS if sizes[cname] > 0}
    summary = {}
    for cname, rs in by.items():
        rs.sort(key=lambda r: r["chunk"])
        subj = sum([r["subj"] for r in rs], [])
        summary[cname] = stats(subj)
        summary[cname]["unconverged_steps"] = int(sum(r["unconverged"] for r in rs))
        summary[cname]["max_relaxation_iter"] = int(max(r["max_iter"] for r in rs))
    prim = sorted(by["primary (no scaling)"], key=lambda r: r["chunk"])
    subj = sum([r["subj"] for r in prim], [])
    sig = np.concatenate([r["sig"] for r in prim])
    keep = prim[0]["keep"]
    np.save(HERE / "results" / f"sim2{TAG}_unipolar_signatures.npy", sig)

    # ---------------- mediation counterfactuals (primary configuration)
    # matched subjects: AD diagnosable (onset + 180 d) with no MDE before that day, and >= 2 years of follow-up
    cf_jobs = []
    for r in prim:
        idx, tint = [], []
        for j, s in enumerate(r["subj"]):
            if s["AD"] is None:
                continue
            t_dx = s["AD"] + P["readout"]["AD_days"]
            if (s["MDE"] is None or s["MDE"] >= t_dx) and t_dx <= DAYS - (30 if SMOKE else 730):
                idx.append(j)
                tint.append(t_dx)
        if idx:
            cf_jobs.append((r["chunk"], idx, tint))
    with Pool(15) as pool:
        cf = sum(pool.map(run_cf, cf_jobs, chunksize=1), [])
    arms = ["control (replay)", "clamp excess threat output", "restore reward exposure", "both"]
    med = {}
    n_cf = sum(len(j[1]) for j in cf_jobs)
    base = {(r["chunk"], r["idx"]): r for r in cf if r["arm"] == 0}
    for a, name in enumerate(arms):
        rows = [r for r in cf if r["arm"] == a]
        dep = np.array([r["MDE_after"] is not None for r in rows], float)
        # paired difference against control on the same subjects
        ctrl = np.array([base[(r["chunk"], r["idx"])]["MDE_after"] is not None for r in rows], float)
        med[name] = dict(n=len(rows), P_MDE_after=float(dep.mean()) if len(rows) else None,
                         CI=boot_ci(dep, np.mean) if len(rows) else None,
                         paired_diff_vs_control=float((dep - ctrl).mean()) if len(rows) else None,
                         paired_diff_CI=boot_ci(dep - ctrl, np.mean) if len(rows) else None,
                         N_mean_after=float(np.mean([r["N_mean_after"] for r in rows])) if rows else None,
                         m_mean_after=float(np.mean([r["m_mean_after"] for r in rows])) if rows else None,
                         q_mean_after=float(np.mean([r["q_mean_after"] for r in rows])) if rows else None)
    # check: the control replay reproduces the original run
    orig = {(r["chunk"], j): s for r in prim for j, s in enumerate(r["subj"])}
    mism = 0
    for r in cf:
        if r["arm"] == 0:
            s = orig[(r["chunk"], r["idx"])]
            o_after = s["MDE"] if (s["MDE"] is not None and s["MDE"] >= r["t_int"]) else None
            if o_after is None and r["MDE_after"] is not None:
                mism += 1
    med["n_matched_subjects"] = n_cf
    med["control_replay_mismatches_vs_original"] = mism
    out = dict(summary=summary, mediation=med, runtime_s=time.time() - t0)
    # trait profile of outcome groups (primary)
    groups = {"none": [], "AD only": [], "MDD only": [], "AD and MDD": []}
    for s in subj:
        a_, m_ = s["AD"] is not None, (s["MDE"] is not None and s["MAN"] is None)
        groups["AD and MDD" if a_ and m_ else "AD only" if a_ else "MDD only" if m_ else "none"].append(s)
    out["trait_profiles"] = {g: {k: float(np.mean([s["traits"][k] for s in v])) if v else None for k in u1.TRAITS}
                             | dict(n=len(v), stress_days=float(np.mean([s["stress_days"] for s in v])) if v else None)
                             for g, v in groups.items()}
    (HERE / "results" / f"sim2{TAG}_summary.json").write_text(json.dumps(out, indent=1))
    (HERE / "results" / f"sim2{TAG}_examples.json").write_text(json.dumps(keep))
    (HERE / "results" / f"sim2{TAG}_subjects_primary.json").write_text(json.dumps(subj))
    printable = {k: {kk: vv for kk, vv in v.items() if not kk.startswith("lag_days")} for k, v in summary.items()}
    print(json.dumps(dict(summary=printable, mediation=med, trait_profiles=out["trait_profiles"]), indent=1))
    try:
        figure(out, keep, subj)
    except Exception as e:  # keep the results even if plotting fails
        print("FIGURE FAILED", repr(e))


def figure(out, keep, subj):
    plt.rcParams.update({"font.size": 10})
    S = out["summary"]
    fig, ax = plt.subplots(2, 3, figsize=(16, 9.5))
    # (a) outcome counts, primary
    a = ax[0, 0]
    s = S["primary (no scaling)"]
    labels = ["AD only", "MDD only", "AD then MDD", "MDD then AD", "BD-like"]
    vals = [s["AD_only"], s["MDD_only"], s["AD_first"], s["MDD_first"], s["BD_like"]]
    a.bar(labels, vals, color=["C0", "C3", "C2", "C1", "C4"])
    for i, v in enumerate(vals):
        a.text(i, v, str(v), ha="center", va="bottom")
    a.set_ylabel(f"subjects (of {s['n']}) over 15 years")
    a.set_title("(a) outcomes, primary configuration")
    a.tick_params(axis="x", rotation=20)
    # (b) lag distribution
    a = ax[0, 1]
    lg = np.array(s["lag_days_all"]) / 365.0
    if len(lg):
        a.hist(lg, bins=np.arange(-15, 15.5, 0.5), color="0.4")
    a.axvline(0, color="k", lw=0.8)
    a.set_xlabel("first depressive episode minus AD onset (years)")
    a.set_ylabel("subjects with both")
    a.set_title("(b) onset lag (positive: AD first)")
    # (c) sensitivity of ordering
    a = ax[0, 2]
    names = list(S)
    pa = [S[k]["P_AD_first_given_both"] for k in names]
    nb = [S[k]["both"] for k in names]
    a.barh(range(len(names)), pa, color="C2")
    for i, (v, nn) in enumerate(zip(pa, nb)):
        a.text(min(v, 0.95), i, f" n={nn}", va="center", fontsize=8)
    a.axvline(0.5, color="k", ls=":", lw=1)
    a.set_yticks(range(len(names)), names, fontsize=8)
    a.set_xlim(0, 1)
    a.set_xlabel("P(AD first | AD and MDD)")
    a.set_title("(c) ordering vs plasticity time scales")
    # (d) mediation
    a = ax[1, 0]
    med = out["mediation"]
    arms = ["control (replay)", "clamp excess threat output", "restore reward exposure", "both"]
    pv = [med[k]["P_MDE_after"] or 0 for k in arms]
    ci = np.array([med[k]["CI"] or [0, 0] for k in arms])
    a.bar(range(4), pv, yerr=[np.array(pv) - ci[:, 0], ci[:, 1] - np.array(pv)], color=["0.5", "C0", "C1", "C2"], capsize=4)
    a.set_xticks(range(4), ["control", "clamp N", "restore\nreward", "both"])
    a.set_ylabel("P(depressive episode after AD diagnosable)")
    a.set_title(f"(d) mediation counterfactuals (n = {med['n_matched_subjects']} matched)")
    # (e) example subjects
    a = ax[1, 1]
    t = np.arange(DAYS) / 365.0
    shown = 0
    for b in range(len(keep["N"])):
        if shown >= 3:
            break
        if subj[b]["AD"] is None and subj[b]["MDE"] is None:
            continue
        off = shown * 1.2
        a.plot(t, np.array(keep["N"][b]) + off, color="C0", lw=0.8, label="threat N" if shown == 0 else None)
        a.plot(t, np.array(keep["S"][b]) * 0.5 + off, color="C3", lw=0.8, label="sgACC S (x0.5)" if shown == 0 else None)
        a.fill_between(t, off, off + np.minimum(np.array(keep["chronic"][b]), 1.0) * 0.3, color="0.8",
                       label="chronic stress (x0.3)" if shown == 0 else None)
        a.axhline(P["readout"]["theta_N"] + off, color="C0", ls=":", lw=0.7)
        shown += 1
    a.set_xlabel("years")
    a.set_ylabel("rate (subjects offset by 1.2)")
    a.set_title("(e) example subjects")
    a.legend(fontsize=7, loc="upper right")
    # (f) incidence by configuration
    a = ax[1, 2]
    x = np.arange(len(names))
    a.bar(x - 0.2, [S[k]["AD"] for k in names], 0.4, label="AD", color="C0")
    a.bar(x + 0.2, [S[k]["MDD"] for k in names], 0.4, label="MDD (unipolar)", color="C3")
    a.set_xticks(x, names, rotation=40, ha="right", fontsize=8)
    a.set_ylabel(f"subjects (of {N_SUBJ})")
    a.set_title("(f) 15-year incidence by configuration")
    a.legend(fontsize=8)
    fig.suptitle(f"Simulation 2 (Model {P.get('version', 'U1')}): virtual population, 1000 subjects x 15 years", fontsize=12)
    fig.tight_layout()
    fig.savefig(HERE / "figures" / f"sim2_population{TAG}.png", dpi=130)


if __name__ == "__main__":
    main()
