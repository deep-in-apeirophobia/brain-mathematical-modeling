"""Mood recovery after a block of engineered losses, OpenNeuro ds003709 (Keren et al. 2021).

Usage: python -I analyze.py /tmp/dir-made-by-fetch results.json
Reads participant-level files from the temporary directory and writes group aggregates only.
"""
import csv
import glob
import json
import sys
from pathlib import Path

import numpy as np

LO, HI = 70.0, 955.0  # controller's low and high mood targets, used as the 0..1 scale
RNG = np.random.default_rng(20270101)
NBOOT = 4000
TAUS = np.geomspace(15, 3000, 160)  # seconds


def load(folder):
    folder = Path(folder)
    people = {r["participant_id"]: r for r in csv.DictReader(open(folder / "participants.tsv"), delimiter="\t")}
    out = []
    for f in sorted(glob.glob(str(folder / "sub-*_task-MMI_events.tsv"))):
        sid = Path(f).name.split("_")[0]
        rows = list(csv.DictReader(open(f), delimiter="\t"))
        mood = {b: [] for b in "123"}
        start = {}
        gain = {b: [] for b in "123"}
        for r in rows:
            b, ph = r["block"], r["trial_phase"]
            if ph == "TrialHappiness":
                mood[b].append((float(r["onset_unadjusted"]), (float(r["slider_response"]) - LO) / (HI - LO)))
            elif ph == "BlockStartHappiness":
                start[b] = (float(r["onset_unadjusted"]), (float(r["slider_response"]) - LO) / (HI - LO))
            elif ph == "ShowResult" and r["amount_change"] != "n/a":
                gain[b].append(float(r["amount_change"]))
        m1, m2, m3 = (np.array(mood[b]) for b in "123")
        if len(m1) != 11 or len(m2) != 11 or len(m3) != 12 or "3" not in start:
            raise ValueError(f"unexpected design in {sid}")
        base = m1[-6:, 1].mean()
        trough = m2[-3:, 1].mean()
        t0 = m2[-1, 0]  # last rating of the loss block
        series = np.vstack([start["3"], m3])
        p = people[sid]
        out.append(dict(
            group=p["group"], mfq=float(p["MFQ"]) if p["MFQ"] not in ("n/a", "") else np.nan,
            base=base, trough=trough, drop=base - trough,
            rebound_break=start["3"][1] - m2[-1, 1],
            t=series[:, 0] - t0, deficit=base - series[:, 1],
            loss_block=base - m2[:, 1],
            gain={b: float(np.mean(gain[b])) for b in "123"},
        ))
    return out


def boot_mean(x):
    x = np.asarray(x, float)
    idx = RNG.integers(0, len(x), (NBOOT, len(x)))
    lo, hi = np.percentile(x[idx].mean(1), [2.5, 97.5])
    return [round(float(x.mean()), 4), round(float(lo), 4), round(float(hi), 4)]


def boot_diff(a, b):
    a, b = np.asarray(a, float), np.asarray(b, float)
    d = a[RNG.integers(0, len(a), (NBOOT, len(a)))].mean(1) - b[RNG.integers(0, len(b), (NBOOT, len(b)))].mean(1)
    lo, hi = np.percentile(d, [2.5, 97.5])
    obs = a.mean() - b.mean()
    pooled = np.concatenate([a, b])
    perm = np.array([(lambda s: s[:len(a)].mean() - s[len(a):].mean())(RNG.permutation(pooled)) for _ in range(NBOOT)])
    return dict(diff=round(float(obs), 4), ci95=[round(float(lo), 4), round(float(hi), 4)],
                p_perm=round(float((np.abs(perm) >= abs(obs)).mean()), 4))


def rank(x):
    o = np.argsort(x, kind="stable"); r = np.empty(len(x)); r[o] = np.arange(len(x))
    for v in np.unique(x):
        r[x == v] = r[x == v].mean()
    return r


def spearman(x, y):
    x, y = np.asarray(x, float), np.asarray(y, float)
    ok = ~(np.isnan(x) | np.isnan(y)); x, y = x[ok], y[ok]
    f = lambda i: float(np.corrcoef(rank(x[i]), rank(y[i]))[0, 1])
    all_ = np.arange(len(x))
    bs = [f(RNG.integers(0, len(x), len(x))) for _ in range(2000)]
    lo, hi = np.nanpercentile(bs, [2.5, 97.5])
    return dict(rho=round(f(all_), 3), ci95=[round(float(lo), 3), round(float(hi), 3)], n=int(len(x)))


def fit_exp(t, d, free_floor):
    """d(t) = a*exp(-t/tau) + c by grid over tau; c fixed at 0 unless free_floor."""
    best = None
    for tau in TAUS:
        e = np.exp(-t / tau)
        X = np.column_stack([e, np.ones_like(e)]) if free_floor else e[:, None]
        coef = np.linalg.lstsq(X, d, rcond=None)[0]
        sse = float(((X @ coef - d) ** 2).sum())
        if best is None or sse < best[0]:
            best = (sse, tau, coef)
    _, tau, coef = best
    a, c = (coef[0], coef[1]) if free_floor else (coef[0], 0.0)
    return float(tau), float(a), float(c)


def holdout(T, D):
    """Fit the group-mean deficit on the first 7 points of the recovery block, predict the last 6."""
    t, d = T.mean(0), D.mean(0)
    res = {}
    for name, free in (("exp_to_baseline", False), ("exp_with_floor", True)):
        tau, a, c = fit_exp(t[:7], d[:7], free)
        pred = a * np.exp(-t[7:] / tau) + c
        res[name] = dict(tau_s=round(tau, 1), amplitude=round(a, 4), floor=round(c, 4),
                         rmse_test=round(float(np.sqrt(((pred - d[7:]) ** 2).mean())), 4))
    res["persistence_rmse_test"] = round(float(np.sqrt(((d[4:7].mean() - d[7:]) ** 2).mean())), 4)
    res["full_recovery_rmse_test"] = round(float(np.sqrt((d[7:] ** 2).mean())), 4)
    taus = []
    for _ in range(500):
        i = RNG.integers(0, len(D), len(D))
        taus.append(fit_exp(T[i].mean(0), D[i].mean(0), False)[0])
    tau, a, _ = fit_exp(t, d, False)
    res["all_points_exp_to_baseline"] = dict(tau_s=round(tau, 1), amplitude=round(a, 4),
                                             tau_ci95=[round(float(v), 1) for v in np.percentile(taus, [2.5, 97.5])],
                                             tau_grid_s=[float(TAUS[0]), float(TAUS[-1])])
    return res


def main(folder, out_path):
    S = load(folder)
    G = {g: [s for s in S if s["group"] == g] for g in ("MDD", "HV")}
    scal = dict(
        baseline=lambda s: s["base"], trough=lambda s: s["trough"], drop=lambda s: s["drop"],
        rebound_over_break=lambda s: s["rebound_break"],
        deficit_at_block_start=lambda s: s["deficit"][0],
        deficit_early_r1_3=lambda s: s["deficit"][1:4].mean(),
        deficit_late_r10_12=lambda s: s["deficit"][10:13].mean(),
        recovered_by_r1_3=lambda s: s["drop"] - s["deficit"][1:4].mean(),
        gain_per_trial_loss_block=lambda s: s["gain"]["2"],
        gain_per_trial_recovery_block=lambda s: s["gain"]["3"],
    )
    res = dict(
        source=dict(dataset="OpenNeuro ds003709", license="CC0", paper_doi="10.7554/eLife.62051",
                    files="*_task-MMI_events.tsv and participants.tsv only"),
        design="3 fMRI runs of a gambling task whose outcomes are steered by a closed-loop controller: "
               "mood target high, then low, then high. 11, 11 and 12 mood ratings, plus one rating at each block start.",
        scale="mood = (slider - 70) / 885; deficit = own baseline (mean of last 6 ratings in block 1) - mood",
        n={g: len(v) for g, v in G.items()}, bootstrap=NBOOT, groups={}, contrasts={}, mfq={}, curves={}, holdout={},
    )
    for name, f in scal.items():
        v = {g: np.array([f(s) for s in G[g]]) for g in G}
        for g in G:
            res["groups"].setdefault(g, {})[name] = boot_mean(v[g])
        res["contrasts"][name] = boot_diff(v["MDD"], v["HV"])
        res["mfq"][name] = spearman([s["mfq"] for s in S], [f(s) for s in S])
    # depression effect on late deficit with the induced drop and the recovery-block input held constant
    y = np.array([s["deficit"][10:13].mean() for s in S])
    X = np.column_stack([np.ones(len(S)), [s["group"] == "MDD" for s in S], [s["drop"] for s in S],
                         [s["gain"]["3"] for s in S]]).astype(float)
    bs = []
    for _ in range(NBOOT):
        i = RNG.integers(0, len(S), len(S))
        bs.append(np.linalg.lstsq(X[i], y[i], rcond=None)[0])
    coef = np.linalg.lstsq(X, y, rcond=None)[0]
    ci = np.percentile(np.array(bs), [2.5, 97.5], axis=0)
    res["late_deficit_regression"] = {k: dict(beta=round(float(coef[j]), 4), ci95=[round(float(ci[0, j]), 4), round(float(ci[1, j]), 4)])
                                      for j, k in enumerate(["intercept", "group_MDD", "drop", "gain_per_trial_recovery_block"])}
    for g in list(G) + ["ALL"]:
        grp = S if g == "ALL" else G[g]
        T = np.array([s["t"] for s in grp]); D = np.array([s["deficit"] for s in grp])
        L = np.array([s["loss_block"] for s in grp])
        idx = RNG.integers(0, len(grp), (NBOOT, len(grp)))
        lo, hi = np.percentile(D[idx].mean(1), [2.5, 97.5], axis=0)
        res["curves"][g] = dict(
            index=["block_start"] + [f"r{k}" for k in range(1, 13)],
            seconds_after_last_loss_block_rating=np.round(T.mean(0), 1).tolist(),
            deficit_mean=np.round(D.mean(0), 4).tolist(), ci95_lo=np.round(lo, 4).tolist(), ci95_hi=np.round(hi, 4).tolist(),
            loss_block_deficit_mean=np.round(L.mean(0), 4).tolist(),
        )
        res["holdout"][g] = holdout(T, D)
    Path(out_path).write_text(json.dumps(res, indent=1))
    print(json.dumps({k: res[k] for k in ("n", "groups", "contrasts", "mfq", "late_deficit_regression", "holdout")}, indent=None)[:200])


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
