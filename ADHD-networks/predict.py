"""Held-out test of the simulator against the baselines. Follows PREREGISTRATION.md.

For every task family T and a train/test split of control participants:
  1. driven regions of T = the K regions with the largest positive t in the TRAINING half;
  2. every method's free parameters are fitted on the training-half maps of the OTHER families;
  3. the simulator predicts T from the driven regions and their relative strengths;
  4. predictions are scored against the TEST half's map of T, on regions that were not driven.

Run:  python predict.py            (writes results/prediction.json and results/prediction_maps.npz)
      python predict.py --quick    (smaller searches, for a smoke test)
"""

import json
import os
import sys
import time

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):     # small matrices: threads only cost
    os.environ.setdefault(_v, "1")
from multiprocessing import Pool

import numpy as np
from scipy.optimize import minimize

import baselines as B
import cnp as D
import model as M
import network as net
import nulls

K_SEEDS = 10
LIKE_FOR_LIKE = ["group_mean", "structural", "distance", "actflow_seeds"]
ABLATIONS = {"sim_excitatory_only": ("excitatory_only",), "sim_no_dmn_suppression": ("no_dmn_suppression",),
             "sim_no_subcortex": ("no_subcortex",)}
R = net.regions()


def seeds_of(t, k=K_SEEDS, cortex_only=True):
    """Drive pattern: the k largest positive values of t, scaled to a maximum of 1, zero elsewhere.

    cortex_only restricts the candidates to the 100 cortical parcels (PREREGISTRATION.md, change 1)."""
    s = np.zeros(net.N)
    t = np.where(np.arange(net.N) < net.NC, t, np.nan) if cortex_only else t
    order = np.argsort(-np.nan_to_num(t, nan=-np.inf))[:k]
    order = order[np.nan_to_num(t[order]) > 0]
    s[order] = t[order] / t[order].max()
    return s


def score_mask(target, seed, only114=True):
    m = np.isfinite(target) & (seed == 0)
    if only114:
        m[net.NS:] = False
    return m


def mean_r(preds, targets, seeds, only114=False):
    rs = []
    for p, t, s in zip(preds, targets, seeds):
        m = score_mask(t, s, only114) & np.isfinite(p)
        rs.append(nulls.pearson(p[m], t[m]) if m.sum() > 5 and np.ptp(p[m]) > 1e-12 else -1.0)
    return float(np.mean(rs))


def sim_maps(p, seeds, ablate=()):
    m, ok = M.Network(p, ablate=ablate).steady_map(np.array(seeds))
    return m, ok


def fit_simulator(targets, seeds, ablate=(), n_random=240, n_polish=200, seed=0, n_starts=3):
    """Fit the five coupling strengths and input amplitude by random search followed by Nelder-Mead from the best n_starts points,
    maximising the mean map correlation over the training tasks (regions outside the driven set)."""
    rng = np.random.default_rng(seed)
    lo = np.array([M.BOUNDS[k][0] for k in M.FITTED])
    hi = np.array([M.BOUNDS[k][1] for k in M.FITTED])
    base = M.Params()

    def loss(v):
        if np.any(v < lo) or np.any(v > hi):
            return 2.0
        m, ok = sim_maps(base.with_vector(v), seeds, ablate)
        return 2.0 if not ok else -mean_r(m, targets, seeds)

    cand = [base.vector()] + list(lo + (hi - lo) * rng.random((n_random, len(lo))))
    vals = [loss(v) for v in cand]
    best = []
    for i in np.argsort(vals)[:n_starts]:
        res = minimize(loss, cand[i], method="Nelder-Mead",
                       options=dict(maxfev=n_polish, xatol=1e-3, fatol=1e-5,
                                    initial_simplex=cand[i] + np.vstack([np.zeros(len(lo)), np.diag(0.1 * (hi - lo))])))
        best.append((res.fun, res.x))
    f, x = min(best, key=lambda z: z[0])
    return base.with_vector(x), -f


def fit_baseline(name, targets, seeds):
    vals = [mean_r([B.FUNC[name](s, a) for s in seeds], targets, seeds) for a in B.GRID[name]]
    return float(B.GRID[name][int(np.argmax(vals))])


def group_maps(train_ids, k=K_SEEDS, group="CONTROL", cortex_only=True):
    """Training and test t-maps and seeds per task, plus the test participants' raw values for the bootstrap."""
    out = {}
    for task in D.TASKS:
        ids, b = D.maps(task, group=group)
        tr = np.array([i in train_ids for i in ids])
        if tr.sum() < 10 or (~tr).sum() < 10:
            continue
        t_train = D.tmap(b[tr])
        out[task] = dict(train=t_train, test=D.tmap(b[~tr]), seed=seeds_of(t_train, k, cortex_only), test_b=b[~tr],
                         test_ids=ids[~tr], n_train=int(tr.sum()), n_test=int((~tr).sum()))
    return out


def predict_fold(args):
    """All methods' predictions for one held-out task. Returns (task, dict method -> map, dict of fitted values)."""
    task, g, quick, with_ablations, seed = args
    others = [t for t in g if t != task]
    targets, seeds = [g[t]["train"] for t in others], [g[t]["seed"] for t in others]
    s = g[task]["seed"]
    nr, npol = (40, 60) if quick else (240, 200)
    pred, fitted = {}, {}
    p, f = fit_simulator(targets, seeds, (), nr, npol, seed)
    pred["simulator"], fitted["simulator"] = sim_maps(p, [s])[0][0], dict(train_r=f, **{k: getattr(p, k) for k in M.FITTED})
    if with_ablations:
        for name, ab in ABLATIONS.items():
            p, f = fit_simulator(targets, seeds, ab, nr, npol, seed)
            pred[name], fitted[name] = sim_maps(p, [s], ab)[0][0], dict(train_r=f, **{k: getattr(p, k) for k in M.FITTED})
    pred["group_mean"] = np.nanmean(targets, 0)
    for name in ("structural", "distance"):
        a = fit_baseline(name, targets, seeds)
        pred[name], fitted[name] = B.FUNC[name](s, a), a
    pred["actflow_seeds"] = B.actflow_seeds(s)
    pred["actflow_full"] = B.actflow_full(g[task]["train"])
    pred["ceiling"] = g[task]["train"]
    return task, pred, fitted


def scores(pred, target, seed, base, centroid, n_null=2000):
    """Every pre-registered score of one prediction against one measured map."""
    m = score_mask(target, seed, True) & np.isfinite(pred)
    m128 = score_mask(target, seed, False) & np.isfinite(pred)
    r, p, _ = nulls.spatial_p(pred, target, centroid, m, n_null)
    out = dict(r=r, p_spatial=p, r_all128=nulls.pearson(pred[m128], target[m128]), n_regions=int(m.sum()),
               cosine=nulls.cosine(pred[m], target[m]))
    if base is not None:
        mb = m & np.isfinite(base)
        tr = np.full(net.N, np.nan)
        tr[mb] = nulls.residual(target[mb], base[mb])
        pr = np.full(net.N, np.nan)
        pr[mb] = nulls.residual(pred[mb], base[mb])
        ok = np.isfinite(tr)
        fin = np.isfinite(target)
        sur = nulls.surrogates(target[fin], centroid[fin], n_null, 1)[:, mb[fin]]       # surrogates of the measured map,
        obs = nulls.pearson(pr[ok], tr[ok])                                               # each residualised like the real one
        null = np.array([nulls.pearson(pr[ok], nulls.residual(s_, base[mb])) for s_ in sur])
        out.update(partial_r=obs, partial_p_spatial=float((1 + (null >= obs).sum()) / (1 + n_null)))
    dmn = (R["net"] == "Default") & (R["kind"] == "cortex") & m
    out["dmn_mean_pred"] = float(np.mean(pred[dmn]))
    out["dmn_mean_target"] = float(np.mean(target[dmn]))
    return out


def bootstrap(preds, g, n=2000, seed=0):
    """Resample test participants; recompute test maps and each method's mean correlation over tasks."""
    rng = np.random.default_rng(seed)
    methods = list(next(iter(preds.values())))
    ids = np.unique(np.concatenate([g[t]["test_ids"] for t in preds]))
    out = np.zeros((n, len(methods)))
    for b in range(n):
        draw = rng.choice(ids, len(ids))
        w = {i: c for i, c in zip(*np.unique(draw, return_counts=True))}
        acc = np.zeros(len(methods))
        for task in preds:
            rep = np.array([w.get(i, 0) for i in g[task]["test_ids"]])
            t = D.tmap(np.repeat(g[task]["test_b"], rep, axis=0))
            for j, mth in enumerate(methods):
                p = preds[task][mth]
                m = score_mask(t, g[task]["seed"], True) & np.isfinite(p)
                acc[j] += nulls.pearson(p[m], t[m])
        out[b] = acc / len(preds)
    return methods, out


def run_split(split_seed, quick=False, with_ablations=True, k=K_SEEDS, workers=4, full_stats=True, cortex_only=True):
    ids_all = np.unique(np.concatenate([D.maps(t)[0] for t in D.TASKS if _has(t)]))
    train_ids = D.split(ids_all, split_seed)
    g = group_maps(train_ids, k, cortex_only=cortex_only)
    jobs = [(t, g, quick, with_ablations, split_seed) for t in g]
    if workers > 1:
        with Pool(min(workers, len(jobs))) as pool:
            res = pool.map(predict_fold, jobs)
    else:
        res = [predict_fold(j) for j in jobs]
    preds = {t: p for t, p, _ in res}
    fitted = {t: f for t, _, f in res}
    cen = R["centroid"]
    table = {t: {m: scores(preds[t][m], g[t]["test"], g[t]["seed"], None if m == "group_mean" else preds[t]["group_mean"],
                           cen, 2000 if full_stats else 200) for m in preds[t]} for t in preds}
    methods = list(next(iter(preds.values())))
    summary = {m: float(np.mean([table[t][m]["r"] for t in table])) for m in methods}
    out = dict(split_seed=split_seed, k_seeds=k, tasks=list(preds), n_train={t: g[t]["n_train"] for t in g},
               n_test={t: g[t]["n_test"] for t in g}, mean_r=summary, per_task=table, fitted=fitted)
    if full_stats:
        methods, boot = bootstrap(preds, g)
        ci = {}
        j = methods.index("simulator")
        for i, m in enumerate(methods):
            d = boot[:, j] - boot[:, i]
            # The percentile interval is biased downward (a resampled test group is noisier than the real one), so
            # the bootstrap standard error is placed around the point estimate instead.
            se, sed, diff = float(boot[:, i].std()), float(d.std()), float(summary["simulator"] - summary[m])
            ci[m] = dict(se=se, mean_r_ci=[summary[m] - 1.96 * se, summary[m] + 1.96 * se],
                         simulator_minus_this=diff, diff_se=sed, diff_ci=[diff - 1.96 * sed, diff + 1.96 * sed],
                         per_task_diff={t: float(table[t]["simulator"]["r"] - table[t][m]["r"]) for t in table})
        out["bootstrap"] = ci
    return out, preds, g


def _has(task):
    try:
        return len(D.maps(task)[0]) > 20
    except AssertionError:
        return False


def main():
    quick = "--quick" in sys.argv
    t0 = time.time()
    out, preds, g = run_split(0, quick)
    print("primary split done", round(time.time() - t0), "s")
    print(json.dumps(out["mean_r"], indent=1))
    extra = {}
    for k in (5, 20):
        o, _, _ = run_split(0, quick, with_ablations=False, k=k, full_stats=False)
        extra[f"k{k}"] = o["mean_r"]
    splits = []
    for s in range(1, 3 if quick else 11):
        o, _, _ = run_split(s, quick, with_ablations=True, full_stats=False)
        splits.append(o["mean_r"])
        print("split", s, {m: round(v, 3) for m, v in o["mean_r"].items()})
    o, _, _ = run_split(0, quick, with_ablations=False, full_stats=False, cortex_only=False)
    extra["seeds_from_all_128_regions"] = o["mean_r"]
    ids_all = np.unique(np.concatenate([D.maps(t)[0] for t in D.TASKS if _has(t)]))
    (D.PRIVATE / "split0_training_ids.json").write_text(json.dumps(sorted(str(i) for i in D.split(ids_all, 0))))
    out["sensitivity_k"] = extra
    out["other_splits"] = splits
    out["seconds"] = round(time.time() - t0)
    dest = net.HERE / ("results/quick" if quick else "results")
    dest.mkdir(exist_ok=True, parents=True)
    (dest / "prediction.json").write_text(json.dumps(out, indent=1))
    np.savez_compressed(dest / "prediction_maps.npz", tasks=list(preds),
                        **{f"{t}__{m}": v for t in preds for m, v in preds[t].items()},
                        **{f"{t}__test": g[t]["test"] for t in preds}, **{f"{t}__seed": g[t]["seed"] for t in preds},
                        **{f"{t}__train": g[t]["train"] for t in preds})
    print("wrote", dest / "prediction.json", out["seconds"], "s")


if __name__ == "__main__":
    main()
