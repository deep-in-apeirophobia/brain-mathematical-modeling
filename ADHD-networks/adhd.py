"""Which single parameter change, if any, reproduces the measured ADHD-minus-control maps? Follows PREREGISTRATION.md.

Steps
  1. Data quality. Exclusion rules fixed in advance: more than 25% missed responses in a task, or mean framewise
     displacement above 0.5 mm. Everything is computed with and without exclusions.
  2. Is there a group difference to explain? Welch t per region, split-half reliability of the difference map, and
     the largest |t| against a label-permutation null.
  3. Control model: the simulator fitted to the control maps of all task families.
  4. For each candidate parameter, the predicted difference map is  map(changed parameter) - map(control), with the
     resting state NOT re-tuned. Sign and size are chosen on all families but one, and the prediction is tested on
     the family left out. That choice and the scoring are repeated with diagnosis labels permuted per participant
     (one permutation for all tasks). The control model and the driven regions come from the control maps of all
     tasks and are not refitted inside the permutations; a reviewer's check found no inflation from this.

Run: python adhd.py     (writes results/adhd.json and results/adhd_maps.npz; group statistics only)
"""

import csv
import json
import os
import sys
import time
from dataclasses import replace

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

import numpy as np

import cnp as D
import model as M
import network as net
import nulls
import predict

CANDIDATES = {                      # parameter -> what it stands for
    "g": "global gain (noradrenaline)",
    "g_str": "striatal gain (dopamine)",
    "kappa": "default-network suppression",
    "lam_thal": "reticular gating of thalamus",
    "w_cs": "cortico-striatal coupling",
    "G": "cortico-cortical coupling",
}
STEPS = np.array([-0.3, -0.2, -0.1, 0.1, 0.2, 0.3])           # relative change
MAX_MISS, MAX_FD = 0.25, 0.5


def quality():
    """Per task, the participants to exclude and why, plus how many could not be checked for head motion."""
    out = {t: {} for t in D.TASKS}
    unknown = {t: dict(CONTROL=0, ADHD=0) for t in D.TASKS}
    no_behaviour_rule = []
    f = D.PRIVATE / "behaviour_qc.csv"
    seen = set()
    if f.exists():
        for r in csv.DictReader(f.open()):
            t = r.get("task")
            try:
                miss = float(r.get("frac_missed") or "nan")
            except ValueError:
                continue
            if t in out and np.isfinite(miss):
                seen.add(t)
                if miss > MAX_MISS:
                    out[t][r["participant_id"]] = "missed responses"
    no_behaviour_rule = [t for t in D.TASKS if t not in seen]
    f = D.PRIVATE / "subjects.csv"
    if f.exists():
        for r in csv.DictReader(f.open()):
            for t in D.TASKS:
                try:
                    if float(r.get(f"fd_mean_{t}", "")) > MAX_FD:
                        out[t].setdefault(r["participant_id"], "head motion")
                except ValueError:
                    if r.get(f"parcellated_{t}") == "1" and r.get("diagnosis") in unknown[t]:
                        unknown[t][r["diagnosis"]] += 1
    return out, unknown, no_behaviour_rule


def group_data(exclude, units="raw"):
    """Per task: control and ADHD arrays (participants, regions) and ids, after exclusions."""
    out = {}
    for t in D.TASKS:
        try:
            ic, bc = D.maps(t, group="CONTROL", units=units)
            ia, ba = D.maps(t, group="ADHD", units=units)
        except (AssertionError, KeyError):
            continue
        kc = np.array([i not in exclude.get(t, {}) for i in ic], bool)
        ka = np.array([i not in exclude.get(t, {}) for i in ia], bool)
        if kc.sum() >= 20 and ka.sum() >= 15:
            out[t] = dict(control=bc[kc], adhd=ba[ka], ids=np.concatenate([ia[ka], ic[kc]]),
                          n_excluded=dict(control=int((~kc).sum()), adhd=int((~ka).sum())))
    return out


def split_half(a, c, rng, n):
    """Mean correlation between the difference map of one random half of both groups and that of the other half."""
    rs = []
    for _ in range(n):
        pa, pc = rng.permutation(len(a)), rng.permutation(len(c))
        w1 = D.welch(a[pa[: len(a) // 2]], c[pc[: len(c) // 2]], 5)
        w2 = D.welch(a[pa[len(a) // 2:]], c[pc[len(c) // 2:]], 5)
        m = np.isfinite(w1) & np.isfinite(w2)
        rs.append(nulls.pearson(w1[m], w2[m]))
    return float(np.mean(rs))


def difference_stats(gd, n_perm=1000, n_split=200, n_perm_rel=200, n_split_rel=40, seed=0):
    """Welch t maps, how reliable they are, and whether any region stands out against permuted labels.

    Labels are permuted per PARTICIPANT, once for all tasks, because the same people appear in every task. The
    split-half reliability is compared with the same statistic (a mean over splits) under permuted labels.
    """
    rng = np.random.default_rng(seed)
    people = np.unique(np.concatenate([d["ids"] for d in gd.values()]))
    is_adhd = np.zeros(len(people), bool)
    for d in gd.values():
        is_adhd[np.searchsorted(people, d["ids"][: len(d["adhd"])])] = True
    where = {t: np.searchsorted(people, d["ids"]) for t, d in gd.items()}
    stacked = {t: np.vstack([d["adhd"], d["control"]]) for t, d in gd.items()}
    out = {t: dict(welch=D.welch(d["adhd"], d["control"]), null_maps=np.zeros((n_perm, net.N)), null_max=np.zeros(n_perm),
                   null_rel=[]) for t, d in gd.items()}
    for k in range(n_perm):
        lab = rng.permutation(is_adhd)
        for t in gd:
            g = lab[where[t]]
            w = D.welch(stacked[t][g], stacked[t][~g])
            out[t]["null_maps"][k] = w
            out[t]["null_max"][k] = np.nanmax(np.abs(w))
            if k < n_perm_rel:
                out[t]["null_rel"].append(split_half(stacked[t][g], stacked[t][~g], rng, n_split_rel))
    res = {}
    for t, d in gd.items():
        w, o = out[t]["welch"], out[t]
        rel = split_half(d["adhd"], d["control"], rng, n_split)
        nr = np.array(o["null_rel"])
        res[t] = dict(welch=w, null_maps=o["null_maps"], n_adhd=len(d["adhd"]), n_control=len(d["control"]),
                      max_abs_t=float(np.nanmax(np.abs(w))),
                      p_max=float((1 + (o["null_max"] >= np.nanmax(np.abs(w))).sum()) / (1 + n_perm)),
                      n_regions_abs_t_over_3=int((np.abs(w[np.isfinite(w)]) > 3).sum()),
                      split_half_r=rel, split_half_null_95=float(np.percentile(nr, 95)),
                      split_half_p=float((1 + (nr >= rel).sum()) / (1 + len(nr))),
                      mean_t_by_network={n: float(np.nanmean(w[predict.R["net"] == n])) for n in net.NET7 + ["Subcortex"]})
    return res


def control_model(gd, quick=False):
    """Simulator fitted to the control maps of every task family; seeds from the same control maps."""
    targets = [D.tmap(gd[t]["control"]) for t in gd]
    seeds = [predict.seeds_of(x) for x in targets]
    p, f = predict.fit_simulator(targets, seeds, (), 60 if quick else 300, 100 if quick else 400, 0)
    return p, f, dict(zip(gd, seeds)), dict(zip(gd, targets))


def changed(p, name, rel):
    if name == "lam_thal":
        return replace(p, lam_thal=p.lam * (1 + rel))
    return replace(p, **{name: getattr(p, name) * (1 + rel)})


def model_differences(p, seeds):
    """diff[parameter][step][task] = map under the changed parameter minus the control map."""
    base = {t: M.Network(p).steady_map(s)[0][0] for t, s in seeds.items()}
    out = {}
    for name in CANDIDATES:
        out[name] = []
        for rel in STEPS:
            nw = M.Network(changed(p, name, rel), ref=p)
            row = {}
            for t, s in seeds.items():
                m, ok = nw.steady_map(s)
                row[t] = (m[0] - base[t]) if ok else np.full(net.N, np.nan)
            out[name].append(row)
    return out, base


def held_out(diffs, maps):
    """For each parameter and each left-out task: pick the step on the other tasks, score on the left-out one."""
    tasks = list(maps)
    res = {}
    for name, rows in diffs.items():
        res[name] = {}
        for t in tasks:
            fit = []
            for row in rows:
                rs = []
                for u in tasks:
                    if u == t:
                        continue
                    m = np.isfinite(row[u]) & np.isfinite(maps[u])
                    rs.append(nulls.pearson(row[u][m], maps[u][m]) if m.sum() > 10 and np.ptp(row[u][m]) > 0 else -1)
                fit.append(np.mean(rs))
            k = int(np.argmax(fit))
            m = np.isfinite(rows[k][t]) & np.isfinite(maps[t])
            r = nulls.pearson(rows[k][t][m], maps[t][m]) if m.sum() > 10 and np.ptp(rows[k][t][m]) > 0 else 0.0
            res[name][t] = (float(STEPS[k]), float(fit[k]), float(r))
    return res


def run(exclude, label, quick=False, n_perm=1000, units="raw"):
    gd = group_data(exclude, units)
    stats = difference_stats(gd, 200 if quick else n_perm, 50 if quick else 200, 40 if quick else 200)
    p, fit_r, seeds, targets = control_model(gd, quick)
    diffs, base = model_differences(p, seeds)
    obs = held_out(diffs, {t: stats[t]["welch"] for t in gd})
    nperm = len(next(iter(stats.values()))["null_maps"])
    null = {name: {t: [] for t in gd} for name in CANDIDATES}
    for k in range(nperm):                 # the choice of direction and size, and the scoring, are repeated; the
        h = held_out(diffs, {t: stats[t]["null_maps"][k] for t in gd})      # control model and seeds are not refitted
        for name in CANDIDATES:
            for t in gd:
                null[name][t].append(h[name][t][2])
    reliable = [t for t in gd if stats[t]["split_half_p"] < 0.05]
    need = min(4, len(gd))
    table = {}
    for name in CANDIDATES:
        table[name] = dict(meaning=CANDIDATES[name], per_task={})
        for t in gd:
            step, fit, r = obs[name][t]
            nn = np.array(null[name][t])
            table[name]["per_task"][t] = dict(step_chosen=step, fit_r_other_tasks=fit, held_out_r=r,
                                              null_95=float(np.percentile(nn, 95)),
                                              p_perm=float((1 + (nn >= r).sum()) / (1 + nperm)))
        steps = [v["step_chosen"] for v in table[name]["per_task"].values()]
        passed = [v["held_out_r"] > v["null_95"] for v in table[name]["per_task"].values()]
        mean_obs = float(np.mean([v["held_out_r"] for v in table[name]["per_task"].values()]))
        mean_null = np.mean([null[name][t] for t in gd], axis=0)
        table[name]["mean_held_out_r"] = mean_obs
        table[name]["mean_held_out_null_95"] = float(np.percentile(mean_null, 95))
        table[name]["mean_held_out_p"] = float((1 + (mean_null >= mean_obs).sum()) / (1 + nperm))
        table[name]["tasks_above_null"] = int(np.sum(passed))
        table[name]["same_sign"] = bool(len(set(np.sign(steps))) == 1)
        table[name]["supported"] = bool(np.sum(passed) >= need and table[name]["same_sign"] and len(reliable) >= need)
    summary = dict(label=label, units=units, tasks=list(gd), control_fit_r=float(fit_r),
                   control_params={k: getattr(p, k) for k in M.FITTED}, reliable_tasks=reliable,
                   n={t: dict(adhd=stats[t]["n_adhd"], control=stats[t]["n_control"], excluded=gd[t]["n_excluded"]) for t in gd},
                   difference={t: {k: v for k, v in stats[t].items() if k not in ("welch", "null_maps")} for t in gd},
                   parameters=table)
    arrays = {f"{label}__{t}__welch": stats[t]["welch"] for t in gd}
    arrays.update({f"{label}__{t}__control_t": targets[t] for t in gd})
    arrays.update({f"{label}__{t}__seed": seeds[t] for t in gd})
    arrays.update({f"{label}__{t}__model_control": base[t] for t in gd})
    for name in CANDIDATES:
        for k, rel in enumerate(STEPS):
            for t in gd:
                arrays[f"{label}__{t}__{name}__{rel:+.1f}"] = diffs[name][k][t]
    return summary, arrays, p


def main():
    quick = "--quick" in sys.argv
    t0 = time.time()
    ex, unknown, no_rule = quality()
    out, arrays = {}, {}
    for label, e, units in (("all_participants", {}, "raw"), ("after_exclusions", ex, "raw"),
                            ("percent_signal_change", ex, "psc")):
        s, a, p = run(e, label, quick, units=units)
        out[label] = s
        arrays.update(a)
        print(label, "tasks", s["tasks"], "control fit r", round(s["control_fit_r"], 3), "reliable:", s["reliable_tasks"])
        for t, d in s["difference"].items():
            print("  ", t, "n", d["n_adhd"], d["n_control"], "max|t|", round(d["max_abs_t"], 2), "p", round(d["p_max"], 3),
                  "split-half r", round(d["split_half_r"], 3), "p", round(d["split_half_p"], 3))
        for name, v in s["parameters"].items():
            print("  ", name, "mean held-out r", round(v["mean_held_out_r"], 3), "p", round(v["mean_held_out_p"], 3),
                  "tasks above null", v["tasks_above_null"], "same sign", v["same_sign"], "supported", v["supported"])
    out["exclusion_rules"] = dict(max_miss_fraction=MAX_MISS, max_mean_fd_mm=MAX_FD,
                                  n_excluded_by_task={t: len(v) for t, v in ex.items()},
                                  reasons={t: {r: list(v.values()).count(r) for r in set(v.values())} for t, v in ex.items()},
                                  head_motion_unknown=unknown, tasks_without_response_rule=no_rule)
    out["seconds"] = round(time.time() - t0)
    dest = net.HERE / ("results/quick" if quick else "results")
    dest.mkdir(exist_ok=True, parents=True)
    (dest / "adhd.json").write_text(json.dumps(out, indent=1))
    np.savez_compressed(dest / "adhd_maps.npz", **arrays)
    print("wrote", dest / "adhd.json", out["seconds"], "s")


if __name__ == "__main__":
    main()
