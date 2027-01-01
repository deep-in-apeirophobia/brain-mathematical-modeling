"""Collect everything the HTML report shows into report/data.json. Group statistics and model output only.

Also runs the full time-resolved pipeline (event timing -> neural activity -> balloon model -> regression) for every
held-out task with that fold's fitted parameters, so the report can say how the full pipeline scores and how closely
it agrees with the fast fixed-point maps used during fitting.

Run after predict.py and adhd.py:  python export_report_data.py
"""

import json
import os
import sys

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")

import numpy as np

import baselines as B
import cnp as D
import hemo
import model as M
import network as net
import nulls
import predict

R = net.regions()



def rnd(a, k=4):
    a = np.asarray(a, float)
    return [None if not np.isfinite(x) else round(float(x), k) for x in a.ravel()]


def triplets(m):
    i, j = np.nonzero(m)
    return [[int(a), int(b), round(float(m[a, b]), 5)] for a, b in zip(i, j)]


def main():
    quick = "--quick" in sys.argv
    source = net.HERE / ("results/quick" if quick else "results")
    out_path = (source if quick else net.HERE / "report") / "data.json"
    pred = json.loads((source / "prediction.json").read_text())
    pm = np.load(source / "prediction_maps.npz")
    adhd = json.loads((source / "adhd.json").read_text())
    am = np.load(source / "adhd_maps.npz")
    S = net.structure()
    out = dict(regions=dict(names=R["names"], net=list(R["net"]), kind=list(R["kind"]), hemi=list(R["hemi"]),
                            centroid=[rnd(c, 1) for c in R["centroid"]]),
               net7=net.NET7, prediction=pred, adhd=adhd)

    # ---- maps of the primary split ------------------------------------------------------------------------------
    tasks = [str(t) for t in pm["tasks"]]
    methods = [m for m in pred["mean_r"]]
    out["maps"] = {t: dict(test=rnd(pm[f"{t}__test"], 3), train=rnd(pm[f"{t}__train"], 3), seed=rnd(pm[f"{t}__seed"], 3),
                           **{m: rnd(pm[f"{t}__{m}"], 5) for m in methods}) for t in tasks}

    # ---- full pipeline on the held-out folds ---------------------------------------------------------------------
    full = {}
    series = None
    for t in tasks:
        f = pred["fitted"][t]["simulator"]
        p = M.Params(**{k: f[k] for k in M.FITTED})
        nw = M.Network(p)
        seed = pm[f"{t}__seed"]
        on, du, n_scans, tr = D.events(t)
        beta, ser = hemo.simulate_task_map(nw, seed, on, du, n_scans, tr, return_series=True)
        steady = pm[f"{t}__simulator"]
        target = pm[f"{t}__test"]
        m = predict.score_mask(target, seed, True)
        full[t] = dict(r_full_vs_steady=nulls.pearson(beta, steady), r_full=nulls.pearson(beta[m], target[m]),
                       r_steady=nulls.pearson(steady[m], target[m]), n_events=int(len(on)), n_scans=n_scans, tr=tr,
                       map=rnd(beta, 8), scores=predict.scores(beta, target, seed, None, R["centroid"]))
        if t == "scap":
            top = int(np.argmax(seed))
            dmn = [i for i in net.index(kind="cortex", net="Default") if seed[i] == 0]
            far = int(dmn[int(np.argmin(steady[dmn]))])
            thal = R["names"].index("Lthal")
            step = 5                                                  # 0.5 s resolution is enough for a figure
            sl = slice(0, int(240 / 0.1), step)
            series = dict(task=t, t=rnd(ser["t"][sl], 1), box=rnd(ser["box"][sl], 0),
                          regions=[R["names"][i] for i in (top, far, thal)],
                          E=[rnd((ser["E"][sl, i] - ser["rest"][i]), 4) for i in (top, far, thal)],
                          bold=[rnd(ser["bold"][sl, i], 4) for i in (top, far, thal)],
                          design=rnd(ser["X"][:120, 0], 4), tr=tr)
    out["full_pipeline"] = full
    out["series"] = series

    # ---- the control model for the interactive simulator -----------------------------------------------------------
    cp = adhd["all_participants"]["control_params"]
    p = M.Params(**cp)
    nw = M.Network(p)
    out["model"] = dict(params={k: getattr(p, k) for k in p.__dataclass_fields__}, bounds=M.BOUNDS,
                        blocks={k: triplets(S[k]) for k in ("ee_ctx", "ee_thal", "ee_cs", "ee_other", "inh", "cb", "D")},
                        rest_E=rnd(nw.rest_E, 4), rest_I=rnd(nw.rest_I, 4), bE=rnd(nw.bE, 8), bI=rnd(nw.bI, 8))
    label = "all_participants"
    out["control_seeds"] = {t: rnd(am[f"{label}__{t}__seed"], 4) for t in adhd[label]["tasks"]}
    t0 = adhd[label]["tasks"][0]
    s0 = am[f"{label}__{t0}__seed"]
    out["check"] = dict(seed=rnd(s0, 4), expected=rnd(nw.steady_map(np.array(rnd(s0, 4), float))[0][0], 7))
    hi = M.Network(M.Params(**{**cp, "g": 1.2, "kappa": cp["kappa"] * 0.7}), ref=p)
    out["check"]["expected_changed"] = rnd(hi.steady_map(np.array(rnd(s0, 4), float))[0][0], 7)

    # ---- ADHD maps ----------------------------------------------------------------------------------------------
    out["adhd_maps"] = {}
    for lab in ("all_participants", "after_exclusions"):
        out["adhd_maps"][lab] = {}
        for t in adhd[lab]["tasks"]:
            d = dict(welch=rnd(am[f"{lab}__{t}__welch"], 3), control_t=rnd(am[f"{lab}__{t}__control_t"], 3),
                     seed=rnd(am[f"{lab}__{t}__seed"], 3), model_control=rnd(am[f"{lab}__{t}__model_control"], 5))
            for name, v in adhd[lab]["parameters"].items():
                step = v["per_task"][t]["step_chosen"]
                d[name] = rnd(am[f"{lab}__{t}__{name}__{step:+.1f}"], 6)
            out["adhd_maps"][lab][t] = d

    # ---- behaviour QC, group counts only ---------------------------------------------------------------------------
    import csv
    qc = []
    f = D.PRIVATE / "behaviour_qc.csv"
    if f.exists():
        rows = [r for r in csv.DictReader(f.open()) if r.get("frac_missed") not in ("", "nan", None)]
        for t in ("scap", "stopsignal", "taskswitch"):
            for grp in ("ADHD", "CONTROL"):
                r = [x for x in rows if x["task"] == t and x["diagnosis"] == grp]
                miss = sorted((int(float(x["n_missed"])) for x in r), reverse=True)
                qc.append(dict(task=t, group=grp, n=len(r), total_missed=int(sum(miss)), top4=int(sum(miss[:4])),
                               over_25pct=int(sum(float(x["frac_missed"]) > 0.25 for x in r)),
                               longest_opening_run=int(max(int(float(x["leading_misses"] or 0)) for x in r))))
    out["qc"] = qc

    # ---- baseline ingredients, for the reader who wants to see them -------------------------------------------------
    out["n_regions"] = dict(total=net.N, cortex=net.NC, with_measured_wiring=net.NS)
    out_path.parent.mkdir(exist_ok=True)
    out_path.write_text(json.dumps(out, separators=(",", ":")))
    print("wrote", out_path, round(out_path.stat().st_size / 1e3), "kB")
    for t, v in full.items():
        print(t, {k: round(x, 3) for k, x in v.items() if k.startswith("r_")})


if __name__ == "__main__":
    main()
