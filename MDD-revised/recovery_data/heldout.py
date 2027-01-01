"""Held-out forecast of recovery-block mood, per participant, OpenNeuro ds003709 (Keren et al. 2021).

Usage: uv run --no-project --with numpy --with scipy python -I heldout.py /tmp/dir-made-by-fetch heldout.json

Each model is fitted on blocks 1 and 2 (24 ratings: 2 block-start + 22 in-block) and then predicts the 13
block-3 ratings (block start + 12) from the real event times of every outcome, with no refitting.
Reads participant-level files from the temporary directory and writes group aggregates only.
"""
import csv
import glob
import json
import sys
from pathlib import Path

import numpy as np
from scipy import stats

LO, HI = 70.0, 955.0          # slider values of the controller's low and high targets -> mood 0..1
XSCALE = 10.0                 # outcomes are divided by this, so weights are mood units per 10 points
NBOOT = 2000
SEED = 20270101
TAU1 = np.geomspace(5, 3000, 48)          # seconds, grid for one time constant
TAU2 = np.geomspace(5, 3000, 18)          # coarser grid for pairs (fast, slow), slow >= 3 * fast
NTR, NTE = 24, 13
GROUPS = ("MDD", "HV")
LEVELS = ("indiv", "sharedtau", "pooled", "sharedtau_bygroup", "pooled_bygroup")


def load(folder):
    folder = Path(folder)
    people = {r["participant_id"]: r for r in csv.DictReader(open(folder / "participants.tsv"), delimiter="\t")}
    out = []
    for f in sorted(glob.glob(str(folder / "sub-*_task-MMI_events.tsv"))):
        sid = Path(f).name.split("_")[0]
        to, rpe, amt, tr, y, blk = [], [], [], [], [], []
        for r in csv.DictReader(open(f), delimiter="\t"):
            ph = r["trial_phase"]
            if ph == "ShowResult":
                to.append(float(r["onset_unadjusted"])); rpe.append(float(r["rpe"])); amt.append(float(r["amount_change"]))
            elif ph in ("TrialHappiness", "BlockStartHappiness"):
                tr.append(float(r["onset_unadjusted"])); y.append((float(r["slider_response"]) - LO) / (HI - LO))
                blk.append(max(int(r["block"]), 1))  # the first block-start rating is coded block 0
        tr, y, blk, to = np.array(tr), np.array(y), np.array(blk), np.array(to)
        if (blk < 3).sum() != NTR or (blk == 3).sum() != NTE or len(to) != 81 or np.any(np.diff(tr) <= 0) or np.any(np.diff(to) <= 0):
            raise ValueError(f"unexpected design in {sid}")
        out.append(dict(group=people[sid]["group"], to=to, rpe=np.array(rpe) / XSCALE, amt=np.array(amt) / XSCALE,
                        tr=tr, y=y, train=blk < 3, b1=(blk == 1)))
    return out


def integ(S, x_of, taus):
    """Leaky integral of past outcomes at every rating time: [len(taus), n_subj, 37]."""
    R = np.empty((len(taus), len(S), NTR + NTE))
    for i, s in enumerate(S):
        d = s["tr"][:, None] - s["to"][None, :]              # rating time minus outcome time
        past = d > 0
        for g, tau in enumerate(taus):
            R[g, i] = (np.exp(-np.where(past, d, 0.0) / tau) * past) @ x_of(s)
    return R


def solve_nn(A, c, yy):
    """Least squares with weights >= 0 (intercept already removed by centring). A [...,p,p], c [...,p]."""
    p = c.shape[-1]
    eps = 1e-12
    single = np.maximum(c / (np.diagonal(A, axis1=-2, axis2=-1) + eps), 0.0)
    if p == 1:
        b = single
    else:
        a11, a22, a12 = A[..., 0, 0], A[..., 1, 1], A[..., 0, 1]
        det = a11 * a22 - a12 ** 2
        ok = det > 1e-10 * (a11 * a22 + eps)
        det = np.where(ok, det, 1.0)
        full = np.stack([(a22 * c[..., 0] - a12 * c[..., 1]) / det, (a11 * c[..., 1] - a12 * c[..., 0]) / det], -1)
        feas = ok & (full >= 0).all(-1)
        s0 = np.stack([single[..., 0], np.zeros_like(single[..., 0])], -1)
        s1 = np.stack([np.zeros_like(single[..., 1]), single[..., 1]], -1)
        sse0 = -2 * (s0 * c).sum(-1) + np.einsum("...p,...pq,...q->...", s0, A, s0)
        sse1 = -2 * (s1 * c).sum(-1) + np.einsum("...p,...pq,...q->...", s1, A, s1)
        edge = np.where((sse0 <= sse1)[..., None], s0, s1)
        b = np.where(feas[..., None], full, edge)
    sse = yy - 2 * (b * c).sum(-1) + np.einsum("...p,...pq,...q->...", b, A, b)
    return b, sse


def metrics(resid):
    """resid = observed - predicted over the 13 block-3 ratings -> [rmse, bias, late3]."""
    return np.stack([np.sqrt((resid ** 2).mean(-1)), resid.mean(-1), resid[..., -3:].mean(-1)], -1)


class Model:
    def __init__(self, name, taus, R, S):
        """R: [G, N, 37, p] regressors at all rating times; taus: [G, q] seconds."""
        self.name, self.taus, self.p = name, np.atleast_2d(taus.T).T, R.shape[-1]
        tr = np.array([s["train"] for s in S])
        Y = np.array([s["y"] for s in S])
        self.ytr, self.yte = Y[tr].reshape(len(S), NTR), Y[~tr].reshape(len(S), NTE)
        self.Rtr = R[:, tr].reshape(R.shape[0], len(S), NTR, self.p)
        self.Rte = R[:, ~tr].reshape(R.shape[0], len(S), NTE, self.p)
        self.ybar = self.ytr.mean(1)
        self.Rbar = self.Rtr.mean(2)
        self.Rc = self.Rtr - self.Rbar[:, :, None, :]
        yc = self.ytr - self.ybar[:, None]
        self.Sxx = np.einsum("ginp,ginq->gipq", self.Rc, self.Rc)
        self.Sxy = np.einsum("ginp,in->gip", self.Rc, yc)
        self.Syy = (yc ** 2).sum(1)
        self.b, self.sse = solve_nn(self.Sxx, self.Sxy, self.Syy[None])            # per participant, per grid point
        self.dte = self.Rte - self.Rbar[:, :, None, :]
        pred = np.clip(self.ybar[None, :, None] + np.einsum("ginp,gip->gin", self.dte, self.b), 0, 1)
        self.met = metrics(self.yte[None] - pred)                                  # [G, N, 3]

    def indiv(self, idx):
        g = self.sse[:, idx].argmin(0)
        return self.met[g, idx], g

    def shared(self, idx):
        g = int(self.sse[:, idx].sum(1).argmin())
        return self.met[g, idx], g

    def pooled(self, idx):
        b, sse = solve_nn(self.Sxx[:, idx].sum(1), self.Sxy[:, idx].sum(1), self.Syy[idx].sum())
        g = int(sse.argmin())
        pred = np.clip(self.ybar[idx, None] + self.dte[g, idx] @ b[g], 0, 1)
        return metrics(self.yte[idx] - pred), g, b[g]


def replicate(models, base, grp, idx):
    """Refit everything that is shared across participants on the resample idx. Returns group means and parameters."""
    met, par = dict(base_carry=base["carry"][idx], base_block1_mean=base["block1_mean"][idx]), {}
    gi = grp[idx]
    for m in models:
        met[f"{m.name}_indiv"], g = m.indiv(idx)
        for G in GROUPS:
            par[f"{m.name}_indiv_meanlog10tau_{G}"] = np.log10(m.taus[g[gi == G]]).mean(0)
        met[f"{m.name}_sharedtau"], g = m.shared(idx)
        par[f"{m.name}_sharedtau_tau"] = m.taus[g]
        met[f"{m.name}_pooled"], g, b = m.pooled(idx)
        par[f"{m.name}_pooled_tau"], par[f"{m.name}_pooled_w"] = m.taus[g], b
        a = np.empty((len(idx), 3)); c = np.empty((len(idx), 3))
        for G in GROUPS:
            sub = idx[gi == G]
            a[gi == G], g = m.shared(sub)
            par[f"{m.name}_sharedtau_tau_{G}"] = m.taus[g]
            c[gi == G], g, b = m.pooled(sub)
            par[f"{m.name}_pooled_tau_{G}"], par[f"{m.name}_pooled_w_{G}"] = m.taus[g], b
        met[f"{m.name}_sharedtau_bygroup"], met[f"{m.name}_pooled_bygroup"] = a, c
    means = {k: np.array([v[gi == "MDD"].mean(0), v[gi == "HV"].mean(0), v.mean(0)]) for k, v in met.items()}  # [3 groups, 3 metrics]
    return means, par, met


def ci(point, reps):
    lo, hi = np.percentile(reps, [2.5, 97.5], axis=0)
    f = lambda v: [round(float(x), 4) for x in np.atleast_1d(v)]
    p, lo, hi = f(point), f(lo), f(hi)
    return [p[0], lo[0], hi[0]] if len(p) == 1 else dict(point=p, lo=lo, hi=hi)


def identifiability(models, grp):
    one, two, asym = models[:3]
    n = len(grp)
    gi = one.sse.argmin(0)
    thr = one.sse.min(0) * (1 + stats.f.ppf(0.95, 1, NTR - 3) / (NTR - 3))
    ok = one.sse <= thr[None]
    lo = np.array([TAU1[ok[:, i]].min() for i in range(n)]); hi = np.array([TAU1[ok[:, i]].max() for i in range(n)])
    edge = (lo <= TAU1[0]) | (hi >= TAU1[-1])
    w = one.b[gi, np.arange(n), 0]
    res = dict(single=dict(
        n_train_ratings=NTR, n_params=3,
        frac_tau_at_lower_grid_edge=float((gi == 0).mean()), frac_tau_at_upper_grid_edge=float((gi == len(TAU1) - 1).mean()),
        frac_weight_zero=float((w <= 0).mean()),
        frac_profile95_interval_reaches_grid_edge=float(edge.mean()),
        median_profile95_ratio_hi_over_lo=float(np.median(hi / lo)),
        frac_profile95_ratio_below_10=float(((hi / lo < 10) & ~edge).mean()),
        indiv_tau_quartiles_s={G: np.percentile(TAU1[gi[grp == G]], [25, 50, 75]).round(1).tolist() for G in GROUPS},
    ))
    g2 = two.sse.argmin(0); b2 = two.b[g2, np.arange(n)]
    res["two_tau"] = dict(
        n_params=5, frac_collapsed_to_one_component=float((b2 <= 0).any(1).mean()),
        median_frac_train_sse_reduction_vs_single=float(np.median(1 - two.sse.min(0) / np.maximum(one.sse.min(0), 1e-12))),
        note="the pair grid is coarser than the single grid, so the reduction can be slightly negative")
    g4 = asym.sse.argmin(0); b4 = asym.b[g4, np.arange(n)]
    res["asymmetric"] = dict(
        n_params=4, frac_positive_weight_zero=float((b4[:, 0] <= 0).mean()), frac_negative_weight_zero=float((b4[:, 1] <= 0).mean()),
        median_frac_train_sse_reduction_vs_single=float(np.median(1 - asym.sse.min(0) / np.maximum(one.sse.min(0), 1e-12))))
    return res


def recovery_sim(one, rng, nsim=40):
    """Simulate the single integrator with each participant's own event times, weight and noise; refit; report what comes back."""
    out = {}
    n = one.Rc.shape[1]
    for true in (30.0, 100.0, 300.0, 1000.0):
        g0 = int(np.abs(np.log(TAU1 / true)).argmin())
        w = one.b[g0, :, 0]
        sd = np.sqrt(one.sse[g0] / (NTR - 3))
        keep = w > 0
        ysim = w[None, :, None] * one.Rc[g0, :, :, 0][None] + rng.normal(0, 1, (nsim, n, NTR)) * sd[None, :, None]
        ysim -= ysim.mean(-1, keepdims=True)
        Sxy = np.einsum("gin,sin->sgi", one.Rc[..., 0], ysim)[..., None]
        b, sse = solve_nn(one.Sxx[None], Sxy, (ysim ** 2).sum(-1)[:, None, :])
        ind = TAU1[sse.argmin(1)][:, keep]                       # [nsim, n_keep]
        shared = TAU1[sse[:, :, keep].sum(2).argmin(1)]          # [nsim]
        out[f"true_tau_{TAU1[g0]:.0f}s"] = dict(
            n_participants_with_positive_weight=int(keep.sum()),
            indiv_recovered_quartiles_s=np.percentile(ind, [25, 50, 75]).round(1).tolist(),
            indiv_frac_within_factor_2=float(((ind / TAU1[g0] < 2) & (ind / TAU1[g0] > 0.5)).mean()),
            shared_recovered_quartiles_s=np.percentile(shared, [25, 50, 75]).round(1).tolist(),
            shared_frac_within_factor_2=float(((shared / TAU1[g0] < 2) & (shared / TAU1[g0] > 0.5)).mean()))
    return out


def run_input(S, key, grp, base, boot_idx, rng):
    x = lambda s: s[key]
    R1 = integ(S, x, TAU1)
    R2 = integ(S, x, TAU2)
    Rp, Rn = integ(S, lambda s: np.maximum(s[key], 0), TAU1), integ(S, lambda s: np.minimum(s[key], 0), TAU1)
    pairs = [(i, j) for i in range(len(TAU2)) for j in range(len(TAU2)) if TAU2[j] >= 3 * TAU2[i]]
    models = [
        Model("single", TAU1, R1[..., None], S),
        Model("two_tau", np.array([[TAU2[i], TAU2[j]] for i, j in pairs]), np.stack([np.stack([R2[i], R2[j]], -1) for i, j in pairs]), S),
        Model("asymmetric", TAU1, np.stack([Rp, Rn], -1), S),
        # not in the brief: the single integrator plus a downward linear drift with time on task (per 10 min, >= 0)
        Model("drift", TAU1, np.stack([R1, np.broadcast_to(-np.array([(s["tr"] - s["tr"][0]) / 600 for s in S]), R1.shape)], -1), S),
    ]
    allidx = np.arange(len(S))
    pm, pp, pmet = replicate(models, base, grp, allidx)
    bm, bp = {k: [] for k in pm}, {k: [] for k in pp}
    for idx in boot_idx:
        m, p, _ = replicate(models, base, grp, idx)
        for k in pm: bm[k].append(m[k])
        for k in pp: bp[k].append(p[k])
    bm = {k: np.array(v) for k, v in bm.items()}; bp = {k: np.array(v) for k, v in bp.items()}
    names = ("rmse", "bias", "late3_resid")
    gl = ("MDD", "HV", "ALL")
    res = dict(models={}, parameters={})
    for k in pm:
        level = next((l for l in LEVELS[::-1] if k.endswith("_" + l)), None)
        ref = "single_" + level if level else None
        e = dict(groups={G: {nm: ci(pm[k][a, j], bm[k][:, a, j]) for j, nm in enumerate(names)} for a, G in enumerate(gl)},
                 mdd_minus_hv={nm: ci(pm[k][0, j] - pm[k][1, j], bm[k][:, 0, j] - bm[k][:, 1, j]) for j, nm in enumerate(names)},
                 paired_rmse_minus_carry={G: ci(pm[k][a, 0] - pm["base_carry"][a, 0], bm[k][:, a, 0] - bm["base_carry"][:, a, 0]) for a, G in enumerate(gl)},
                 paired_rmse_minus_block1_mean={G: ci(pm[k][a, 0] - pm["base_block1_mean"][a, 0], bm[k][:, a, 0] - bm["base_block1_mean"][:, a, 0]) for a, G in enumerate(gl)},
                 frac_participants_rmse_below_carry={G: round(float((pmet[k][:, 0] < pmet["base_carry"][:, 0])[(grp == G) | (G == "ALL")].mean()), 3) for G in gl},
                 median_rmse={G: round(float(np.median(pmet[k][(grp == G) | (G == "ALL"), 0])), 4) for G in gl})
        if ref and ref != k:
            e["paired_rmse_minus_single_same_level"] = {G: ci(pm[k][a, 0] - pm[ref][a, 0], bm[k][:, a, 0] - bm[ref][:, a, 0]) for a, G in enumerate(gl)}
            e["mdd_minus_hv_of_paired_rmse_minus_single"] = ci((pm[k][0, 0] - pm[ref][0, 0]) - (pm[k][1, 0] - pm[ref][1, 0]),
                                                               (bm[k][:, 0, 0] - bm[ref][:, 0, 0]) - (bm[k][:, 1, 0] - bm[ref][:, 1, 0]))
        if k.endswith("_bygroup"):
            r2 = k[:-len("_bygroup")]
            e["paired_rmse_minus_all_sample_fit"] = {G: ci(pm[k][a, 0] - pm[r2][a, 0], bm[k][:, a, 0] - bm[r2][:, a, 0]) for a, G in enumerate(gl)}
        res["models"][k] = e
    for k in pp:
        res["parameters"][k] = ci(pp[k], bp[k])
    for m in models:  # group contrasts in the time constant(s), as log10 ratios MDD / HV
        for lev in ("sharedtau_tau", "pooled_tau"):
            a, b = f"{m.name}_{lev}_MDD", f"{m.name}_{lev}_HV"
            res["parameters"][f"{m.name}_{lev}_log10_ratio_mdd_over_hv"] = ci(np.log10(pp[a] / pp[b]), np.log10(bp[a] / bp[b]))
        a, b = f"{m.name}_indiv_meanlog10tau_MDD", f"{m.name}_indiv_meanlog10tau_HV"
        res["parameters"][f"{m.name}_indiv_meanlog10tau_mdd_minus_hv"] = ci(pp[a] - pp[b], bp[a] - bp[b])
    a, b = "asymmetric_pooled_w", "asymmetric_pooled_w"
    res["parameters"]["asymmetric_pooled_w_negative_minus_positive"] = ci(pp[a][1] - pp[a][0], bp[a][:, 1] - bp[a][:, 0])
    for G in GROUPS:
        a = f"asymmetric_pooled_w_{G}"
        res["parameters"][f"asymmetric_pooled_w_negative_minus_positive_{G}"] = ci(pp[a][1] - pp[a][0], bp[a][:, 1] - bp[a][:, 0])
    d = lambda q: q[f"asymmetric_pooled_w_{GROUPS[0]}"][..., 1] - q[f"asymmetric_pooled_w_{GROUPS[0]}"][..., 0] \
        - q[f"asymmetric_pooled_w_{GROUPS[1]}"][..., 1] + q[f"asymmetric_pooled_w_{GROUPS[1]}"][..., 0]
    res["parameters"]["asymmetric_pooled_w_negative_minus_positive_mdd_minus_hv"] = ci(d(pp), d(bp))
    res["identifiability"] = identifiability(models, grp)
    res["recovery_simulation_single"] = recovery_sim(models[0], rng)
    return res


def main(folder, out_path):
    S = load(folder)
    grp = np.array([s["group"] for s in S])
    rng = np.random.default_rng(SEED)
    yte = np.array([s["y"][~s["train"]] for s in S])
    base = dict(carry=metrics(yte - np.array([s["y"][s["train"]][-1] for s in S])[:, None]),
                block1_mean=metrics(yte - np.array([s["y"][s["b1"]][1:].mean() for s in S])[:, None]))
    where = {G: np.flatnonzero(grp == G) for G in GROUPS}
    boot_idx = [np.concatenate([rng.choice(where[G], len(where[G])) for G in GROUPS]) for _ in range(NBOOT)]
    last2 = np.array([s["tr"][s["train"]][-1] for s in S])
    res = dict(
        source=dict(dataset="OpenNeuro ds003709", license="CC0", paper_doi="10.7554/eLife.62051"),
        design=dict(train="blocks 1 and 2: 24 ratings per participant (2 block-start + 22 in-block), 54 outcomes",
                    test="block 3: 13 ratings (block start + 12), predicted from the real times of all 81 outcomes, no refit",
                    scale="mood = (slider - 70) / 885, predictions clipped to 0..1; residual = observed - predicted",
                    input_scale=f"outcome / {XSCALE:g}",
                    late3_resid="mean residual over the last 3 ratings of block 3; negative means mood is below the forecast",
                    test_times_s_after_last_block2_rating=[round(float(v), 1) for v in (np.array([s["tr"][~s["train"]] for s in S]) - last2[:, None]).mean(0)],
                    outcomes_between_last_block2_rating_and_first_block3_rating=round(float(np.mean(
                        [((s["to"] > s["tr"][s["train"]][-1]) & (s["to"] < s["tr"][~s["train"]][0])).sum() for s in S])), 2)),
        models=dict(
            base_carry="last block-2 rating, 0 parameters", base_block1_mean="mean of own 11 in-block ratings of block 1, 0 parameters",
            single="m0 + w * sum_k x_k exp(-(t - t_k)/tau), w >= 0; 3 parameters",
            two_tau="m0 + wf * I(tau_f) + ws * I(tau_s), wf, ws >= 0, tau_s >= 3 tau_f; 5 parameters",
            asymmetric="m0 + wp * I(tau; x>0) + wn * I(tau; x<0), wp, wn >= 0; 4 parameters",
            drift="not in the brief: m0 + w * I(tau) - d * (minutes on task / 10), w, d >= 0; 4 parameters"),
        levels=dict(indiv="every parameter per participant",
                    sharedtau="time constant(s) shared by all 51 (least total training error), m0 and weights per participant",
                    pooled="time constant(s) and weights shared by all 51, m0 per participant",
                    sharedtau_bygroup="as sharedtau, fitted within MDD and HV separately",
                    pooled_bygroup="as pooled, fitted within MDD and HV separately"),
        grids=dict(tau_single_s=[float(TAU1[0]), float(TAU1[-1]), len(TAU1)], tau_pair_s=[float(TAU2[0]), float(TAU2[-1]), len(TAU2)]),
        bootstrap=dict(n=NBOOT, unit="participant, resampled within group", shared_parameters_refitted_in_each_resample=True, interval="95% percentile"),
        n={G: int((grp == G).sum()) for G in GROUPS}, inputs={},
    )
    for key, label in (("rpe", "rpe"), ("amt", "amount_change")):
        res["inputs"][label] = run_input(S, key, grp, base, boot_idx, rng)
    rnd = lambda o: {k: rnd(v) for k, v in o.items()} if isinstance(o, dict) else [rnd(v) for v in o] if isinstance(o, list) \
        else round(o, 4) if isinstance(o, float) else o
    Path(out_path).write_text(json.dumps(rnd(res), indent=1))
    for label, r in res["inputs"].items():
        print("==", label)
        for k, e in r["models"].items():
            print(f"{k:32s}", *(f"{G} rmse {e['groups'][G]['rmse']} late {e['groups'][G]['late3_resid']}" for G in ("MDD", "HV")))


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
