"""Simulation 3: bipolar alternation in Model U1.

A. Noise-free bifurcation sweep of the reward gain g (other traits at their means): amplitude and period of the
   (m, a) oscillation, and the S branch visited.
B. Stochastic courses (15 years, 30 seeds per g) without and with sampled chronic-stress histories, with the
   unified fast sgACC fold (default) and with Model B's slow bistable s (ablation). Time depressed and manic,
   depressed:manic ratio, episode durations and frequency, polarity sequence, all as they come out.
C. Slow signatures in the 90 days before bipolar depressive episodes (this simulation, g above the Hopf point)
   versus unipolar depressive episodes (Simulation 2, primary configuration).

Usage: nix-shell --run "python prototype/sim3_bd.py"   (after sim2_population.py)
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

P = u1.load_params()
G_H = P["derived"]["g_hopf"]
G_LIST = sorted(set([0.5, 0.8, 1.0, 1.2, 1.4, 1.6, 1.8, 2.0, 2.4, 3.0] + [round(G_H * f, 3) for f in (0.9, 1.0, 1.1)]))
SEEDS = 30
YEARS = 15
BURN = 365
DAYS = YEARS * 365
DT = 0.2
WIN = 90
SIG_VARS = ("m", "q", "p", "N", "F", "D", "a", "v")
SMOKE = bool(os.environ.get("U1_SMOKE"))
if SMOKE:
    G_LIST, SEEDS, YEARS = [0.5, 2.0], 3, 2
    DAYS = YEARS * 365
TH0 = P["fast"]["th_S_modelB_geometry"]
CONDS = {
    "fast S fold, no chronic stress": (dict(), False),
    "fast S fold, with stress histories": (dict(), True),
    "slow s (Model B), no chronic stress": (dict(slow_s=True), False),
    "slow s (Model B), with stress histories": (dict(slow_s=True), True),
    "fast S fold at Model B geometry, no chronic stress": (dict(th_S_override=TH0), False),
    "fast S fold at Model B geometry, with stress histories": (dict(th_S_override=TH0), True),
}


def bifurcation():
    """Noise-free courses for a fine g grid; amplitude and period of m after a 3-year transient."""
    gs = np.round(np.linspace(0.3, 3.0, 5 if SMOKE else 55), 3)
    res = {}
    for name, kw in [("fast S fold", {}), ("slow s (Model B)", dict(slow_s=True)),
                     ("fast S fold at Model B geometry", dict(th_S_override=TH0))]:
        opts = u1.opts_with(**kw)
        B = len(gs)
        tr = u1.nominal_traits(P, B)
        tr["g"] = gs.copy()
        st, rf = u1.rest_state(P, tr, opts)
        st["m"] = st["m"] + 0.05  # small kick
        days = (4 if SMOKE else 6) * 365
        u = np.full((B, days), P["inputs"]["hassle_mu"])
        out = u1.simulate(P, tr, u, np.ones((B, days)), np.zeros((B, days)), opts=opts, dt=DT, state=st, refs=rf,
                          record=("m", "S", "s", "D", "V"))
        rec = out["rec"]
        tail = slice(3 * 365, days)
        m = rec["m"][:, tail]
        amp = (m.max(1) - m.min(1)) / 2
        per = []
        for b in range(B):
            x = m[b] - m[b].mean()
            up = np.flatnonzero((x[:-1] < 0) & (x[1:] >= 0))
            per.append(float(np.mean(np.diff(up))) if amp[b] > 1e-3 and len(up) > 2 else None)
        sv = rec["s" if kw.get("slow_s") else "S"][:, tail]
        res[name] = dict(g=gs.tolist(), m_max=m.max(1).tolist(), m_min=m.min(1).tolist(), amp=amp.tolist(),
                         period_days=per, frac_S_high=(sv > 0.5).mean(1).tolist())
        osc = [g for g, a in zip(gs, amp) if a > 0.01]
        res[name]["g_onset_numerical"] = float(min(osc)) if osc else None
    return res


def run_cond(args):
    cname, gi, seeds = args
    kw, chronic = CONDS[cname]
    opts = u1.opts_with(**kw)
    g = G_LIST[gi]
    B = len(seeds)
    rng = np.random.default_rng(7000 + 100 * gi + 17 * list(CONDS).index(cname))
    tr = u1.nominal_traits(P, B)
    tr["g"] = np.full(B, g)
    u, R, xi, ch = u1.make_inputs(P, B, DAYS + BURN, rng, chronic=chronic, burn=BURN)
    out = u1.simulate(P, tr, u, R, xi, opts=opts, dt=DT, record=("N", "S", "s", "V", "D", "q", "p", "m", "a", "F", "v"),
                      record_from=BURN)
    rec = out["rec"]
    sbv = "s" if kw.get("slow_s") else "S"
    eps = u1.readouts(P, rec, s_branch_var=sbv)
    rows = []
    sig = []
    for b, e in enumerate(eps):
        ep = sorted([(s, L, "D") for s, L in e["MDE"]] + [(s, L, "M") for s, L in e["MAN"]])
        seq = "".join(x[2] for x in ep)
        # manic episodes followed by a depressive episode before the next manic one
        mf = sum(1 for i in range(len(seq) - 1) if seq[i] == "M" and seq[i + 1] == "D")
        rows.append(dict(g=g, dep_days=int(sum(L for _, L in e["MDE"])), man_days=int(sum(L for _, L in e["MAN"])),
                         n_MDE=len(e["MDE"]), n_MAN=len(e["MAN"]), MDE_len=[L for _, L in e["MDE"]],
                         MAN_len=[L for _, L in e["MAN"]], seq=seq, M_then_D=mf,
                         S_high_frac=float((rec[sbv][b] > 0.5).mean()),
                         D_high_frac=float((rec["D"][b] > P["readout"]["theta_D"]).mean())))
        if g > G_H * 1.05 and e["MAN"]:
            for t0, L in e["MDE"]:
                if t0 >= WIN:
                    sig.append(np.stack([rec[k][b, t0 - WIN:t0 + 1] for k in SIG_VARS]))
    trace = None
    if seeds[0] == 0:
        trace = {k: rec[k][0, :4 * 365].tolist() for k in ("m", "D", "S", "s", "V", "a")}
    return dict(cond=cname, g=g, rows=rows, sig=(np.stack(sig) if sig else np.zeros((0, len(SIG_VARS), WIN + 1))),
                trace=trace, unconverged=out["n_unconverged"])


def summarise_rows(rows):
    days = DAYS
    dep = np.array([r["dep_days"] for r in rows]) / days
    man = np.array([r["man_days"] for r in rows]) / days
    mdl = sum([r["MDE_len"] for r in rows], [])
    mnl = sum([r["MAN_len"] for r in rows], [])
    n_ep = np.array([r["n_MDE"] + r["n_MAN"] for r in rows])
    n_man = sum(r["n_MAN"] for r in rows)
    both = np.mean([(r["n_MDE"] > 0) and (r["n_MAN"] > 0) for r in rows])
    mono = np.mean([(r["n_MDE"] > 0) != (r["n_MAN"] > 0) for r in rows])
    return dict(
        frac_dep=float(dep.mean()), frac_man=float(man.mean()),
        ratio_dep_to_man=float(dep.sum() / man.sum()) if man.sum() > 0 else None,
        MDE_len_median=float(np.median(mdl)) if mdl else None, MDE_len_mean=float(np.mean(mdl)) if mdl else None,
        MAN_len_median=float(np.median(mnl)) if mnl else None, MAN_len_mean=float(np.mean(mnl)) if mnl else None,
        episodes_per_year=float(n_ep.mean() / YEARS),
        frac_runs_both_poles=float(both), frac_runs_one_pole_only=float(mono),
        frac_manic_followed_by_dep=float(sum(r["M_then_D"] for r in rows) / n_man) if n_man else None,
        frac_runs_any_episode=float(np.mean(n_ep > 0)),
        frac_S_high=float(np.mean([r["S_high_frac"] for r in rows])),
    )


def auc(x_pos, x_neg):
    """P(X_pos > X_neg) with ties counted half (Mann-Whitney)."""
    x_pos, x_neg = np.asarray(x_pos), np.asarray(x_neg)
    if len(x_pos) == 0 or len(x_neg) == 0:
        return None
    gt = (x_pos[:, None] > x_neg[None, :]).mean()
    eq = (x_pos[:, None] == x_neg[None, :]).mean()
    return float(gt + 0.5 * eq)


def signatures(bip, uni):
    i = {k: j for j, k in enumerate(SIG_VARS)}

    def feats(arr):
        if len(arr) == 0:
            return {}
        m = arr[:, i["m"]]
        return dict(peak_m_pre=m[:, :-7].max(1), m_drop=m[:, :-7].max(1) - m[:, -1], q_onset=arr[:, i["q"], -1],
                    p_onset=arr[:, i["p"], -1], N_onset=arr[:, i["N"], -1], F_onset=arr[:, i["F"], -1],
                    a_onset=arr[:, i["a"], -1])
    fb, fu = feats(bip), feats(uni)
    out = dict(n_bipolar_episodes=int(len(bip)), n_unipolar_episodes=int(len(uni)))
    for k in (fb.keys() if fb else []):
        out[k] = dict(bipolar_median=float(np.median(fb[k])), unipolar_median=float(np.median(fu[k])) if fu else None,
                      AUC_bipolar_gt_unipolar=auc(fb[k], fu[k]) if fu else None)
    out["mean_traj_bipolar"] = {k: bip[:, i[k]].mean(0).tolist() for k in SIG_VARS} if len(bip) else None
    out["mean_traj_unipolar"] = {k: uni[:, i[k]].mean(0).tolist() for k in SIG_VARS} if len(uni) else None
    return out


def main():
    t0 = time.time()
    jobs = []
    for cname in CONDS:
        for gi in range(len(G_LIST)):
            jobs.append((cname, gi, list(range(SEEDS))))
    with Pool(15) as pool:
        asy = pool.map_async(run_cond, jobs, chunksize=1)
        bif = bifurcation()
        res = asy.get()
    summ = {}
    for cname in CONDS:
        summ[cname] = {}
        for g in G_LIST:
            rows = sum([r["rows"] for r in res if r["cond"] == cname and r["g"] == g], [])
            summ[cname][str(g)] = summarise_rows(rows)
        summ[cname]["unconverged"] = int(sum(r["unconverged"] for r in res if r["cond"] == cname))
    empty = np.zeros((0, len(SIG_VARS), WIN + 1))
    bip = np.concatenate([r["sig"] for r in res if r["cond"].startswith("fast S fold,")] or [empty])
    bip_b = np.concatenate([r["sig"] for r in res if r["cond"].startswith("fast S fold at Model B")] or [empty])
    unip_path = HERE / "results" / "sim2_unipolar_signatures.npy"
    uni = np.load(unip_path) if unip_path.exists() else np.zeros((0, len(SIG_VARS), WIN + 1))
    sigs = signatures(bip, uni)
    sigs_b = signatures(bip_b, uni)
    traces = {f"{r['cond']}|{r['g']}": r["trace"] for r in res if r["trace"] is not None}
    out = dict(g_hopf_linear=G_H, g_list=G_LIST, bifurcation=bif, summary=summ, signatures=sigs,
               signatures_modelB_geometry=sigs_b, runtime_s=time.time() - t0)
    (HERE / "results" / "sim3_summary.json").write_text(json.dumps(out, indent=1))
    pr = dict(g_hopf_linear=G_H, onset=dict((k, v["g_onset_numerical"]) for k, v in bif.items()),
              summary=summ, signatures={k: v for k, v in sigs.items() if not k.startswith("mean_traj")},
              signatures_modelB_geometry={k: v for k, v in sigs_b.items() if not k.startswith("mean_traj")})
    print(json.dumps(pr, indent=1))
    try:
        figure(out, traces)
    except Exception as e:  # keep the results even if plotting fails
        print("FIGURE FAILED", repr(e))


def figure(out, traces):
    plt.rcParams.update({"font.size": 10})
    fig, ax = plt.subplots(2, 3, figsize=(16, 9.5))
    bif = out["bifurcation"]
    a = ax[0, 0]
    for name, c in [("fast S fold", "k"), ("slow s (Model B)", "C1"), ("fast S fold at Model B geometry", "C2")]:
        b = bif[name]
        a.plot(b["g"], b["m_max"], color=c, label=f"{name}: max m")
        a.plot(b["g"], b["m_min"], color=c, ls="--", label=f"{name}: min m")
    a.axvline(out["g_hopf_linear"], color="grey", ls=":", label="linear Hopf estimate")
    a.axvline(P["traits"]["g"], color="C2", ls=":", label="healthy g")
    a.set_xlabel("reward-loop gain g")
    a.set_ylabel("tonic reward drive m (after 3-year transient)")
    a.set_title("(a) noise-free bifurcation diagram")
    a.legend(fontsize=7)
    # (b) traces
    a = ax[0, 1]
    gsel = [g for g in out["g_list"] if g >= out["g_hopf_linear"] * 1.2][:1] or [out["g_list"][-1]]
    for k, (cname, c) in enumerate([("fast S fold, no chronic stress", "k"), ("slow s (Model B), no chronic stress", "C1")]):
        tr = traces.get(f"{cname}|{gsel[0]}")
        if tr is None:
            continue
        t = np.arange(len(tr["m"])) / 365.0
        a.plot(t, np.array(tr["m"]) + 2.2 * k, color=c, lw=0.8, label=f"m, {cname.split(',')[0]}")
        sv = np.array(tr["s"] if "slow" in cname else tr["S"])
        a.fill_between(t, 2.2 * k - 1.0, 2.2 * k - 1.0 + 0.4 * (sv > 0.5), color="C3", alpha=0.5,
                       label="S high branch" if k == 0 else None)
    a.set_xlabel("years")
    a.set_ylabel("m (offset 2.2 between models)")
    a.set_title(f"(b) example courses at g = {gsel[0]}")
    a.legend(fontsize=7)
    # (c) time fractions
    a = ax[0, 2]
    for cname, c, ls in [("fast S fold, no chronic stress", "k", "-"), ("fast S fold, with stress histories", "C3", "-"),
                         ("slow s (Model B), no chronic stress", "C1", "--"),
                         ("fast S fold at Model B geometry, no chronic stress", "C2", ":")]:
        S = out["summary"][cname]
        gs = out["g_list"]
        a.plot(gs, [S[str(g)]["frac_dep"] * 100 for g in gs], color=c, ls=ls, marker="o", ms=3, label=f"depressed, {cname}")
        a.plot(gs, [S[str(g)]["frac_man"] * 100 for g in gs], color=c, ls=ls, marker="^", ms=3, alpha=0.6, label=f"manic, {cname}")
    a.axvline(out["g_hopf_linear"], color="grey", ls=":")
    a.set_xlabel("reward-loop gain g")
    a.set_ylabel("% of days in episode")
    a.set_title("(c) time depressed and manic")
    a.legend(fontsize=6)
    # (d) episode durations
    a = ax[1, 0]
    for cname, c in [("fast S fold, no chronic stress", "k"), ("fast S fold, with stress histories", "C3"),
                     ("slow s (Model B), no chronic stress", "C1"), ("fast S fold at Model B geometry, no chronic stress", "C2")]:
        S = out["summary"][cname]
        gs = [g for g in out["g_list"] if S[str(g)]["MDE_len_median"] is not None]
        a.plot(gs, [S[str(g)]["MDE_len_median"] for g in gs], "o-", color=c, ms=3, label=f"depressive, {cname}")
        gs = [g for g in out["g_list"] if S[str(g)]["MAN_len_median"] is not None]
        a.plot(gs, [S[str(g)]["MAN_len_median"] for g in gs], "^--", color=c, ms=3, label=f"manic, {cname}")
    a.set_xlabel("reward-loop gain g")
    a.set_ylabel("median episode duration (days)")
    a.set_title("(d) episode durations as they come out")
    a.legend(fontsize=6)
    # (e) episodes per year
    a = ax[1, 1]
    for cname, c in [("fast S fold, no chronic stress", "k"), ("fast S fold, with stress histories", "C3"),
                     ("slow s (Model B), no chronic stress", "C1"), ("slow s (Model B), with stress histories", "C4")]:
        S = out["summary"][cname]
        a.plot(out["g_list"], [S[str(g)]["episodes_per_year"] for g in out["g_list"]], "o-", color=c, ms=3, label=cname)
    a.axvline(out["g_hopf_linear"], color="grey", ls=":")
    a.set_xlabel("reward-loop gain g")
    a.set_ylabel("episodes per year")
    a.set_title("(e) episode frequency")
    a.legend(fontsize=6)
    # (f) signatures
    a = ax[1, 2]
    sg = out["signatures"]
    t = np.arange(-WIN, 1)
    if sg.get("mean_traj_bipolar") is None:
        sg = dict(sg)
        sb = out["signatures_modelB_geometry"]
        sg["mean_traj_bipolar"], sg["n_bipolar_episodes"] = sb.get("mean_traj_bipolar"), sb.get("n_bipolar_episodes")
        a.text(0.02, 0.02, "bipolar episodes from the Model-B-geometry fold\n(none at the frozen fold placement)",
               transform=a.transAxes, fontsize=7)
    for key, c, lab in [("mean_traj_bipolar", "C4", "bipolar"), ("mean_traj_unipolar", "C0", "unipolar")]:
        tr = sg.get(key)
        if tr is None:
            continue
        a.plot(t, tr["m"], color=c, label=f"m, {lab} (n={sg['n_bipolar_episodes' if lab == 'bipolar' else 'n_unipolar_episodes']})")
        a.plot(t, tr["q"], color=c, ls="--", label=f"q, {lab}")
        a.plot(t, tr["p"], color=c, ls=":", label=f"p, {lab}")
    a.set_xlabel("days before depressive-episode onset")
    a.set_ylabel("slow variable (mean over episodes)")
    a.set_title("(f) slow signatures before depressive episodes")
    a.legend(fontsize=7)
    fig.suptitle("Simulation 3 (Model U1): reward gain sweep, bipolar alternation and pre-episode signatures", fontsize=12)
    fig.tight_layout()
    fig.savefig(HERE / "figures" / "sim3_bd.png", dpi=130)


if __name__ == "__main__":
    main()
