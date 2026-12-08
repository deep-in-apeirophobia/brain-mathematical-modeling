"""P2: constant stress on the sgACC input in BD Model B (g = 1.6).

For each stress level: share of days manic and depressed, depressed:manic day ratio, episodes per year, mean
episode lengths, and the share of manic episodes followed by a depressive one. Runs: 16 seeds x 2 years (the
setting of bpd/simulations/sim3_sweep.py) and, as a check, 16 seeds x 10 years; one run without noise
(sigma_xi = 0, 2 years) per stress level; and the fixed points of the slow layer with their leading eigenvalues.
"""

import time

import numpy as np

import _common as C

mb = C.mb
P = mb.BD
SEEDS = list(range(16))
STRESS = np.array([-1.0, -0.8, -0.6, -0.4, -0.3, -0.2, -0.15, -0.1, -0.05, 0.0, 0.05, 0.1, 0.15, 0.2, 0.25, 0.3,
                   0.35, 0.4, 0.5, 0.6, 0.8, 1.0])
DSM = {"min_manic": 7.0, "min_dep": 14.0}   # DSM-5 minimum durations of a manic and a major depressive episode
JUDD = 31.9 / 8.9                           # Judd et al. 2002, BD-I: % of weeks depressive vs manic/hypomanic


def sweep(days, record, extra_det):
    nS, nK = len(STRESS), len(SEEDS)
    S_run = np.repeat(STRESS, nK)
    seeds = [k for _ in STRESS for k in SEEDS]
    sig = np.full(len(seeds), P.sigma_xi)
    if extra_det:
        S_run = np.r_[S_run, STRESS]
        seeds = seeds + [0] * nS
        sig = np.r_[sig, np.zeros(nS)]
    c = C.simulate_batch(P, LAND, days, seeds, stress=S_run, record=record, params={"sigma_xi": sig})
    rows, det = [], []
    for j, S in enumerate(STRESS):
        cols = list(range(j * nK, (j + 1) * nK))
        st = C.pooled_stats(c, cols=cols)
        st_dsm = C.pooled_stats(c, cols=cols, **DSM)
        st["dsm"] = {k: st_dsm[k] for k in ("episodes_per_year", "manic_per_year", "depressed_per_year",
                                            "manic_len", "depressed_len", "n_manic", "n_depressed",
                                            "manic_then_dep")}
        st["S"] = float(S)
        st["ill"] = st["manic"] + st["depressed"]
        rows.append(st)
        if extra_det:
            d = C.pooled_stats(c, cols=[nS * nK + j])
            d["S"] = float(S)
            # period of the deterministic course: mean interval between manic onsets in the second half
            state = mb.classify(c["m"][:, nS * nK + j], c["s"][:, nS * nK + j])
            on = np.flatnonzero(np.diff((state == 1).astype(int)) == 1) * c["dt"]
            on = on[on > days / 2]
            d["period"] = float(np.mean(np.diff(on))) if len(on) > 2 else None
            d["end_state"] = mb.STATE_NAMES[int(state[-1])]
            det.append(d)
    ex = {}
    for S0 in (0.0, 0.15, 0.4, -0.4):
        j = list(STRESS).index(S0)
        b = j * nK + 4
        step = int(round(1.0 / c["dt"]))
        ex[str(S0)] = {"t": c["t"][::step], "state": mb.classify(c["m"][::step, b], c["s"][::step, b]),
                       "m": c["m"][::step, b], "s": c["s"][::step, b]}
    return rows, det, ex


def main():
    global LAND
    t0 = time.time()
    LAND = mb.Landscape(P)
    two, det, ex = sweep(730.0, 0.05, True)
    print(f"2-year runs {time.time() - t0:.0f} s")
    ten, _, _ = sweep(3650.0, 0.25, False)
    print(f"10-year runs {time.time() - t0:.0f} s")
    curve = C.fixed_point_curve(P, LAND)
    fps = {str(float(S)): C.fixed_points_at(P, LAND, float(S), curve) for S in STRESS}
    d = np.diff(curve[:, 2])
    folds = [float(curve[i, 2]) for i in np.flatnonzero(np.sign(d[:-1]) != np.sign(d[1:])) + 1]

    def first(rows, key, thr):
        r = next((r for r in rows if r[key] >= thr and r["S"] >= 0), None)
        return r
    judd2, judd10 = first(two, "dep_to_manic_days", 3.0), first(ten, "dep_to_manic_days", 3.0)
    data = {
        "settings": {"params": "BD (g = 1.6)", "seeds": len(SEEDS), "stress": STRESS, "dt": 0.05, "burn_days": 60,
                     "dsm_min_days": DSM, "judd_ratio": JUDD,
                     "depressed": "s > 0.5", "manic": "s <= 0.5 and m > 0.35"},
        "two_years": two, "ten_years": ten, "deterministic_2y": det, "examples": ex,
        "fixed_points": fps, "bistable_band": sorted(folds),
        "summary": {"first_S_ratio_3_two_years": judd2 and judd2["S"],
                    "first_S_ratio_3_ten_years": judd10 and judd10["S"],
                    "at_ratio_3_two_years": judd2, "at_ratio_3_ten_years": judd10,
                    "baseline_two_years": next(r for r in two if r["S"] == 0.0),
                    "baseline_ten_years": next(r for r in ten if r["S"] == 0.0)},
    }
    C.save_json("p2_bd_stress", data)
    figure(C.load_json("p2_bd_stress"))
    print(f"done {time.time() - t0:.0f} s")


def figure(d):
    plt = C.plt
    fig, ax = plt.subplots(2, 3, figsize=(12.5, 7.6), layout="constrained")
    two, ten = d["two_years"], d["ten_years"]
    S = np.array([r["S"] for r in two])
    lo, hi = d["bistable_band"]

    def band(a):
        a.axvspan(lo, hi, color="#efedf9", lw=0, zorder=0)

    a = ax[0, 0]
    band(a)
    for key, col, lab in (("manic", C.ORANGE, "manic"), ("depressed", C.VIOLET, "depressed")):
        y = np.array([100 * r[key] for r in two])
        e = np.array([100 * r[key + "_sd"] for r in two])
        a.fill_between(S, y - e, y + e, color=col, alpha=0.15, lw=0)
        a.plot(S, y, color=col, marker="o", label=f"% days {lab}")
        a.plot(S, [100 * r[key] for r in ten], color=col, ls=":", lw=1.2)
    a.plot([], [], color=C.INK_2, ls=":", lw=1.2, label="10-year runs")
    a.set(xlabel="constant stress S (input to sgACC)", ylabel="% of days (mean ± SD of 16 seeds, 2 years)",
          ylim=(-2, 102))
    a.text(0.62, 40, "shaded: depressed fixed\npoint also stable", fontsize=7.5, color=C.INK_2, va="bottom")
    a.legend(loc="center left")
    C.panel(a, "a", "Time in each state")

    a = ax[0, 1]
    band(a)
    ok = [r["manic"] > 0 for r in two]
    a.semilogy(S[ok], [r["dep_to_manic_days"] for r, o in zip(two, ok) if o], color=C.INK, marker="o",
               label="2-year runs")
    ok10 = [r["manic"] > 0 for r in ten]
    a.semilogy(S[ok10], [r["dep_to_manic_days"] for r, o in zip(ten, ok10) if o], color=C.INK_2, ls=":",
               label="10-year runs")
    a.axhline(d["settings"]["judd_ratio"], color=C.ORANGE, ls="--", lw=1.0)
    a.text(S[0], d["settings"]["judd_ratio"] * 1.12, "Judd et al. 2002: 3.6 : 1", color=C.INK_2, fontsize=7.5)
    a.axhline(1, color=C.MUTED, lw=0.6)
    a.set(xlabel="constant stress S", ylabel="depressed days / manic days")
    a.legend(loc="upper left")
    C.panel(a, "b", "Depressed : manic day ratio")

    a = ax[0, 2]
    band(a)
    a.plot(S, [r["episodes_per_year"] for r in two], color=C.INK, marker="o", label="all episodes")
    a.plot(S, [r["dsm"]["episodes_per_year"] for r in two], color=C.BLUE, marker="o",
           label="DSM length (manic ≥ 7 d, depressed ≥ 14 d)")
    det = d["deterministic_2y"]
    a.plot(S, [r["episodes_per_year"] for r in det], color=C.MUTED, ls="--", label="no life events (σ_ξ = 0)")
    a.set(xlabel="constant stress S", ylabel="episodes per year")
    a.legend(loc="lower left", fontsize=7.5)
    C.panel(a, "c", "Episode frequency")

    a = ax[1, 0]
    band(a)
    for key, col, lab in (("manic_len", C.ORANGE, "manic"), ("depressed_len", C.VIOLET, "depressive")):
        a.semilogy(S, [r[key] if r[key] else np.nan for r in two], color=col, marker="o", label=f"{lab}, 2 years")
        a.semilogy(S, [r[key] if r[key] else np.nan for r in ten], color=col, ls=":", lw=1.2,
                   label=f"{lab}, 10 years")
    a.set(xlabel="constant stress S", ylabel="mean episode length (days)")
    a.legend(loc="upper left", fontsize=7.5)
    C.panel(a, "d", "Episode length")

    a = ax[1, 1]
    band(a)
    a.plot(S, [100 * r["manic_then_dep"] if r["manic_then_dep"] is not None else np.nan for r in two],
           color=C.INK, marker="o", label="2 years")
    a.plot(S, [100 * r["manic_then_dep"] if r["manic_then_dep"] is not None else np.nan for r in ten],
           color=C.INK_2, ls=":", label="10 years")
    a.set(xlabel="constant stress S", ylabel="% of manic episodes followed by depression", ylim=(-2, 102))
    a.legend(loc="lower right")
    C.panel(a, "e", "Mania → depression sequence")

    a = ax[1, 2]
    cmap = {0: C.AQUA, 1: C.ORANGE, 2: C.VIOLET}
    keys = ["-0.4", "0.0", "0.15", "0.4"]
    for i, k in enumerate(keys):
        e = d["examples"][k]
        st, t = np.array(e["state"]), np.array(e["t"])
        edges = np.flatnonzero(np.diff(st)) + 1
        starts, ends = np.r_[0, edges], np.r_[edges, len(st)]
        for a0, b0 in zip(starts, ends):
            a.broken_barh([(t[a0], t[b0 - 1] - t[a0] + 1)], (i - 0.3, 0.6), color=cmap[int(st[a0])], lw=0)
    a.set_yticks(range(len(keys)), [f"S = {k}" for k in keys])
    for code, name in ((0, "euthymic"), (1, "manic"), (2, "depressed")):
        a.scatter([], [], color=cmap[code], marker="s", s=25, label=name)
    a.legend(loc="upper center", bbox_to_anchor=(0.5, -0.16), ncols=3)
    a.set(xlabel="day (seed 4)", ylim=(-0.6, len(keys) - 0.4))
    a.grid(False)
    C.panel(a, "f", "Example two-year courses")
    C.save_fig(fig, "p2_bd_stress")


if __name__ == "__main__":
    main()
