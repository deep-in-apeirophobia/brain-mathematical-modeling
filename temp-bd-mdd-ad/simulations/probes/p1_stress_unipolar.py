"""P1: unipolar depression from stress in Model B with healthy parameters (g = 0.5).

(a) dose x duration: a stress step of amplitude S on the sgACC input for D days, then stress 0 for >= 400 days;
    share of seeds in which s crosses 0.5 (depressed).
(b) persistence after the stress ends: days from stress offset until s < 0.5.
(c) mania: any day with m > 0.35 while s <= 0.5, and the largest m after offset.
(d) stationary statistics at constant stress, started from the euthymic and from the depressed state, and the
    fixed points of the deterministic slow layer as a function of stress.
"""

import time

import numpy as np

import _common as C

mb = C.mb
P = mb.HEALTHY
SEEDS = list(range(16))
S_GRID = np.round(np.arange(0.4, 3.001, 0.1), 2)
D_GRID = np.array([7, 14, 21, 30, 45, 60, 90, 120, 180])
FOLLOW = 400.0          # days simulated after the latest stress offset
RECORD = 0.25           # output sampling, days
CONST_S = np.round(np.arange(0.0, 2.001, 0.1), 2)
CONST_YEARS = 4
DEP_START = (-0.035, -0.07, 0.95)   # near the depressed fixed point


def step_runs(land):
    cond = [(S, D) for S in np.r_[0.0, S_GRID] for D in D_GRID]   # S = 0: no-stress control, same seeds
    S_run = np.repeat([c[0] for c in cond], len(SEEDS))
    D_run = np.repeat([c[1] for c in cond], len(SEEDS))
    seeds = [1000 + k for _ in cond for k in SEEDS]
    days = float(D_GRID.max() + FOLLOW)
    stress = lambda t: np.where((t >= 0) & (t < D_run), S_run, 0.0)  # noqa: E731
    c = C.simulate_batch(P, land, days, seeds, stress=stress, record=RECORD)
    t, m, s = c["t"], c["m"], c["s"]
    dep = s > 0.5
    manic = (s <= 0.5) & (m > 0.35)
    rows = []
    for j, (S, D) in enumerate(cond):
        cols = slice(j * len(SEEDS), (j + 1) * len(SEEDS))
        d, mn, mm, ss = dep[:, cols], manic[:, cols], m[:, cols], s[:, cols]
        on = d.any(axis=0)
        during = d[t <= D].any(axis=0)
        at_off = d[np.searchsorted(t, D) - 1]
        after = t > D
        # days from offset until s < 0.5, for runs depressed at offset (inf if never within the follow-up)
        lag = []
        for b in np.flatnonzero(at_off):
            below = np.flatnonzero(~d[after, b])
            lag.append(float(t[after][below[0]] - D) if len(below) else np.inf)
        # onset delay: first day with s > 0.5
        onset = [float(t[np.argmax(d[:, b])]) for b in np.flatnonzero(on)]
        # depression again after it first ended (a second episode in the follow-up)
        relapse = 0
        for b in np.flatnonzero(on):
            x = d[:, b].astype(int)
            relapse += int(np.sum(np.diff(x) == 1) + x[0] > 1)
        dep_days_after = d[after].sum(axis=0) * RECORD
        # new depressive onsets after the first post-offset recovery
        relapse_after = 0
        for b in range(d.shape[1]):
            x = d[after, b].astype(int)
            relapse_after += int(np.sum(np.diff(x) == 1) > 0)
        ctrl = slice(list(D_GRID).index(D) * len(SEEDS), (list(D_GRID).index(D) + 1) * len(SEEDS))
        m_ctrl = m[:, ctrl]
        win = (t > D) & (t <= D + 120)
        rebound = mm[win].max(axis=0) - m_ctrl[win].max(axis=0)
        manic_extra = (mn.sum(axis=0) - manic[:, ctrl].sum(axis=0)) * RECORD
        rows.append({
            "S": float(S), "D": int(D), "p_switch": float(on.mean()), "p_switch_during": float(during.mean()),
            "p_depressed_at_offset": float(at_off.mean()),
            "onset_day_median": float(np.median(onset)) if onset else None,
            "lag_after_offset": lag,
            "lag_median": float(np.median(lag)) if lag else None,
            "lag_max": float(np.max(lag)) if lag else None,
            "p_still_depressed_end": float(d[-1].mean()),
            "p_relapse": relapse / len(SEEDS),
            "p_relapse_after_offset": relapse_after / len(SEEDS),
            "m_rebound_vs_control_max": float(rebound.max()),
            "m_peak_120d_after_offset_mean": float(mm[win].max(axis=0).mean()),
            "manic_days_vs_control_max": float(manic_extra.max()),
            "manic_days_vs_control_min": float(manic_extra.min()),
            "dep_days_after_offset_mean": float(dep_days_after.mean()),
            "p_manic_any": float(mn.any(axis=0).mean()),
            "manic_days_mean": float(mn.sum(axis=0).mean() * RECORD),
            "m_max_after_offset": float(mm[after].max()),
            "m_min": float(mm.min()),
            "s_max": float(ss.max()),
        })
    # three example courses for the figure (D = 60 d, three doses, first seed)
    examples = {}
    for S in (1.2, 1.6, 2.4):
        j = cond.index((float(S), 60))
        b = j * len(SEEDS)
        examples[str(S)] = {"t": t[::4], "m": m[::4, b], "s": s[::4, b], "a": c["a"][::4, b]}
    return rows, examples


def constant_runs(land):
    out = {}
    for start, x0 in (("euthymic", (0.0, 0.0, 0.0)), ("depressed", DEP_START)):
        S_run = np.repeat(CONST_S, len(SEEDS))
        seeds = [2000 + k for _ in CONST_S for k in SEEDS]
        c = C.simulate_batch(P, land, 365.0 * CONST_YEARS, seeds, stress=S_run, x0=x0, burn=0.0, record=RECORD)
        rows = []
        for j, S in enumerate(CONST_S):
            cols = list(range(j * len(SEEDS), (j + 1) * len(SEEDS)))
            st = C.pooled_stats(c, cols=cols)
            st["S"] = float(S)
            # share of runs that change state at least once
            sj = c["s"][:, cols] > 0.5
            st["p_any_switch"] = float(np.mean([np.any(sj[:, k] != sj[0, k]) for k in range(len(cols))]))
            st["mean_m"] = float(c["m"][:, cols].mean())
            st["max_m"] = float(c["m"][:, cols].max())
            rows.append(st)
        out[start] = rows
    return out


def bifurcation(land):
    curve = C.fixed_point_curve(P, land)
    stab = []
    for s, m, st in curve:
        ev = np.linalg.eigvals(C.jacobian(P, land, np.array([m, P.k_a * m, s]), st))
        stab.append(bool(ev.real.max() < 0))
    d = np.diff(curve[:, 2])
    folds = (np.flatnonzero(np.sign(d[:-1]) != np.sign(d[1:])) + 1).tolist()
    return {"s": curve[:, 0], "m": curve[:, 1], "stress": curve[:, 2], "stable": stab,
            "folds": [{"s": float(curve[i, 0]), "m": float(curve[i, 1]), "stress": float(curve[i, 2])} for i in folds]}


def main():
    t0 = time.time()
    land = mb.Landscape(P)
    rows, examples = step_runs(land)
    print(f"step runs {time.time() - t0:.0f} s")
    const = constant_runs(land)
    print(f"constant runs {time.time() - t0:.0f} s")
    bif = bifurcation(land)
    control = [r for r in rows if r["S"] == 0.0]
    rows = [r for r in rows if r["S"] > 0.0]
    lags = [l for r in rows for l in r["lag_after_offset"]]
    data = {
        "settings": {"params": "HEALTHY (g = 0.5)", "seeds": len(SEEDS), "S": S_GRID, "D": D_GRID,
                     "follow_up_days": FOLLOW, "dt": 0.05, "record_days": RECORD, "burn_days": 60,
                     "const_years": CONST_YEARS, "depressed_start": DEP_START,
                     "depressed": "s > 0.5", "manic": "s <= 0.5 and m > 0.35"},
        "steps": rows, "control": control, "examples": examples, "constant": const, "bifurcation": bif,
        "summary": {
            "lag_median_all": float(np.median(lags)), "lag_max_all": float(np.max(lags)),
            "lag_p90_all": float(np.percentile(lags, 90)),
            "n_depressed_at_offset": len(lags),
            "any_still_depressed_end": max(r["p_still_depressed_end"] for r in rows),
            "any_relapse": max(r["p_relapse"] for r in rows),
            "any_mania": max(r["p_manic_any"] for r in rows),
            "control_mania": max(r["p_manic_any"] for r in control),
            "manic_days_vs_control_max": max(r["manic_days_vs_control_max"] for r in rows),
            "manic_days_vs_control_min": min(r["manic_days_vs_control_min"] for r in rows),
            "m_rebound_vs_control_max": max(r["m_rebound_vs_control_max"] for r in rows),
            "any_relapse_after_offset": max(r["p_relapse_after_offset"] for r in rows),
            "m_max_after_offset": max(r["m_max_after_offset"] for r in rows),
            "min_S_switch_by_D": {int(D): next((r["S"] for r in rows if r["D"] == D and r["p_switch"] >= 0.5), None)
                                  for D in D_GRID},
            "min_S_any_switch_by_D": {int(D): next((r["S"] for r in rows if r["D"] == D and r["p_switch"] > 0), None)
                                      for D in D_GRID},
        },
    }
    C.save_json("p1_stress_unipolar", data)
    figure(C.load_json("p1_stress_unipolar"))
    print(f"done {time.time() - t0:.0f} s")


def figure(d):
    plt = C.plt
    fig, ax = plt.subplots(2, 3, figsize=(12.5, 7.4), layout="constrained")
    S, D = np.array(d["settings"]["S"]), np.array(d["settings"]["D"])
    rows = {(r["S"], r["D"]): r for r in d["steps"]}

    def grid(key, fill=np.nan):
        z = np.full((len(S), len(D)), np.nan)
        for i, s in enumerate(S):
            for j, dd in enumerate(D):
                v = rows[(float(s), int(dd))][key]
                z[i, j] = fill if v is None else v
        return z

    a = ax[0, 0]
    z = grid("p_switch")
    im = a.pcolormesh(np.arange(len(D) + 1), np.r_[S - 0.05, S[-1] + 0.05], z, cmap="Purples", vmin=0, vmax=1,
                      edgecolors="white", linewidth=0.3)
    a.set_xticks(np.arange(len(D)) + 0.5, D)
    a.set(xlabel="stress duration D (days)", ylabel="stress amplitude S (input to sgACC)")
    a.grid(False)
    fig.colorbar(im, ax=a, label="share of seeds depressed (s > 0.5)", shrink=0.9)
    bif_lo = [f["stress"] for f in d["bifurcation"]["folds"]]
    for v, txt in zip(sorted(bif_lo), ("depressed state appears", "euthymic state vanishes")):
        a.axhline(v, color=C.INK_2, lw=0.9, ls="--")
        a.text(0.15, v + 0.03, f"{txt} (S = {v:.2f})", ha="left", va="bottom", fontsize=7.5, color=C.INK,
               bbox=dict(facecolor="white", edgecolor="none", alpha=0.85, pad=1.0))
    C.panel(a, "a", "Does a stress step cause depression?")

    a = ax[0, 1]
    z = grid("lag_median")
    n_off = np.array([[len(rows[(float(s), int(dd))]["lag_after_offset"]) for dd in D] for s in S])
    z[n_off < 4] = np.nan   # medians of fewer than 4 runs are not shown
    im = a.pcolormesh(np.arange(len(D) + 1), np.r_[S - 0.05, S[-1] + 0.05], z, cmap="Greys", vmin=0,
                      edgecolors="white", linewidth=0.3)
    a.set_xticks(np.arange(len(D)) + 0.5, D)
    a.set(xlabel="stress duration D (days)", ylabel="stress amplitude S")
    a.grid(False)
    fig.colorbar(im, ax=a, label="median days s stays > 0.5 after stress ends", shrink=0.9)
    a.text(0.02, 0.02, "blank: < 4 of 16 runs depressed at offset", transform=a.transAxes, fontsize=7.5,
           color=C.INK_2)
    C.panel(a, "b", "How long depression outlasts the stress")

    a = ax[0, 2]
    for S0, col in zip(("1.2", "1.6", "2.4"), (C.AQUA, C.VIOLET, C.INK)):
        e = d["examples"][S0]
        a.plot(e["t"], e["s"], color=col, lw=1.4, label=f"S = {S0}")
    a.axvspan(0, 60, color=C.STATE_BAND["stress"], lw=0, zorder=0)
    a.axhline(0.5, color=C.MUTED, lw=0.8, ls=":")
    a.text(30, 1.02, "stress on", ha="center", va="bottom", fontsize=7.5, color=C.INK_2)
    a.set(xlim=(-10, 200), ylim=(0, 1.08), xlabel="day", ylabel="sgACC excitability s")
    a.legend(loc="center right", title="60-day stress step", title_fontsize=7.5)
    C.panel(a, "c", "Example courses (seed 1000)")

    a = ax[1, 0]
    b = d["bifurcation"]
    st, s_, stable = np.array(b["stress"]), np.array(b["s"]), np.array(b["stable"])
    for flag, ls, lab in ((True, "-", "stable"), (False, "--", "unstable")):
        y = np.where(stable == flag, s_, np.nan)
        a.plot(st, y, color=C.INK, ls=ls, lw=1.6, label=f"{lab} fixed point")
    a.axhline(0.5, color=C.MUTED, lw=0.8, ls=":")
    a.set(xlim=(-0.2, 2.2), ylim=(0, 1), xlabel="constant stress S", ylabel="sgACC excitability s at fixed point")
    a.legend(loc="upper left")
    C.panel(a, "d", "Fixed points of the healthy slow layer")

    a = ax[1, 1]
    for start, col in (("euthymic", C.AQUA), ("depressed", C.VIOLET)):
        r = d["constant"][start]
        a.plot([x["S"] for x in r], [100 * x["depressed"] for x in r], color=col, marker="o",
               label=f"started {start}")
    a.set(xlabel="constant stress S", ylabel="% of days depressed (4 years, 16 seeds)", ylim=(-3, 103))
    a.legend(loc="upper left")
    C.panel(a, "e", "Constant stress: hysteresis band")

    a = ax[1, 2]
    allrows = d["control"] + d["steps"]
    for dd, col in ((14, C.AQUA), (60, C.VIOLET), (180, C.INK)):
        r = sorted((x for x in allrows if x["D"] == dd), key=lambda x: x["S"])
        a.plot([x["S"] for x in r], [x["m_peak_120d_after_offset_mean"] for x in r], marker="o", color=col,
               label=f"D = {dd} d")
    a.axhline(0.35, color=C.ORANGE, lw=1.0, ls="--")
    a.text(0.0, 0.355, "mania threshold m = 0.35", color=C.INK_2, fontsize=7.5, va="bottom")
    a.set(xlabel="stress amplitude S (S = 0: same seeds, no stress)",
          ylabel="peak reward drive m, 120 d after offset\n(mean of 16 seeds)", ylim=(0, 0.4))
    a.legend(loc="lower left")
    C.panel(a, "f", "Mania check: peak m after stress ends")
    C.save_fig(fig, "p1_stress_unipolar")


if __name__ == "__main__":
    main()
