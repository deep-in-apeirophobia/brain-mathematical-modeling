"""P3: time scales of BD episodes in Model B (g = 1.6, stress 0).

Variants, each with a factor k on slow time constants:
  all   - tau_m, tau_a, tau_s and tau_xi x k (with sigma_xi unchanged this is an exact rescaling of time)
  slow3 - tau_m, tau_a, tau_s x k, life events keep tau_xi = 10 d
  tau_a - only the adaptation time constant tau_a x k
For each (variant, k): 16 noisy runs of 30 years (after a 2-year burn-in) and one run without life events
(sigma_xi = 0); the euthymic fixed point's leading eigenvalue, its linear period 2 pi / Im, and the reward-loop
gain g at which it loses stability (Hopf).
"""

import time

import numpy as np
from scipy.optimize import fsolve

import _common as C

mb = C.mb
P = mb.BD
SEEDS = list(range(16))
KS = [1, 2, 3, 4, 6, 8, 12]
YEARS = 30
BURN = 730.0
X0 = (0.4, 0.0, 0.02)       # start away from the unstable euthymic point so the noise-free run reaches its cycle
VARIANTS = {
    "all": ("tau_m", "tau_a", "tau_s", "tau_xi"),
    "slow3": ("tau_m", "tau_a", "tau_s"),
    "tau_a": ("tau_a",),
}
LABEL = {"all": "A: τm, τa, τs, τξ × k", "slow3": "C: τm, τa, τs × k (τξ = 10 d)", "tau_a": "B: τa × k only"}
DSM = {"min_manic": 7.0, "min_dep": 14.0}


def scaled(names, k):
    return {n: getattr(P, n) * k for n in names}


def euthymic(p, land):
    f = lambda x: mb.slow_rhs(x, p, land)  # noqa: E731
    x = fsolve(f, [0.0, 0.0, 0.02], xtol=1e-12)
    ev = np.linalg.eigvals(C.jacobian(p, land, x, p.stress))
    j = np.argmax(ev.real)
    return x, float(ev.real[j]), float(abs(ev.imag[j]))


def g_crit(p, land):
    gs = np.arange(0.5, 4.001, 0.02)
    lead = np.array([euthymic(mb.with_params(p, g=float(g)), land)[1] for g in gs])
    i = np.flatnonzero(lead > 0)
    if len(i) == 0 or i[0] == 0:
        return None
    i = i[0]
    return float(gs[i - 1] + (gs[i] - gs[i - 1]) * (-lead[i - 1]) / (lead[i] - lead[i - 1]))


def onset_intervals(state, dt, min_len=4.0):
    """Intervals (days) between onsets of manic runs lasting >= min_len days."""
    on = [e[1] for e in mb.episodes(state, dt, 0.0) if e[0] == 1 and e[2] >= min_len]
    return np.diff(on)


def run_variant(name, land):
    names = VARIANTS[name]
    runs = [(k, sd, P.sigma_xi) for k in KS for sd in SEEDS] + [(k, 0, 0.0) for k in KS]
    params = {n: np.array([getattr(P, n) * (k if n in names else 1) for k, _, _ in runs]) for n in
              ("tau_m", "tau_a", "tau_s", "tau_xi")}
    params["sigma_xi"] = np.array([sg for _, _, sg in runs])
    c = C.simulate_batch(P, land, 365.0 * YEARS, [sd for _, sd, _ in runs], burn=BURN, x0=X0, record=0.25,
                         params=params)
    out = []
    for i, k in enumerate(KS):
        cols = list(range(i * len(SEEDS), (i + 1) * len(SEEDS)))
        det_col = len(KS) * len(SEEDS) + i
        st = C.pooled_stats(c, cols=cols)
        st_dsm = C.pooled_stats(c, cols=cols, **DSM)
        det = C.pooled_stats(c, cols=[det_col])
        states = mb.classify(c["m"], c["s"])
        iv = np.concatenate([onset_intervals(states[:, b], c["dt"]) for b in cols])
        iv_det = onset_intervals(states[:, det_col], c["dt"])
        iv_det = iv_det[len(iv_det) // 2:]
        p = mb.with_params(P, **scaled(names, k))
        _, re, im = euthymic(p, land)
        row = {
            "k": k, "noisy": st,
            "dsm": {key: st_dsm[key] for key in ("episodes_per_year", "manic_len", "depressed_len",
                                                 "manic_then_dep", "dep_to_manic_days")},
            "deterministic": det,
            "manic_onset_interval_mean": float(iv.mean()) if len(iv) else None,
            "manic_onset_interval_cv": float(iv.std() / iv.mean()) if len(iv) > 1 else None,
            "det_period": float(iv_det.mean()) if len(iv_det) else None,
            "det_period_cv": float(iv_det.std() / iv_det.mean()) if len(iv_det) > 1 else None,
            "lead_re": re, "lead_im": im, "linear_period": float(2 * np.pi / im) if im > 0 else None,
            "g_crit": g_crit(p, land),
        }
        step = int(round(1.0 / c["dt"]))
        row["example"] = {"t": c["t"][::step], "state": states[::step, cols[0]],
                          "det_state": states[::step, det_col]}
        out.append(row)
        print(f"  {name} k={k}: eps/yr {st['episodes_per_year']:.2f}, manic {st['manic_len']:.0f} d, "
              f"dep {st['depressed_len']:.0f} d, det period {row['det_period']}, lin period {row['linear_period']:.0f}",
              flush=True)
    return out


def realistic(r):
    """Loose target from the brief: <= 2 episodes/yr, manic episodes >= 1 month, depressive >= 2 months."""
    n = r["noisy"]
    return bool(n["episodes_per_year"] <= 2 and n["manic_len"] >= 30 and n["depressed_len"] >= 60)


def main():
    t0 = time.time()
    land = mb.Landscape(P)
    res = {}
    for name in VARIANTS:
        res[name] = run_variant(name, land)
        print(f"{name} done {time.time() - t0:.0f} s", flush=True)
    summary = {name: [{"k": r["k"], "realistic": realistic(r)} for r in rows] for name, rows in res.items()}
    data = {"settings": {"params": "BD (g = 1.6), stress 0", "seeds": len(SEEDS), "years": YEARS,
                         "burn_days": BURN, "x0": X0, "dt": 0.05, "record_days": 0.25, "k": KS,
                         "variants": {k: list(v) for k, v in VARIANTS.items()},
                         "target": "<= 2 episodes/yr, mean manic >= 30 d, mean depressive >= 60 d",
                         "manic_onset_interval": "onsets of manic runs >= 4 d"},
            "results": res, "realistic": summary}
    C.save_json("p3_timescales", data)
    figure(C.load_json("p3_timescales"))
    print(f"done {time.time() - t0:.0f} s")


def figure(d):
    plt = C.plt
    fig, ax = plt.subplots(2, 3, figsize=(12.5, 7.6), layout="constrained")
    col = {"all": C.INK, "slow3": C.BLUE, "tau_a": C.ORANGE}
    res = d["results"]
    k = np.array(d["settings"]["k"])

    a = ax[0, 0]
    for name, rows in res.items():
        a.loglog(k, [r["noisy"]["episodes_per_year"] for r in rows], color=col[name], marker="o", label=LABEL[name])
        a.loglog(k, [r["deterministic"]["episodes_per_year"] or np.nan for r in rows], color=col[name], ls=":",
                 lw=1.2)
    a.plot([], [], color=C.INK_2, ls=":", lw=1.2, label="same, no life events")
    a.axhspan(0.1, 2, color="#e3f3ec", lw=0, zorder=0)
    a.text(1.05, 1.6, "≤ 2 episodes / yr", fontsize=7.5, color=C.INK_2, va="top")
    a.set(xlabel="scale factor k", ylabel="episodes per year", ylim=(0.1, 30))
    a.set_xticks(k, k)
    a.legend(loc="lower left", fontsize=7.5)
    C.panel(a, "a", "Episode frequency")

    for j, (key, title, target) in enumerate((("manic_len", "Mean manic episode length", 30),
                                              ("depressed_len", "Mean depressive episode length", 60))):
        a = ax[0, 1 + j]
        for name, rows in res.items():
            a.loglog(k, [r["noisy"][key] or np.nan for r in rows], color=col[name], marker="o", label=LABEL[name])
        a.axhspan(target, 3000, color="#e3f3ec", lw=0, zorder=0)
        a.text(1.05, target * 1.1, f"≥ {target} d", fontsize=7.5, color=C.INK_2)
        a.set(xlabel="scale factor k", ylabel="days", ylim=(3, 3000))
        a.set_xticks(k, k)
        a.legend(loc="upper left", fontsize=7.5)
        C.panel(a, "bc"[j], title)

    a = ax[1, 0]
    for name, rows in res.items():
        a.loglog(k, [r["det_period"] or np.nan for r in rows], color=col[name], marker="o", label=LABEL[name])
        a.loglog(k, [r["linear_period"] or np.nan for r in rows], color=col[name], ls="--", lw=1.0)
    a.plot([], [], color=C.INK_2, ls="--", lw=1.0, label="linear period 2π/Im λ at euthymic point")
    a.text(0.97, 0.03, "A and C coincide without life events\n(the noise-free systems are identical)",
           transform=a.transAxes, fontsize=7.5, color=C.INK_2, ha="right", va="bottom")
    a.set(xlabel="scale factor k", ylabel="cycle period without life events (days)")
    a.set_xticks(k, k)
    a.legend(loc="upper left", fontsize=7.5)
    C.panel(a, "d", "Oscillation period")

    a = ax[1, 1]
    for name, rows in res.items():
        a.semilogx(k, [100 * r["noisy"]["manic"] for r in rows], color=col[name], marker="o")
        a.semilogx(k, [100 * r["noisy"]["depressed"] for r in rows], color=col[name], marker="s", ls="--")
        a.semilogx(k, [100 * (r["noisy"]["manic_then_dep"] or np.nan) for r in rows], color=col[name], marker="^",
                   ls=":")
    for mk, ls, lab in (("o", "-", "% days manic"), ("s", "--", "% days depressed"),
                        ("^", ":", "% manic episodes → depression")):
        a.plot([], [], color=C.INK_2, marker=mk, ls=ls, label=lab)
    a.set(xlabel="scale factor k", ylabel="%", ylim=(0, 100))
    a.set_xticks(k, k)
    a.legend(loc="upper center", bbox_to_anchor=(0.5, -0.14), ncols=2, fontsize=7.5)
    C.panel(a, "e", "State shares and sequence (colour = variant)")

    a = ax[1, 2]
    for name, rows in res.items():
        a.semilogx(k, [r["manic_onset_interval_cv"] or np.nan for r in rows], color=col[name], marker="o",
                   label=LABEL[name])
    a.set(xlabel="scale factor k", ylabel="CV of intervals between manic onsets", ylim=(0, None))
    a.set_xticks(k, k)
    a.legend(loc="lower left", fontsize=7.5)
    C.panel(a, "f", "Irregularity of cycling (noisy runs)")
    C.save_fig(fig, "p3_timescales")


if __name__ == "__main__":
    main()
