"""Simulation 1: the latch and the line attractor.

(a) Fixed points of a trigger unit against the integration mode k1 (sharp and soft latch).
(b) Ignition hazard with k1 clamped: the latch turns the deterministic threshold into a soft hazard.
(c) One trial: clicks, k1, k2 and the trigger units.
"""

from dataclasses import replace

import numpy as np
from scipy.optimize import brentq

import common as C
import model7 as M
import style
from style import plt


def fixed_points(k1, beta, theta):
    """Fixed points of gR with gL at rest (gL is pinned near sigma(-beta(k1+theta)-4) for k1 > 0)."""
    gl = M.sig(beta * (-k1 - theta) - 4)
    f = lambda g: M.sig(beta * (k1 - theta) + 8 * g - 6 * gl - 4) - g
    grid = np.linspace(0, 1, 2001)
    v = f(grid)
    roots = [brentq(f, grid[i], grid[i + 1]) for i in np.where(np.sign(v[:-1]) != np.sign(v[1:]))[0]]
    return roots


def ignition_point(beta, theta):
    """k1 at which the low fixed point disappears (saddle-node)."""
    ks = np.linspace(theta - 1, theta + 2, 6001)
    for k in ks:
        if len(fixed_points(k, beta, theta)) == 1 and fixed_points(k, beta, theta)[0] > 0.5:
            return float(k)
    return np.nan


def clamped_hazard(k1_values, p, reps=1500, t_max=3.0, seed=3):
    """Mean first-passage time of either trigger unit past 0.5 with k1 held fixed; hazard = 1 / mean time."""
    rng = np.random.default_rng(seed)
    out = []
    for k1 in k1_values:
        gR = np.zeros(reps)
        gL = np.zeros(reps)
        t_hit = np.full(reps, np.nan)
        ag, gsd = M.DT / p.tau_g, p.sigma_g * np.sqrt(M.DT / p.tau_g)
        for t in range(int(t_max / M.DT)):
            uR = p.beta * (k1 - p.theta) + 8 * gR - 6 * gL - 4
            uL = p.beta * (-k1 - p.theta) + 8 * gL - 6 * gR - 4
            gR = np.clip(gR + ag * (M.sig(uR) - gR) + gsd * rng.standard_normal(reps), 0, 1)
            gL = np.clip(gL + ag * (M.sig(uL) - gL) + gsd * rng.standard_normal(reps), 0, 1)
            new = np.isnan(t_hit) & ((gR > 0.5) | (gL > 0.5))
            t_hit[new] = (t + 1) * M.DT
            if not np.isnan(t_hit).any():
                break
        hit = np.isfinite(t_hit)
        # censored exponential estimate: events / total time at risk
        exposure = np.where(hit, t_hit, t_max).sum()
        out.append(dict(k1=float(k1), hazard=float(hit.sum() / exposure), frac_hit=float(hit.mean()),
                        median_t=float(np.nanmedian(t_hit)) if hit.any() else np.nan))
    return out


def main():
    p = M.Params()
    soft = replace(p, beta=2.5)
    ign_sharp, ign_soft = ignition_point(p.beta, p.theta), ignition_point(soft.beta, soft.theta)

    k1s = np.arange(0.9, 2.01, 0.025)
    hz_sharp = clamped_hazard(k1s, p)
    hz_soft = clamped_hazard(k1s, soft)

    def fit(hz):
        k = np.array([h["k1"] for h in hz])
        lam = np.array([h["hazard"] for h in hz])
        ok = (lam > 0.1) & (lam < 20)
        slope, icpt = np.polyfit(k[ok], np.log(lam[ok]), 1)
        return float(slope), float(icpt), int(ok.sum())

    sl_sharp, ic_sharp, n_sharp = fit(hz_sharp)
    sl_soft, ic_soft, n_soft = fit(hz_soft)
    lam_theta_sharp = float(np.exp(ic_sharp + sl_sharp * p.theta))
    lam_theta_soft = float(np.exp(ic_soft + sl_soft * p.theta))

    # one example trial (right evidence) with latent recording
    ex = None
    for seed in range(40, 80):
        r = M.simulate(np.array([0.5]), p, seed=seed, record="latent", rec_every=1)
        if r["choice"][0] == 1 and 0.35 < r["t_latch"][0] < 0.7 and r["k1"][0].min() > -0.6:
            ex = r
            break

    # noise budget of k1 per second of stimulus (gamma = 0): clicks vs network noise
    var_click = p.a ** 2 * p.total_rate * (1 + p.sigma_s ** 2)
    var_net = p.sigma ** 2 / (p.tau * p.N)

    fig, ax = plt.subplots(1, 3, figsize=(10.5, 3.1), gridspec_kw=dict(width_ratios=[1, 1, 1.35]))
    a = ax[0]
    kk = np.linspace(0.3, 2.2, 400)
    for beta, col, lab in [(p.beta, style.INK, f"β = {p.beta:g}"), (soft.beta, style.AMBER, f"β = {soft.beta:g}")]:
        st, un = [], []
        for k in kk:
            fp = fixed_points(k, beta, p.theta)
            for i, g in enumerate(fp):
                (un if (len(fp) == 3 and i == 1) else st).append((k, g))
        st, un = np.array(st), np.array(un)
        a.plot(st[:, 0], st[:, 1], ".", ms=1.2, color=col, label=lab)
        if len(un):
            a.plot(un[:, 0], un[:, 1], ".", ms=0.6, color=col, alpha=0.4)
    a.axvline(p.theta, color=style.MUTED, lw=0.8, ls=":")
    a.set_xlabel("integration mode κ₁ (clamped)")
    a.set_ylabel("trigger unit g_R at fixed point")
    a.legend(loc="center left", markerscale=6)
    style.panel_label(a, "a", "Latch fixed points")

    a = ax[1]
    for hz, col, lab, sl, ic in [(hz_sharp, style.INK, f"β = {p.beta:g}", sl_sharp, ic_sharp),
                                  (hz_soft, style.AMBER, f"β = {soft.beta:g}", sl_soft, ic_soft)]:
        k = np.array([h["k1"] for h in hz])
        lam = np.array([h["hazard"] for h in hz])
        m = lam > 0
        a.semilogy(k[m], lam[m], "o", color=col, ms=3.5, label=lab)
        a.semilogy(kk, np.exp(ic + sl * kk), "-", color=col, lw=0.8, alpha=0.6)
    a.axvline(p.theta, color=style.MUTED, lw=0.8, ls=":")
    a.set_ylim(0.002, 200)
    a.set_xlim(0.85, 2.05)
    a.set_xlabel("integration mode κ₁ (clamped)")
    a.set_ylabel("ignition hazard (1/s)")
    a.legend(loc="lower right")
    style.panel_label(a, "b", "Soft hazard")

    a = ax[2]
    t = np.arange(ex["k1"].shape[1]) * ex["rec_dt"]
    tl = ex["t_latch"][0]
    a.plot(t, ex["k1"][0], color=C.RAMP, label="κ₁ (integration)")
    a.plot(t, ex["k2"][0], color=C.STEP, label="κ₂ (commitment)")
    a.plot(t, ex["gR"][0], color=style.INK, lw=1, label="g_R")
    a.plot(t, ex["gL"][0], color=style.MUTED, lw=1, label="g_L")
    rc = np.where(ex["R"][0] > 0)[0] * M.DT
    lc = np.where(ex["L"][0] > 0)[0] * M.DT
    a.plot(rc, np.full_like(rc, -0.75), "|", color=C.RIGHT, ms=6)
    a.plot(lc, np.full_like(lc, -1.0), "|", color=C.LEFT, ms=6)
    a.text(1.0, -0.75, " R clicks", fontsize=6.5, va="center", ha="left", color=C.RIGHT,
           transform=a.get_yaxis_transform())
    a.text(1.0, -1.0, " L clicks", fontsize=6.5, va="center", ha="left", color=C.LEFT,
           transform=a.get_yaxis_transform())
    a.axvline(tl, color=style.RED, lw=0.8, ls="--")
    a.axhline(p.theta, color=style.MUTED, lw=0.6, ls=":")
    a.set_xlim(0, min(tl + 0.45, t[-1]))
    a.set_ylim(-1.15, 2.9)
    a.set_xlabel("time from stimulus onset (s)")
    a.legend(loc="upper left", ncol=2)
    style.panel_label(a, "c", "One trial")
    fig.tight_layout()
    style.save(fig, "sim1_latch")

    res = dict(ign_sharp=ign_sharp, ign_soft=ign_soft, ign_offset_sharp=ign_sharp - p.theta,
               ign_offset_soft=ign_soft - p.theta, hazard_slope_sharp=sl_sharp, hazard_slope_soft=sl_soft,
               hazard_at_theta_sharp=lam_theta_sharp, hazard_at_theta_soft=lam_theta_soft,
               hazard_sharp=hz_sharp, hazard_soft=hz_soft, n_fit_sharp=n_sharp, n_fit_soft=n_soft,
               var_click=var_click, var_net=var_net, frac_click=var_click / (var_click + var_net),
               example_t_latch=float(tl), example_k1_latch=float(ex["k1_latch"][0]))
    style.save_results("sim1_latch", res)
    print({k: v for k, v in res.items() if not isinstance(v, list)})


if __name__ == "__main__":
    main()
