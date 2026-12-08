"""Simulation 6: chronic stress and the slow layer.

Two slow variables move the fast circuit over days. Threat sensitisation x scales the five limbic changes
and grows while the day's BNST load L exceeds a threshold L0; regulatory loss y scales the vmPFC and
hippocampal changes and grows on stress days:

    dx/dt = k_x [L(x, y, a) - L0]_+ - x / tau_x,     dy/dt = k_y S(t) - y / tau_y,     x, y in [0, 1].

L(x, y, a) is the mean BNST activity during and after a 20 s threat of strength a, read from the table
written by sim6_table.py. Every day has one threat: an everyday hassle (a uniform between 0.3 and 0.5) or,
on stress days (S = 1), the stressor (a = s).
"""

import numpy as np
from scipy.interpolate import RegularGridInterpolator

import style

TABLE = style.RES_DIR / "sim6_table.npz"
L0 = 0.15            # BNST load above which sensitisation grows
K_X = 1.25           # growth rate of x per unit of excess load (per day)
TAU_X = 90.0         # decay time of x (days)
K_Y = 0.1            # growth of y per stress day
TAU_Y = 21.0         # recovery time of y (days), from prefrontal dendritic recovery in rats
JITTER = 0.25        # SD of log k_x across virtual subjects
DT = 0.25            # days
FOLLOW = 84          # days of follow-up after the stress ends
SUBJECTS = 200
DURATIONS = [0, 3, 7, 14, 21, 28, 42, 56, 84]
STRENGTHS = [0.6, 0.8, 1.0]
X_ANX = 0.7          # x above this counts as the anxiety-prone circuit (see the persistence table)


class Landscape:
    def __init__(self):
        z = np.load(TABLE)
        self.xs, self.ys, self.amps = z["xs"], z["ys"], z["amps"]
        # light smoothing along x removes trial noise of the table (30 trials per cell)
        L = z["load"]
        self.load = L.copy()
        self.load[1:-1] = (L[:-2] + 2 * L[1:-1] + L[2:]) / 4
        self.persist = z["persist"]

    def _interp(self, T, x, y, a):
        """Trilinear interpolation of table T at arrays x, y, a."""
        f = RegularGridInterpolator((self.xs, self.ys, self.amps), T)
        pts = np.stack(np.broadcast_arrays(np.atleast_1d(x), np.atleast_1d(y), np.atleast_1d(a)), axis=-1)
        pts[:, 2] = np.clip(pts[:, 2], self.amps[0], self.amps[-1])
        return f(pts)

    def L(self, x, y, a):
        return self._interp(self.load, x, y, a)

    def P(self, x, y, a):
        return self._interp(self.persist, x, y, a)


def run(land, days, stress_days, s, seed, n=SUBJECTS, k_y=K_Y):
    """Integrate n virtual subjects. Returns daily x, y, load and persistence after that day's threat."""
    rng = np.random.default_rng(seed)
    kx = K_X * np.exp(JITTER * rng.standard_normal(n))
    x, y = np.zeros(n), np.zeros(n)
    steps = int(round(1 / DT))
    rec = {k: np.zeros((days, n)) for k in ("x", "y", "load", "persist")}
    for d in range(days):
        stressed = d < stress_days
        a = np.full(n, s) if stressed else rng.uniform(0.3, 0.5, n)
        L = land.L(x, y, a)
        for _ in range(steps):
            x = np.clip(x + DT * (kx * np.maximum(L - L0, 0) - x / TAU_X), 0, 1)
            y = np.clip(y + DT * (k_y * stressed - y / TAU_Y), 0, 1)
        rec["x"][d], rec["y"][d], rec["load"][d] = x, y, L
        rec["persist"][d] = land.P(x, y, a)
    return rec


def main():
    land = Landscape()
    out = {"params": dict(L0=L0, k_x=K_X, tau_x=TAU_X, k_y=K_Y, tau_y=TAU_Y, jitter=JITTER, subjects=SUBJECTS,
                          follow=FOLLOW, x_anx=X_ANX)}
    # duration x strength map: share anxiety-prone 12 weeks after the stress ends
    grid = []
    for s in STRENGTHS:
        row = []
        for D in DURATIONS:
            r = run(land, D + FOLLOW, D, s, seed=10)
            row.append(float((r["x"][-1] >= X_ANX).mean()))
        grid.append(row)
        print(f"s = {s} done", flush=True)
    no_y = [float((run(land, D + FOLLOW, D, 0.8, seed=10, k_y=0.0)["x"][-1] >= X_ANX).mean()) for D in DURATIONS]
    out["grid"] = dict(durations=DURATIONS, strengths=STRENGTHS, share=grid, share_no_y=no_y)

    # example courses at the standard stressor strength
    courses = {}
    for D in (14, 56):
        r = run(land, 365, D, 0.8, seed=11)
        anx = r["x"][-1] >= X_ANX
        courses[str(D)] = dict(
            x_mean=r["x"].mean(axis=1).tolist(), y_mean=r["y"].mean(axis=1).tolist(),
            x_anx=r["x"][:, anx].mean(axis=1).tolist() if anx.any() else None,
            x_rec=r["x"][:, ~anx].mean(axis=1).tolist() if (~anx).any() else None,
            persist_anx=r["persist"][:, anx].mean(axis=1).tolist() if anx.any() else None,
            persist_rest=r["persist"][:, ~anx].mean(axis=1).tolist() if (~anx).any() else None,
            share_end=float(anx.mean()),
            persist_late_anx=float(r["persist"][-100:, anx].mean()) if anx.any() else None,
            persist_late_rest=float(r["persist"][-100:, ~anx].mean()) if (~anx).any() else None,
            load_late_anx=float(r["load"][-100:, anx].mean()) if anx.any() else None,
            y_end_stress=float(r["y"][D - 1].mean()), y_8wk=float(r["y"][D + 55].mean()),
            x_end_stress=float(r["x"][D - 1].mean()), x_end=float(r["x"][-1].mean()))
    out["courses"] = courses

    # everyday hassles alone for two years
    r = run(land, 730, 0, 0.0, seed=12)
    out["hassles"] = dict(share=float((r["x"][-1] >= X_ANX).mean()), x_max=float(r["x"].max()))

    # how long it takes: first day x crosses X_ANX under continuous stress of each strength
    onset = {}
    for s in STRENGTHS:
        r = run(land, 120, 120, s, seed=13)
        crossed = r["x"] >= X_ANX
        days = np.where(crossed.any(axis=0), np.argmax(crossed, axis=0) + 1, np.nan)
        onset[str(s)] = dict(median=float(np.nanmedian(days)) if np.isfinite(days).any() else None,
                             share=float(np.isfinite(days).mean()))
    out["onset"] = onset
    style.save_results("sim6_stress", out)
    figure(out, land)


def figure(out, land):
    plt = style.plt
    fig, axes = plt.subplots(2, 2, figsize=(7.4, 5.6), layout="constrained")
    (a, b), (c, d) = axes

    xs = np.linspace(0, 1, 41)
    for yv, col, lab in ((0.0, style.HEALTHY, "y = 0"), (1.0, style.ANX, "y = 1")):
        a.plot(xs, land.L(xs, np.full_like(xs, yv), np.full_like(xs, 0.4)), color=col, label=f"Hassle, {lab}")
        a.plot(xs, land.L(xs, np.full_like(xs, yv), np.full_like(xs, 0.8)), color=col, ls="--",
               label=f"Stressor, {lab}")
    a.axhline(L0, color=style.MUTED, lw=0.8, ls=":")
    a.text(0.02, L0 + 0.005, "L0", color=style.MUTED, fontsize=7)
    a.set(xlabel="Threat sensitisation x", ylabel="Daily BNST load L")
    a.legend(fontsize=6.5)
    style.panel_label(a, "a", "Load read from the fast circuit")

    g = out["grid"]
    for s, row, col in zip(g["strengths"], g["share"], (style.AQUA, style.ANX, style.RED)):
        b.plot(g["durations"], np.array(row) * 100, marker="o", ms=3, color=col, label=f"Stressor a = {s}")
    b.plot(g["durations"], np.array(g["share_no_y"]) * 100, marker="s", ms=3, color=style.INK_2, ls="--",
           label="a = 0.8, no regulatory loss")
    b.set(xlabel="Stress duration (days)", ylabel="Anxiety-prone 12 weeks later (%)", ylim=(-3, 103))
    b.legend()
    style.panel_label(b, "b", "Dose and duration")

    for D, ax, letter in (("14", c, "c"), ("56", d, "d")):
        co = out["courses"][D]
        days = np.arange(1, len(co["x_mean"]) + 1)
        ax.axvspan(0, int(D), color=style.BAND, zorder=0)
        share = 100 * co["share_end"]
        if co["x_anx"]:
            ax.plot(days, co["x_anx"], color=style.ANX, label=f"x, anxiety-prone at day 365 ({share:.0f}%)")
        if co["x_rec"]:
            ax.plot(days, co["x_rec"], color=style.ANX, ls="--", label=f"x, recovered ({100 - share:.0f}%)")
        ax.plot(days, co["y_mean"], color=style.HEALTHY, label="Regulatory loss y")
        ax.axhline(X_ANX, color=style.MUTED, lw=0.8, ls=":")
        ax.set(xlabel="Day", ylabel="Slow variable", ylim=(-0.03, 1.03), xlim=(0, 365))
        ax.legend(loc="upper right", fontsize=6.5)
        style.panel_label(ax, letter, f"{D} days of stress (a = 0.8)")
    style.save(fig, "sim6_stress")


if __name__ == "__main__":
    main()
