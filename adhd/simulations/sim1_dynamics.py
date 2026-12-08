"""Simulation 1: phase plane of the bistable Wilson–Cowan circuit at two gains, a noisy
cue–delay trial at each gain, and the limit cycle of the oscillatory parameter set."""

import numpy as np
import matplotlib.pyplot as plt

import style
from style import ADHD, CONTROL, INK, INK_2, MUTED
from wc import BISTABLE, OSCILLATORY, fixed_points, nullclines, rhs, simulate

G_CONTROL, G_LOW = 1.0, 0.75


def cue(t):
    return 2.0 if 200 <= t < 250 else 0.0


def main():
    out = {"fixed_points": {}}
    fig, axes = plt.subplots(1, 3, figsize=(7.2, 2.4), constrained_layout=True)

    # (a) nullclines and fixed points
    ax = axes[0]
    E, I = np.meshgrid(np.linspace(0, 1, 18), np.linspace(0, 0.8, 15))
    dE, dI = rhs(E, I, BISTABLE)
    ax.streamplot(E, I, dE, dI, color="#d4d3ce", density=0.7, linewidth=0.5, arrowsize=0.6)
    for G, col, ls in [(G_CONTROL, CONTROL, "-"), (G_LOW, ADHD, "--")]:
        p = BISTABLE.with_(G=G)
        (eE, eI), (iE, iI) = nullclines(p)
        ax.plot(eE, eI, color=col, ls=ls, lw=1.5)
        ax.plot(iE, iI, color=col, ls=ls, lw=1.0, alpha=0.6)
        fps = fixed_points(p)
        out["fixed_points"][str(G)] = [
            {"E": float(z[0]), "I": float(z[1]), "type": k} for z, k in fps]
        for z, k in fps:
            face = col if k == "stable" else "white"
            ax.plot(*z, "o", ms=6, mfc=face, mec=col, mew=1.2, zorder=5)
    ax.text(0.08, 0.36, "dE/dt = 0\n(thick)", color=INK_2, fontsize=7)
    ax.text(0.60, 0.30, "dI/dt = 0\n(thin)", color=INK_2, fontsize=7)
    ax.set_xlim(0, 1); ax.set_ylim(0, 0.8)
    ax.set_xlabel("E (excitatory rate)"); ax.set_ylabel("I (inhibitory rate)")
    ax.set_title("(a) Nullclines and fixed points", loc="left")
    ax.plot([], [], color=CONTROL, label=f"G = {G_CONTROL}")
    ax.plot([], [], color=ADHD, ls="--", label=f"G = {G_LOW}")
    ax.legend(loc="upper left")

    # (b) noisy cue-delay trials
    ax = axes[1]
    for G, col, seed in [(G_CONTROL, CONTROL, 3), (G_LOW, ADHD, 3)]:
        t, Es, _ = simulate(BISTABLE.with_(G=G), T=3200, n=1, P=cue, sigma=0.05,
                            seed=seed, record_every=4)
        ax.plot(t / 1000, Es[:, 0], color=col, lw=1.0, label=f"G = {G}")
    ax.axvspan(0.2, 0.25, color=MUTED, alpha=0.25, lw=0)
    ax.text(0.30, 0.40, "cue", color=INK_2, fontsize=7)
    ax.set_xlabel("time (s)"); ax.set_ylabel("E")
    ax.set_ylim(-0.1, 1.1)
    ax.set_title("(b) One noisy memory trial", loc="left")
    ax.legend(loc="center right")

    # (c) limit cycle of the oscillatory set
    ax = axes[2]
    t, Es, Is = simulate(OSCILLATORY, T=1400, n=1, P=lambda t: 0.8, E0=0.2, I0=0.1,
                         dt=0.1, record_every=10)
    keep = t > 400
    ax.plot(t[keep] - 400, Es[keep, 0], color=CONTROL, label="E")
    ax.plot(t[keep] - 400, Is[keep, 0], color=INK_2, lw=1.0, label="I")
    # oscillation frequency from successive E peaks
    e = Es[keep, 0]; tt = t[keep]
    pk = np.where((e[1:-1] > e[:-2]) & (e[1:-1] > e[2:]))[0] + 1
    freq = 1000.0 / np.mean(np.diff(tt[pk])) if len(pk) > 2 else float("nan")
    out["limit_cycle_freq_hz"] = float(freq)
    ax.set_xlabel("time (ms)"); ax.set_ylabel("rate")
    ax.set_title(f"(c) Limit cycle, {freq:.1f} Hz", loc="left")
    ax.legend(loc="upper right")

    style.save(fig, "sim1_dynamics")
    style.save_results("sim1_dynamics", out)
    print(out)


if __name__ == "__main__":
    main()
