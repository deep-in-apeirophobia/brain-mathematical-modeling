"""Simulation 2: gain sets the depth of the working-memory attractor.

Trial: 200 ms baseline, 50 ms cue (+2 to E), 3 s delay, then a 50 ms "clear" signal
(-1.4 to E) and 200 ms to settle. A trial is correct only if the memory survives the
delay (E > 0.5 just before the clear signal) AND is erased by it (E < 0.2 at the end).
Low gain fails the first test (distractible), high gain fails the second (perseverative).
"""

import numpy as np
import matplotlib.pyplot as plt

import style
from style import ADHD, CONTROL, INK_2, MUTED, SEQ, TREATED
from wc import BISTABLE, sigmoid

SIGMA = 0.055
CUE, CLEAR = 2.0, 1.4
T0, TC, TD, TR, TEND = 200.0, 50.0, 3000.0, 50.0, 200.0
GAINS = np.round(np.arange(0.66, 2.001, 0.02), 3)
N_TRIALS = 500
MARKS = {"ADHD-like (G = 0.75)": (0.75, ADHD),
         "control (G = 1.0)": (1.0, CONTROL),
         "excess gain (G = 1.6)": (1.6, TREATED)}


def run_trials(G, n=N_TRIALS, dt=0.5, seed=0):
    """Vectorised trials; returns E at end of delay, E at end of trial, and the time
    the memory first dropped below 0.35 during the delay (inf if it never did)."""
    p = BISTABLE.with_(G=G)
    rng = np.random.default_rng(seed)
    E = np.zeros(n); I = np.zeros(n)
    t_drop = np.full(n, np.inf)
    qE = SIGMA * np.sqrt(dt / p.tau_E); qI = SIGMA * np.sqrt(dt / p.tau_I)
    t_clear = T0 + TC + TD
    steps = int((t_clear + TR + TEND) / dt)
    E_delay = None

    for k in range(steps):
        t = k * dt
        P = (CUE if T0 <= t < T0 + TC else 0.0) - (CLEAR if t_clear <= t < t_clear + TR else 0.0)
        dE = (-E + sigmoid(p.w_EE * E - p.w_EI * I + P, p.a_E, p.theta_E, G)) / p.tau_E
        dI = (-I + sigmoid(p.w_IE * E - p.w_II * I, p.a_I, p.theta_I, G)) / p.tau_I
        E = E + dt * dE + qE * rng.standard_normal(n)
        I = I + dt * dI + qI * rng.standard_normal(n)
        if T0 + TC + 100 <= t < t_clear:
            dropped = (E < 0.35) & np.isinf(t_drop)
            t_drop[dropped] = t - (T0 + TC)
        if E_delay is None and t >= t_clear - dt:
            E_delay = E.copy()
    return E_delay, E, t_drop


def main():
    rows = []
    survival = {}
    for i, G in enumerate(GAINS):
        Ed, Ef, td = run_trials(G, seed=1000 + i)
        kept = Ed > 0.5
        cleared = Ef < 0.2
        rows.append({"G": float(G), "maintain": float(kept.mean()),
                     "clear_given_kept": float(cleared[kept].mean()) if kept.any() else float("nan"),
                     "correct": float((kept & cleared).mean())})
    for G in [0.72, 0.75, 0.80, 1.0]:
        _, _, td = run_trials(G, n=2000, seed=7)
        grid = np.linspace(0, TD, 61)
        survival[str(G)] = {"t_ms": grid.tolist(),
                            "S": [(td > g).mean() for g in grid]}

    G = np.array([r["G"] for r in rows])
    m = np.array([r["maintain"] for r in rows])
    c = np.array([r["clear_given_kept"] for r in rows])
    acc = np.array([r["correct"] for r in rows])
    best = G[np.argmax(acc)]
    plateau = G[acc >= 0.9]

    fig, axes = plt.subplots(1, 2, figsize=(7.2, 2.6), constrained_layout=True,
                             gridspec_kw={"width_ratios": [1.35, 1]})
    ax = axes[0]
    lo = G[np.argmax(acc >= 0.9)]
    hi = G[len(acc) - 1 - np.argmax(acc[::-1] >= 0.9)]
    ax.axvspan(G[0], lo, color=ADHD, alpha=0.08, lw=0)
    ax.axvspan(hi, G[-1], color=TREATED, alpha=0.08, lw=0)
    ax.plot(G, acc, color=CONTROL, lw=2.0)
    ax.text(0.665, 1.04, "memory lost\nduring delay", color=INK_2, fontsize=7, va="bottom")
    ax.text(1.62, 1.04, "memory not cleared\nwhen asked", color=INK_2, fontsize=7, va="bottom")
    for label, (g, col) in MARKS.items():
        y = np.interp(g, G, acc)
        ax.plot(g, y, "o", ms=7, mfc=col, mec="white", mew=1.2, zorder=5)
    ax.annotate("ADHD-like, G = 0.75", (0.75, np.interp(0.75, G, acc)), (0.84, 0.50),
                fontsize=7, color=INK_2, arrowprops=dict(arrowstyle="-", color=MUTED, lw=0.6))
    ax.annotate("control, G = 1", (1.0, np.interp(1.0, G, acc)), (0.86, 0.72),
                fontsize=7, color=INK_2, arrowprops=dict(arrowstyle="-", color=MUTED, lw=0.6))
    ax.annotate("excess gain, G = 1.6", (1.6, np.interp(1.6, G, acc)), (1.66, 0.36),
                fontsize=7, color=INK_2, arrowprops=dict(arrowstyle="-", color=MUTED, lw=0.6))
    ax.set_xlabel("neural gain G"); ax.set_ylabel("proportion of trials")
    ax.set_ylim(-0.02, 1.22)
    ax.set_ylabel("proportion of correct trials")
    ax.set_title("(a) Inverted U in gain", loc="left")

    ax = axes[1]
    for (g, d), col in zip(survival.items(), [SEQ[0], ADHD, SEQ[2], CONTROL]):
        ax.plot(np.array(d["t_ms"]) / 1000, d["S"], color=col,
                lw=2.0 if g in ("0.75", "1.0") else 1.2)
        if g != "0.8":
            ax.text(3.05, d["S"][-1], "G = 0.8, 1.0" if g == "1.0" else f"G = {g}",
                    color=INK_2, fontsize=7, va="center")
    ax.set_xlim(0, 3.75)
    ax.set_xlabel("time since cue (s)"); ax.set_ylabel("P(memory still active)")
    ax.set_ylim(-0.02, 1.05)
    ax.set_title("(b) Lapses accumulate at low gain", loc="left")

    style.save(fig, "sim2_working_memory")
    out = {"rows": rows, "survival": survival, "best_G": float(best),
           "plateau_G": [float(plateau.min()), float(plateau.max())] if len(plateau) else None,
           "at": {k: {"maintain": float(np.interp(g, G, m)),
                      "clear": float(np.interp(g, G, c)),
                      "correct": float(np.interp(g, G, acc))} for k, (g, _) in MARKS.items()},
           "settings": {"sigma": SIGMA, "cue": CUE, "clear": CLEAR, "delay_ms": TD,
                        "n_trials": N_TRIALS}}
    style.save_results("sim2_working_memory", out)
    print(out["best_G"], out["plateau_G"], out["at"])


if __name__ == "__main__":
    main()
