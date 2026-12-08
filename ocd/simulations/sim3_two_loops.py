"""Simulation 3: Model 1b. A value loop and a switching loop coupled at cortex."""

import numpy as np

import cstc
import style

CASES = [("Healthy-like", 1.0, 0.8), ("Strong reward loop", 1.3, 0.8), ("Weak switch", 1.0, 0.2),
         ("Both changes", 1.3, 0.2)]
CUE = (10.0, 12.0, cstc.CUE)
LOCK_AT = 28.0               # minutes after the cue ended
STRONG_CUES = np.arange(0.1, 1.51, 0.1)


def after_cue(p, strength=cstc.CUE, people=1):
    """Value and switching activity LOCK_AT minutes after a 2-minute cue, for a batch of settings."""
    x = np.tile(cstc.settle_two(dict(cstc.TWO_HEALTHY, beta_V=1.0, w_SV=0.8))[:, None], (1, people))
    dt = 0.02
    for k in range(int(round((CUE[1] + LOCK_AT) / dt))):
        u = strength if CUE[0] <= k * dt < CUE[1] else 0.0
        x = np.clip(x + dt * cstc.rhs_two(x, p, u), 0.0, 1.0)
    return x[0], x[4]


def is_locked(beta_V, w_SV, strength):
    p = dict(cstc.TWO_HEALTHY, beta_V=beta_V, w_SV=w_SV)
    return bool(after_cue(p, strength)[0][0] > 0.3)


def second_state(p, starts=4000, seed=5):
    """The stable state with the largest V, found from random starting points."""
    rng = np.random.default_rng(seed)
    x = rng.random((8, starts))
    for _ in range(int(round(300 / 0.02))):
        x = np.clip(x + 0.02 * cstc.rhs_two(x, p, 0.0), 0.0, 1.0)
    k = int(np.argmax(x[0]))
    return float(x[0, k]), float(x[4, k]), float(np.mean(x[0] > 0.3))


def main():
    rows = []
    fig = style.plt.figure(figsize=(7.4, 3.2), layout="constrained")
    grid = fig.add_gridspec(2, 3, width_ratios=[1, 1, 1.25])
    letters = "abcd"
    for j, (name, beta, w_sv) in enumerate(CASES):
        p = dict(cstc.TWO_HEALTHY, beta_V=beta, w_SV=w_sv)
        ritual = [(40.0, 43.0, cstc.RITUAL)] if j == 3 else []
        t, xs, _ = cstc.simulate_two(p, [CUE] + ritual, 60.0)
        ended = t < 40
        V, S = xs[0], xs[4]
        rest_v = V[0]
        recovered = t[(t > 12) & (V < rest_v * 1.05 + 0.005)]
        strongest = [s for s in STRONG_CUES if is_locked(beta, w_sv, s)]
        rows.append({"name": name, "beta": beta, "w_SV": w_sv, "peak_V": float(V[ended].max()),
                     "peak_S": float(S[ended].max()), "end_V": float(V[ended][-1]),
                     "end_S": float(S[ended][-1]),
                     "recovery": float(recovered[0] - 12) if recovered.size and recovered[0] < 39 else None,
                     "cues_that_lock": len(strongest)})
        ax = fig.add_subplot(grid[j // 2, j % 2])
        ax.axvspan(10, 12, color=style.BAND, lw=0, zorder=0)
        if ritual:
            ax.axvspan(40, 43, color=style.RITUAL, lw=0, zorder=0)
        ax.plot(t, V, color=style.HEALTHY, label="$V$ value")
        ax.plot(t, S, color=style.OCD, label="$S$ switch")
        ax.set(ylim=(-0.03, 1.03), xlim=(0, 60))
        if j >= 2:
            ax.set_xlabel("Time (min)")
        if j % 2 == 0:
            ax.set_ylabel("Activity")
        ax.set_title(f"({letters[j]}) {name}", loc="left", fontsize=8, color=style.INK)
        if j == 0:
            ax.legend(loc="center right", handlelength=1.1)

    ocd = cstc.TWO_OCD
    weak = cstc.bisect(lambda s: is_locked(1.3, 0.2, s), 0.05, 1.5)
    second = second_state(dict(cstc.TWO_HEALTHY, beta_V=1.3, w_SV=0.8))

    betas = np.linspace(1.0, 1.6, 61)
    switches = np.linspace(0.0, 1.0, 51)
    bb, ww = np.meshgrid(betas, switches)
    p = dict(cstc.TWO_HEALTHY, beta_V=bb.ravel(), w_SV=ww.ravel())
    V_map = after_cue(p, people=bb.size)[0].reshape(bb.shape)
    locked = V_map > 0.3
    edge = {}
    for target in (0.0, 0.2, 0.4, 0.6, 0.8):
        row = int(np.argmin(np.abs(switches - target)))
        hits = np.nonzero(locked[row])[0]
        edge[f"{target:.1f}"] = float(betas[hits[0]]) if hits.size else None

    style.save_results("sim3_two_loops", {
        "cases": rows, "weakest_cue": weak, "locked_share": float(np.mean(locked)),
        "full_share": float(np.mean(V_map > 0.62)), "edge_beta": edge,
        "strong_only_second_V": second[0], "strong_only_second_S": second[1],
        "strong_only_second_basin": second[2], "ocd_w_SV": ocd["w_SV"],
    })

    ax = fig.add_subplot(grid[:, 2])
    mesh = ax.pcolormesh(betas, switches, V_map, cmap=style.matplotlib.colors.LinearSegmentedColormap.from_list(
        "seq", style.SEQ), vmin=0, vmax=0.9, shading="auto", rasterized=True)
    ax.grid(False)
    for name, beta, w_sv in CASES:
        ax.plot(beta, w_sv, "o", mfc="white", mec=style.INK, ms=4.5, mew=0.8)
    ax.set(xlabel=r"Reward-loop gain $\beta_V$", ylabel=r"Switch strength $w_{SV}$")
    bar = fig.colorbar(mesh, ax=ax, fraction=0.05, pad=0.03)
    bar.set_label("$V$ 28 min after the cue", fontsize=7)
    bar.ax.tick_params(labelsize=6.5)
    style.panel_label(ax, "e")
    style.save(fig, "sim3_two_loops")


if __name__ == "__main__":
    main()
