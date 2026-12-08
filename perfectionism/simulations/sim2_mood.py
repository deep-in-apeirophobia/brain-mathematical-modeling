"""Location/scale invariance and the exact fixed-point mood surface."""

import numpy as np
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm
import style
from style import plt, HEALTHY, PERFECTIONIST, EXTRA, INK, INK_2
from model import expectile, success_rate, ratchet


def main():
    rng = np.random.default_rng(205)
    taus = np.array([.5, .6, .7, .8, .9, .95])
    combos = [(0.0, 1.0), (3.0, .5), (-2.0, 2.0)]
    tasks, people, burn, gain = 12000, 128, 3000, .02
    fig, axes = plt.subplots(2, 1, figsize=(5.4, 6.0), constrained_layout=True)
    grid = np.linspace(.5, .97, 201)
    p = success_rate(grid)
    axes[0].plot(grid, p, color=INK, lw=1.4, label="Expectile prediction")
    dots = []
    # Independent noise for each location/scale condition, common noise across tau.
    for (mu, sigma), marker, color, offset in zip(combos, ["o", "s", "^"],
                                                  [HEALTHY, PERFECTIONIST, EXTRA], [-.003, 0, .003]):
        noise = rng.standard_normal((tasks, people))
        values = []
        for tau in taus:
            _, ok = ratchet(noise, tau, gain=gain, mu=mu, sigma=sigma, initial=mu)
            values.append(float(ok[burn:].mean()))
        axes[0].scatter(taus + offset, values, marker=marker, color=color, s=24,
                        label=rf"$\mu={mu:g},\ \sigma={sigma:g}$", zorder=3)
        dots.append({"mu": mu, "sigma": sigma, "tau": taus.tolist(), "simulated_p": values})
    axes[0].set(title="(a) Predicted and simulated success fraction",
                xlabel=r"Standard asymmetry $\tau$", ylabel="Success fraction", ylim=(0, .56))
    axes[0].legend(loc="upper right", fontsize=7)
    lambdas = np.linspace(0, 2.5, 201)
    mood = p[None, :] - lambdas[:, None] * (1 - p[None, :])
    cmap = LinearSegmentedColormap.from_list("mood", [PERFECTIONIST, "#fffdf7", HEALTHY])
    im = axes[1].pcolormesh(grid, lambdas, mood, cmap=cmap,
                            norm=TwoSlopeNorm(vmin=-2.5, vcenter=0, vmax=.5), shading="auto", rasterized=True)
    axes[1].plot(grid, p / (1 - p), color=INK, lw=1.3)
    axes[1].text(.505, .75, "M* = 0", fontsize=7, rotation=-22, color=INK)
    axes[1].axvline(.75, color=INK_2, ls=":", lw=.9)
    axes[1].axhline(1, color=INK_2, ls=":", lw=.9)
    for x, y, text in [(.625, 1.8, "Pure evaluative\nconcerns"), (.86, 1.8, "Mixed"),
                        (.625, .38, "Non-perfectionism"), (.86, .38, "Pure personal\nstandards")]:
        axes[1].text(x, y, text, ha="center", va="center", fontsize=8,
                     bbox=dict(fc="white", ec="none", alpha=.75, pad=2))
    axes[1].set(title="(b) Fixed-point mood",
                xlabel=r"Standard asymmetry $\tau$ (strivings proxy)",
                ylabel=r"Failure weight $\lambda$ (concerns proxy)")
    fig.colorbar(im, ax=axes[1], label="Fixed-point mood M*", pad=.025)
    max_error = max(abs(v - float(success_rate(q))) for d in dots for q, v in zip(d["tau"], d["simulated_p"]))
    out = {"settings": {"tasks": tasks, "burn_in": burn, "people_per_dot": people, "gain": gain, "seed": 205},
           "dots": dots, "max_abs_error": max_error,
           "analytic": [{"tau": float(q), "expectile": float(expectile(q)),
                         "p": float(success_rate(q)), "zero_mood_lambda": float(success_rate(q) / (1 - success_rate(q)))} for q in taus],
           "quadrant_guides": {"tau": .75, "lambda": 1, "interpretation": "illustrative, not diagnostic cutoffs"}}
    style.save(fig, "sim2_mood")
    style.save_results("sim2_mood", out)


if __name__ == "__main__":
    main()
