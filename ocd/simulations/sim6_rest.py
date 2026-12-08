"""Simulation 6: resting BOLD connectivity of Model 6, and whether directed coupling recovers c_SE."""

import numpy as np

import style
import triple as m

SUBJECTS = 30
SECONDS = 600.0
DT = 0.05
TR = 2.0
DROP = 15
SIGMA = 0.35
RATE = 1 / 60
CONDITIONS = [("Healthy-like", m.HEALTHY), ("Two changes", m.OCD), ("Three changes", m.OCD_REST)]
PAIRS = [("dmn_sn", 0, 1, "DMN–SN"), ("dmn_cen", 0, 2, "DMN–CEN"), ("sn_cen", 1, 2, "SN–CEN")]


def group(p, seed):
    rng = np.random.default_rng(seed)
    z = rng.standard_normal((2, SUBJECTS))
    people = dict(p, gamma=p["gamma"] * (1 + 0.05 * z[0]), c_SE=p["c_SE"] * (1 + 0.08 * z[1]))
    _, xs, _, starts = m.integrate(people, SECONDS, people=SUBJECTS, dt=DT, sigma=SIGMA, rng=rng,
                                   rate=RATE, rituals=True, relief_sd=m.RITUAL_SD)
    return xs, len(starts) / SUBJECTS


def lagged_coupling(driver, target):
    """Coefficient of the driver in target(n+1) ~ target(n) + driver(n), fitted per subject."""
    out = []
    for s in range(driver.shape[0]):
        design = np.column_stack([np.ones(target.shape[1] - 1), target[s, :-1], driver[s, :-1]])
        out.append(np.linalg.lstsq(design, target[s, 1:], rcond=None)[0][2])
    return np.array(out)


def analyse(xs):
    y = m.to_bold(xs[:3], DT)
    step = int(round(TR / DT))
    y = y[:, :, step - 1::step][:, :, DROP:]
    r = {}
    for key, j, k, _ in PAIRS:
        r[key] = float(np.mean([np.corrcoef(y[j, s], y[k, s])[0, 1] for s in range(SUBJECTS)]))
    neural = xs[:3][:, :, ::int(round(0.2 / DT))]            # 5 Hz, no haemodynamics
    return r, {"bold": float(np.mean(lagged_coupling(y[1], y[2]))),
               "bold_sd": float(np.std(lagged_coupling(y[1], y[2]))),
               "neural": float(np.mean(lagged_coupling(neural[1], neural[2]))),
               "neural_sd": float(np.std(lagged_coupling(neural[1], neural[2]))),
               "reverse_bold": float(np.mean(lagged_coupling(y[2], y[1])))}


def main():
    rows, runs = {}, {}
    for j, (name, p) in enumerate(CONDITIONS):
        xs, rituals = group(p, 20 + j)
        corr, directed = analyse(xs)
        leader = np.argmax(xs[:3][:, :, ::10], axis=0)
        rows[name] = dict(corr, rituals=rituals, directed=directed,
                          salience_share=float(np.mean(leader == 1)),
                          stuck_share=float(np.mean(xs[3] > 0.2)))
        runs[name] = xs

    t_h, x_h, _, _ = m.integrate(m.HEALTHY, 60.0)
    t_o, x_o, _, _ = m.integrate(m.OCD, 60.0)
    b_h, b_o = m.to_bold(x_h[:3], m.DT), m.to_bold(x_o[:3], m.DT)

    def peak(t, y):
        return float(t[np.argmax(y)]), float(y.max())

    style.save_results("sim6_rest", {
        "settings": {"subjects": SUBJECTS, "seconds": SECONDS, "sigma": SIGMA, "tr": TR, "drop": DROP,
                     "rate_per_min": RATE * 60},
        "conditions": rows,
        "bold": {"healthy_neural_S": peak(t_h, x_h[1, 0]), "healthy_neural_E": peak(t_h, x_h[2, 0]),
                 "healthy_bold_S": peak(t_h, b_h[1, 0]), "healthy_bold_E": peak(t_h, b_h[2, 0]),
                 "ocd_neural_S": peak(t_o, x_o[1, 0]), "ocd_neural_E": peak(t_o, x_o[2, 0]),
                 "ocd_bold_S": peak(t_o, b_o[1, 0]), "ocd_bold_E": peak(t_o, b_o[2, 0])},
    })

    fig = style.plt.figure(figsize=(7.4, 2.6), layout="constrained")
    grid = fig.add_gridspec(1, 3, width_ratios=[1, 1, 1.25])
    a, b, c = (fig.add_subplot(grid[0, k]) for k in range(3))
    for ax, t, x, y, letter, name in ((a, t_h, x_h, b_h, "a", "Healthy-like"), (b, t_o, x_o, b_o, "b", "OCD-like")):
        ax.axvspan(10, 12, color=style.BAND, lw=0, zorder=0)
        ax.plot(t, x[1, 0], color=style.SN, lw=0.9, alpha=0.55)
        ax.plot(t, x[2, 0], color=style.CEN, lw=0.9, alpha=0.55)
        ax.plot(t, y[1, 0], color=style.SN, lw=1.8, label="$S$")
        ax.plot(t, y[2, 0], color=style.CEN, lw=1.8, label="$E$")
        ax.set(xlabel="Time (s)", xlim=(0, 40), ylim=(-0.03, 1.03))
        ax.set_title(f"({letter}) {name}", loc="left", fontsize=8, color=style.INK)
    a.set_ylabel("Activity")
    a.legend(loc="upper right", handlelength=1.1, title="Thick: BOLD", title_fontsize=7)

    width = 0.26
    colours = [style.HEALTHY, style.OCD, style.EXTRA]
    for j, (name, _) in enumerate(CONDITIONS):
        heights = [rows[name][key] for key, *_ in PAIRS]
        c.bar(np.arange(3) + (j - 1) * width, heights, width * 0.9, color=colours[j], label=name)
    c.axhline(0, color=style.MUTED, lw=0.7)
    c.set_xticks(np.arange(3), [p[3] for p in PAIRS], fontsize=7.5)
    c.set(ylabel="BOLD correlation $r$", ylim=(-1.0, 1.05))
    c.grid(axis="x", visible=False)
    c.legend(loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=3, handlelength=1.0, columnspacing=0.8)
    c.text(-0.02, 1.13, "(c)", transform=c.transAxes, fontsize=9, fontweight="bold")
    style.save(fig, "sim6_rest")


if __name__ == "__main__":
    main()
