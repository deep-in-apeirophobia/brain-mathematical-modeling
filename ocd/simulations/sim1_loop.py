"""Simulation 1: one CSTC loop. Time courses, fixed points, thresholds, hysteresis and sensitivity."""

import numpy as np

import cstc
import style

SENSITIVE = [  # parameter, label
    ("w_DG", r"$w_{DG}$, D1 to pallidum"), ("w_IG", r"$w_{IG}$, indirect pathway"),
    ("beta", r"$\beta$, D1 gain"), ("g0", r"$g_0$, pallidal tone"),
    ("w_CD", r"$w_{CD}$, cortex to D1"), ("w_CI", r"$w_{CI}$, cortex to D2"),
    ("w_GT", r"$w_{GT}$, pallidum to thalamus"), ("theta_D", r"$\theta_D$, D1 threshold"),
    ("w_TC", r"$w_{TC}$, thalamus to cortex"), ("t0", r"$t_0$, thalamic drive"),
    ("theta_C", r"$\theta_C$, cortical threshold"), ("w_CT", r"$w_{CT}$, cortex to thalamus"),
]


def change_for_lock(name):
    """Smallest relative change of one parameter that gives a locked state with no input."""
    base = cstc.HEALTHY[name]

    def locked(factor):
        return len(cstc.fixed_points(dict(cstc.HEALTHY, **{name: base * factor}), n=2001)) >= 3

    best = None
    for sign in (+1, -1):
        for step in np.arange(0.005, 0.9, 0.005):
            if locked(1 + sign * step):
                if best is None or step < best[0]:
                    best = (float(step), sign)
                break
    return best


def branches(p, us):
    """Stable and unstable cortical levels across constant inputs u."""
    low, mid, high = [], [], []
    for u in us:
        fps = cstc.fixed_points(p, u, n=2001)
        if len(fps) == 1:
            (high if fps[0] > 0.5 else low).append((u, fps[0]))
        elif len(fps) >= 3:
            low.append((u, fps[0]))
            mid.append((u, fps[1]))
            high.append((u, fps[2]))
    return [np.array(b) for b in (low, mid, high)]


def time_courses(ax, t, xs, G, cue=(10, 12), ritual=None, letter="a", legend=False):
    ax.axvspan(*cue, color=style.BAND, lw=0, zorder=0)
    if ritual:
        ax.axvspan(*ritual, color=style.RITUAL, lw=0, zorder=0)
    series = [("C cortex", xs[0], style.HEALTHY), ("D D1", xs[1], style.OCD),
              ("I D2", xs[2], style.TREATED), ("G pallidum", G, style.MUTED),
              ("T thalamus", xs[3], style.EXTRA)]
    for name, y, colour in series:
        ax.plot(t, y, color=colour, label=name)
    ax.set(xlabel="Time (min)", ylabel="Activity", ylim=(-0.03, 1.03), xlim=(t[0], t[-1]))
    style.panel_label(ax, letter)
    if legend:
        ax.legend(loc="center right", handlelength=1.2, borderaxespad=0.1)


def main():
    h, o = cstc.HEALTHY, cstc.OCD
    fp_h, fp_o = cstc.fixed_points(h), cstc.fixed_points(o)
    slope = lambda c, p: float((cstc.return_map(c + 1e-5, p) - cstc.return_map(c - 1e-5, p)) / 2e-5)

    t_h, x_h, G_h, _ = cstc.simulate(h, [(10, 12, cstc.CUE)], 40.0)
    t_o, x_o, G_o, _ = cstc.simulate(o, [(10, 12, cstc.CUE), (40, 43, cstc.RITUAL)], 60.0)
    before = t_o < 40
    down_h = t_h[(t_h > 12) & (x_h[0] < fp_h[0] * 1.05)][0] - 12
    down_o = t_o[(t_o > 40) & (x_o[0] < fp_o[0] * 1.05)][0] - 40
    locked_contrast = fp_o[2] / fp_o[0]

    lock_h = [s for s in np.arange(0.05, 1.51, 0.05) if cstc.locks(h, s)]
    band_h, band_o = cstc.bistable_range(h), cstc.bistable_range(o)
    beta_crit = cstc.bisect(lambda b: len(cstc.fixed_points(dict(h, beta=b))) >= 3, 1.0, 1.3, 1e-4)
    sens = {name: change_for_lock(name) for name, _ in SENSITIVE}

    us = np.linspace(-0.8, 0.8, 321)
    b_h, b_o = branches(h, us), branches(o, us)

    down = cstc.downstream(fp_o[-1], o)
    style.save_results("sim1_loop", {
        "healthy": {"rest": fp_h[0], "eig": cstc.stability(fp_h[0], h), "slope": slope(fp_h[0], h),
                    "state": cstc.rest_state(h).tolist(), "G": float(cstc.downstream(fp_h[0], h)[2]),
                    "peak_C": float(x_h[0].max()), "peak_T": float(x_h[3].max()),
                    "min_G": float(G_h.min()), "recovery_min": float(down_h),
                    "cues_that_lock": len(lock_h), "band": band_h},
        "ocd": {"rest": fp_o[0], "tip": fp_o[1], "lock": fp_o[2],
                "eig": [cstc.stability(c, o) for c in fp_o], "slope": [slope(c, o) for c in fp_o],
                "locked_D": float(down[0]), "locked_I": float(down[1]), "locked_G": float(down[2]),
                "locked_T": float(down[3]), "min_G": float(G_o[before].min()),
                "peak_T": float(x_o[3][before].max()), "recovery_min": float(down_o),
                "band": band_o},
        "beta_crit": beta_crit, "contrast": locked_contrast,
        "min_cue": cstc.bisect(lambda s: cstc.locks(o, s), 0.05, 1.5),
        "min_ritual": cstc.bisect(lambda s: cstc.releases(o, s), 0.05, 1.0),
        "sensitivity": sens,
    })

    fig, axes = style.plt.subplot_mosaic([["a", "b", "c"], ["d", "e", "e"]], figsize=(7.4, 4.6),
                                         layout="constrained")
    a, b, c, d, e = (axes[k] for k in "abcde")
    time_courses(a, t_h, x_h, G_h, letter="a", legend=True)
    time_courses(b, t_o, x_o, G_o, ritual=(40, 43), letter="b")
    grid = np.linspace(0, 1, 401)
    c.plot(grid, grid, color=style.MUTED, lw=0.8, ls="--")
    c.plot(grid, cstc.return_map(grid, h), color=style.HEALTHY, label=r"$\beta=1.0$")
    c.plot(grid, cstc.return_map(grid, o), color=style.OCD, label=r"$\beta=1.3$")
    c.plot(fp_o[0], fp_o[0], "o", color=style.OCD, ms=5)
    c.plot(fp_o[1], fp_o[1], "o", mfc="white", mec=style.OCD, ms=5)
    c.plot(fp_o[2], fp_o[2], "o", color=style.OCD, ms=5)
    c.set(xlabel="Cortex $C$", ylabel=r"Return map $\Phi(C)$", xlim=(0, 1), ylim=(0, 1))
    c.legend(loc="upper left", handlelength=1.2)
    style.panel_label(c, "c")

    for branch, colour in zip((b_h, b_o), (style.HEALTHY, style.OCD)):
        d.plot(*branch[0].T, color=colour)
        d.plot(*branch[2].T, color=colour)
        d.plot(*branch[1].T, color=colour, ls="--", lw=1.0)
    d.axvline(0, color=style.MUTED, lw=0.8, ls=":")
    d.set(xlabel="Constant input $u$", ylabel="Steady cortex $C$", xlim=(-0.8, 0.8), ylim=(-0.02, 1.02))
    style.panel_label(d, "d")

    usable = sorted([(v[0], k, v[1]) for k, v in sens.items() if v], key=lambda r: -r[0])
    labels = dict(SENSITIVE)
    pos = np.arange(len(usable))
    e.barh(pos, [100 * r[0] for r in usable], color=style.HEALTHY, height=0.62)
    e.set_yticks(pos, [labels[r[1]] for r in usable], fontsize=6.6)
    e.set(xlabel="Change needed (%)", xlim=(0, 75))
    e.grid(axis="y", visible=False)
    for y, row in zip(pos, usable):
        e.text(100 * row[0] + 1.5, y, f"{'+' if row[2] > 0 else '−'}{100 * row[0]:.1f}", va="center",
               fontsize=6.6, color=style.INK_2)
    style.panel_label(e, "e")
    style.save(fig, "sim1_loop")


if __name__ == "__main__":
    main()
