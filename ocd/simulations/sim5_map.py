"""Simulation 5: where the stuck state exists, and which single parameters create or remove it."""

from multiprocessing import Pool

import numpy as np

import style
import triple as m

GAMMAS = np.linspace(2.0, 13.0, 56)
HANDOVERS = np.linspace(1.0, 12.0, 56)
PARAMS = [("b_E", r"$b_E$, executive baseline"), ("eta", r"$\eta$, attention feeds alarm"),
          ("gamma", r"$\gamma$, salience gain"), ("c_SE", r"$c_{SE}$, hand-over"),
          ("b_S", r"$b_S$, salience baseline"), ("b_D", r"$b_D$, default-mode baseline"),
          ("w_DE", r"$w_{DE}$, default mode damps executive"), ("kappa", r"$\kappa$, appraisal clears alarm"),
          ("w_SD", r"$w_{SD}$, salience quiets default mode"), ("zeta", r"$\zeta$, rumination feeds alarm"),
          ("w_AD", r"$w_{AD}$, alarm pulls default mode"), ("w_ED", r"$w_{ED}$, executive quiets default mode")]


def trap_at(args):
    gamma, handover = args
    return m.has_trap(dict(m.HEALTHY, gamma=gamma, c_SE=handover))


def alive(p):
    """Does an alarm survive? Covers a stable stuck state and the oscillation past the Hopf point."""
    return m.has_trap(p) or m.persists(p)


def scan(args):
    """Nearest value of one parameter at which the alarm appears (healthy start) or vanishes (OCD start)."""
    name, start, want = args
    base = start[name]
    factors = np.concatenate([np.linspace(1, 0, 101)[1:], np.linspace(1, 4, 151)[1:]])

    def flipped(value):
        return alive(dict(start, **{name: value})) == want

    best = None
    for direction in (factors[:100], factors[100:]):
        values = base * direction
        survives = m.persists(dict(start, **{name: values}), people=values.size)
        survives |= np.array([m.has_trap(dict(start, **{name: v})) for v in values])
        hits = np.nonzero(survives == want)[0]
        if not hits.size:
            continue
        lo, hi = (values[hits[0] - 1] if hits[0] else base), values[hits[0]]
        for _ in range(10):
            mid = 0.5 * (lo + hi)
            lo, hi = (mid, hi) if not flipped(mid) else (lo, mid)
        change = abs(hi - base) / abs(base)
        if best is None or change < best["change"]:
            best = {"value": float(hi), "change": float(change), "up": bool(hi > base) == (base > 0)}
    return name, best


def main():
    cells = [(g, c) for g in GAMMAS for c in HANDOVERS]
    with Pool(12) as pool:
        trap = np.array(pool.map(trap_at, cells, chunksize=40)).reshape(GAMMAS.size, HANDOVERS.size)
        make = dict(pool.map(scan, [(n, m.HEALTHY, True) for n, _ in PARAMS]))
        remove = dict(pool.map(scan, [(n, m.OCD, False) for n, _ in PARAMS]))

    gg, cc = np.meshgrid(GAMMAS, HANDOVERS, indexing="ij")
    p = dict(m.HEALTHY, gamma=gg.ravel(), c_SE=cc.ravel())
    trap = trap | m.persists(p, people=gg.size).reshape(gg.shape)
    t, xs, _, _ = m.integrate(p, 200.0, people=gg.size, every=50)
    # "Stuck": the alarm is still above the resolution level long after the intrusion.
    A_end = xs[3, :, -1].reshape(gg.shape)
    stuck = (A_end > 0.2) & trap
    classes = trap.astype(int) + stuck.astype(int)

    # Neither change alone: salience gain alone never traps, weak hand-over alone does.
    gamma_only = [g for g in np.arange(8.0, 32.01, 0.5) if alive(dict(m.HEALTHY, gamma=g))]
    edge = []
    for c in (1.0, 2.0, 3.0, 4.0, 5.0):
        hit = np.nonzero([m.has_trap(dict(m.HEALTHY, gamma=g, c_SE=c)) for g in GAMMAS])[0]
        edge.append((c, float(GAMMAS[hit[0]]) if hit.size else None))
    state = m.stuck_state(dict(m.HEALTHY, c_SE=3.0))

    # Past this gain the stuck state is unstable, yet the alarm goes on as an oscillation.
    hopf = m.bisect(lambda g: not m.has_trap(dict(m.OCD, gamma=g)), 11.0, 20.0)
    style.save_results("sim5_map", {
        "trap_share": float(np.mean(trap)), "stuck_share": float(np.mean(stuck)),
        "gamma_only_traps": len(gamma_only),
        "gamma_min": float(GAMMAS[trap.any(axis=1)].min()),
        "edge_gamma": edge, "make": make, "remove": remove,
        "hopf_gamma": hopf, "hopf_alarm_survives": m.persists(dict(m.OCD, gamma=hopf + 1.0)),
        "handover_only_stuck": state.tolist(),
        "handover_limit_g8": make["c_SE"]["value"], "handover_limit_g11": remove["c_SE"]["value"],
    })

    fig = style.plt.figure(figsize=(7.4, 2.9))
    grid = fig.add_gridspec(1, 3, width_ratios=[1.25, 0.8, 0.8], wspace=0.09)
    a = fig.add_subplot(grid[0, 0])
    cmap = style.matplotlib.colors.ListedColormap([style.SEQ[0], style.SEQ[1], style.SEQ[3]])
    a.pcolormesh(HANDOVERS, GAMMAS, classes, cmap=cmap, vmin=-0.5, vmax=2.5, shading="auto", rasterized=True)
    a.grid(False)
    a.plot(3, 11, "o", color=style.OCD, mec="white", ms=6)
    a.plot(3, 8, "o", color="white", mec=style.INK, ms=5, mew=0.8)
    a.plot(10, 8, "o", color="white", mec=style.INK, ms=5, mew=0.8)
    a.text(3, 11.5, "OCD-like", color="white", fontsize=7, ha="center")
    a.text(3, 7.05, "hand-over only", color="white", fontsize=7, ha="center")
    a.text(10, 8.5, "healthy-like", fontsize=7, ha="center")
    a.set(xlabel=r"Hand-over $c_{SE}$", ylabel=r"Salience gain $\gamma$")
    style.panel_label(a, "a")

    b = fig.add_subplot(grid[0, 1])
    c = fig.add_subplot(grid[0, 2], sharey=b)
    fig.subplots_adjust(wspace=0.09)
    pos = np.arange(len(PARAMS))[::-1]
    for ax, data, title, letter in ((b, make, "Creates the trap", "b"), (c, remove, "Removes the trap", "c")):
        for y, (name, _) in zip(pos, PARAMS):
            row = data[name]
            if row is None:
                ax.text(4, y, "never", fontsize=6.4, color=style.MUTED, va="center")
                continue
            hl = name in ("gamma", "c_SE")
            ax.barh(y, 100 * row["change"], color=style.OCD if hl else style.HEALTHY, height=0.62)
            ax.text(100 * row["change"] + 4, y, f"{row['value']:.2f}", fontsize=6.4, color=style.INK_2, va="center")
        ax.set(xlim=(0, 215), xlabel="Change (%)")
        ax.grid(axis="y", visible=False)
        ax.set_title(f"({letter}) {title}", loc="left", fontsize=8, color=style.INK)
    b.set_yticks(pos, [label for _, label in PARAMS], fontsize=6.4)
    c.tick_params(axis="y", labelleft=False, length=0)
    box_b, box_c = b.get_position(), c.get_position()
    b.set_position([box_b.x0 + 0.115, box_b.y0, box_b.width - 0.07, box_b.height])
    c.set_position([box_c.x0 + 0.045, box_c.y0, box_c.width - 0.03, box_c.height])
    style.save(fig, "sim5_map")


if __name__ == "__main__":
    main()
