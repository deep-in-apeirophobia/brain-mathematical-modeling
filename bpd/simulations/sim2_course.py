"""Simulation 2: the slow layer. Stability of the euthymic point as the reward-loop gain g rises, and the
two-year reference course with its slow variables and region activity."""

import numpy as np
from scipy.optimize import fsolve

import common
import model_b as mb
import style


def euthymic_point(p, land):
    def f(x):
        return mb.slow_rhs(x, p, land)
    x = fsolve(f, [0.0, 0.0, 0.02], xtol=1e-12)
    eps = 1e-6
    J = np.empty((3, 3))
    for j in range(3):
        e = np.zeros(3)
        e[j] = eps
        J[:, j] = (f(x + e) - f(x - e)) / (2 * eps)
    ev = np.linalg.eigvals(J)
    return x, ev


def main():
    land = common.landscape(mb.BD)
    gs = np.round(np.arange(0.2, 2.41, 0.02), 3)
    lead, imag = [], []
    for g in gs:
        p = mb.with_params(mb.BD, g=float(g))
        _, ev = euthymic_point(p, land)
        k = np.argmax(ev.real)
        lead.append(float(ev.real[k]))
        imag.append(float(abs(ev.imag[k])))
    lead = np.array(lead)
    i = np.flatnonzero(lead > 0)[0]
    g_crit = float(gs[i - 1] + (gs[i] - gs[i - 1]) * (-lead[i - 1]) / (lead[i] - lead[i - 1]))
    period = float(2 * np.pi / imag[i])

    c = common.reference_course()
    st = mb.course_stats(c)
    ep = mb.episodes(c["state"], c["dt"])
    kinds = [e[0] for e in ep]
    after_mania = [kinds[j + 1] for j in range(len(kinds) - 1) if kinds[j] == 1]
    regs = land.at(c["m"], c["s"])
    rh = common.healthy_regions()
    reg_ratio = mb.regions(regs) / rh
    step = int(round(2.0 / c["dt"]))
    data = {
        "g": gs.tolist(), "lead": lead.tolist(), "g_crit": g_crit, "period_at_crit": period,
        "course": {k: c[k][::step].tolist() for k in ("t", "m", "a", "s", "mood", "state")},
        "regions": {r: reg_ratio[::step * 5, j].tolist() for j, r in enumerate(mb.REGIONS)},
        "t_regions": c["t"][::step * 5].tolist(),
        "stats": st, "n_manic": kinds.count(1), "n_depressed": kinds.count(2),
        "mania_then_depression": float(np.mean(np.array(after_mania) == 2)) if after_mania else None,
        "len_ratio": st["depressed_len"] / st["manic_len"],
        "s_max_manic": float(c["s"][c["state"] == 1].max()),
        "m_min_depressed": float(c["m"][c["state"] == 2].min()),
    }
    style.save_results("sim2_course", data)
    figure(data)


def shade(ax, t, state):
    t, state = np.asarray(t), np.asarray(state)
    for k, name in ((1, "manic"), (2, "depressed")):
        on = state == k
        edges = np.flatnonzero(np.diff(np.r_[0, on.astype(int), 0]))
        for a, b in zip(edges[::2], edges[1::2]):
            ax.axvspan(t[a], t[min(b, len(t) - 1)], color=style.STATE_BAND[name], lw=0)


def figure(d):
    plt = style.plt
    fig = plt.figure(figsize=(7.2, 6.6))
    gsp = fig.add_gridspec(4, 3, height_ratios=[1, 1, 1, 1.15])
    ax0 = fig.add_subplot(gsp[0, 0])
    g, lead = np.array(d["g"]), np.array(d["lead"])
    ax0.plot(g, lead, color=style.INK)
    ax0.axhline(0, color=style.MUTED, lw=0.8)
    ax0.axvline(d["g_crit"], color=style.BD, lw=0.9, ls="--")
    ax0.set_xlabel("reward-loop gain $g$")
    ax0.set_ylabel("max Re $\\lambda$ (1/day)")
    style.panel_label(ax0, "a", "Euthymic point")

    c = d["course"]
    t = np.array(c["t"])
    ax1 = fig.add_subplot(gsp[0, 1:])
    shade(ax1, t, c["state"])
    ax1.plot(t, c["mood"], color=style.INK, lw=0.9)
    ax1.axhline(0, color=style.MUTED, lw=0.6)
    ax1.set_ylabel("mood index")
    ax1.text(1.0, 1.02, "manic", color=style.BD, transform=ax1.transAxes, ha="right", va="bottom", fontsize=7)
    ax1.text(0.9, 1.02, "depressed", color=style.EXTRA, transform=ax1.transAxes, ha="right", va="bottom",
             fontsize=7)
    style.panel_label(ax1, "b", "Two-year course")

    ax2 = fig.add_subplot(gsp[1, :], sharex=ax1)
    shade(ax2, t, c["state"])
    ax2.plot(t, c["m"], color=style.BD, lw=1.0, label="reward drive $m$")
    ax2.plot(t, c["a"], color=style.INK_2, lw=1.0, label="adaptation $a$")
    ax2.axhline(0.35, color=style.BD, lw=0.6, ls=":")
    ax2.legend(loc="lower right", ncol=2, bbox_to_anchor=(1.0, 1.0), fontsize=7)
    style.panel_label(ax2, "c", "Drive and adaptation")

    ax3 = fig.add_subplot(gsp[2, :], sharex=ax1)
    shade(ax3, t, c["state"])
    ax3.plot(t, c["s"], color=style.EXTRA, lw=1.0)
    ax3.axhline(0.5, color=style.EXTRA, lw=0.6, ls=":")
    ax3.set_ylabel("sgACC state $s$")
    style.panel_label(ax3, "d", "sgACC excitability")

    ax4 = fig.add_subplot(gsp[3, :], sharex=ax1)
    shade(ax4, t, c["state"])
    tr = np.array(d["t_regions"])
    for r in ("VTA", "VS", "Hub", "Amy", "SG"):
        ax4.plot(tr, d["regions"][r], color=style.REGION[r], lw=1.0, label=common.LABEL[r])
    ax4.set_yscale("log")
    ax4.set_ylim(0.02, 20)
    style.log_ticks(ax4, (0.03, 0.1, 0.3, 1, 3, 10))
    ax4.axhline(1, color=style.MUTED, lw=0.6)
    ax4.set_ylabel("activity / healthy")
    ax4.set_xlabel("day")
    ax4.legend(loc="upper center", ncol=5, fontsize=6.5, bbox_to_anchor=(0.5, -0.38))
    style.panel_label(ax4, "e", "Region activity")
    for a in (ax1, ax2, ax3):
        plt.setp(a.get_xticklabels(), visible=False)
    ax1.set_xlim(t[0], t[-1])
    fig.tight_layout()
    style.save(fig, "sim2_course")


if __name__ == "__main__":
    main()
