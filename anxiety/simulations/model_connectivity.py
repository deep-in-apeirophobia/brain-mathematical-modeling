"""Figure of the model: the circuit drawn from the edge list, and the change of each weight in anxiety."""

import numpy as np
from matplotlib.patches import FancyArrowPatch

import style
import wc_anx as m

POS = {"vmPFC": (0.0, 2.0), "dACC": (1.6, 2.4), "AI": (3.2, 2.0), "HPC": (0.0, 1.0), "BLA": (0.9, 0.0),
       "CeA": (2.3, 0.0), "BNST": (3.2, 1.0), "LC": (1.6, -1.0)}
NETWORK = {"vmPFC": "Default mode", "HPC": "Default mode", "dACC": "Salience", "AI": "Salience",
           "BLA": "Threat", "CeA": "Threat", "BNST": "Threat", "LC": "Arousal"}
NET_COLOR = {"Default mode": style.HEALTHY, "Salience": style.AMBER, "Threat": style.RED, "Arousal": style.INK_2}
CHANGED = {"BLA", "BNST", "AI", "vmPFC", "LC"}   # regions whose drive or recurrence changes in anxiety


def circuit(ax):
    pairs = {(s, t) for s, t, _, _ in m.EDGES}
    for src, tgt, onto, w in m.EDGES:
        (x0, y0), (x1, y1) = POS[src], POS[tgt]
        rad = 0.18 if (tgt, src) in pairs else 0.08
        inh = onto == "I"
        arrow = FancyArrowPatch((x0, y0), (x1, y1), connectionstyle=f"arc3,rad={rad}",
                                arrowstyle="-[" if inh else "-|>", mutation_scale=7 if inh else 9,
                                lw=0.5 + 1.6 * w, color=style.HEALTHY if inh else "#9a9993",
                                shrinkA=17, shrinkB=17, zorder=1)
        ax.add_patch(arrow)
    for r, (x, y) in POS.items():
        col = NET_COLOR[NETWORK[r]]
        ax.scatter([x], [y], s=1050, color="white", edgecolor=col, linewidth=2.2 if r in CHANGED else 1.2,
                   zorder=2)
        ax.text(x, y, r, ha="center", va="center", fontsize=7, fontweight="bold", color=style.INK, zorder=3)
    for i, (net, col) in enumerate(NET_COLOR.items()):
        ax.scatter([], [], s=40, color="white", edgecolor=col, linewidth=1.5, label=net)
    ax.plot([], [], color="#9a9993", lw=1.2, label="Excites")
    ax.plot([], [], color=style.HEALTHY, lw=1.2, label="Inhibits (via interneurons)")
    ax.legend(loc="lower right", fontsize=6.5, bbox_to_anchor=(1.12, -0.06))
    ax.set_xlim(-0.6, 3.9)
    ax.set_ylim(-1.5, 2.9)
    ax.set_aspect("equal")
    ax.axis("off")


def signed(p):
    return p["W"] - p["V"]


def main():
    fig = style.plt.figure(figsize=(7.4, 3.6), layout="constrained")
    gs = fig.add_gridspec(1, 2, width_ratios=[1.15, 1])
    a, b = fig.add_subplot(gs[0]), fig.add_subplot(gs[1])
    circuit(a)
    style.panel_label(a, "a", "Circuit (healthy weights)")
    change = np.round(signed(m.anxiety()) - signed(m.healthy()), 3)
    shown = np.where(change == 0, np.nan, change)
    vmax = 0.4
    im = b.imshow(shown, cmap=style.DIVERGING, vmin=-vmax, vmax=vmax)
    b.set_facecolor("#f6f5f2")
    for (i, j), v in np.ndenumerate(change):
        if v:
            b.text(j, i, f"{v:+.2f}".replace("-", "−"), ha="center", va="center", fontsize=6,
                   color="white" if abs(v) > 0.6 * vmax else style.INK)
    b.set_xticks(range(m.N), m.REGIONS, rotation=90)
    b.set_yticks(range(m.N), m.REGIONS)
    b.set(xlabel="Source", ylabel="Target")
    b.grid(visible=False)
    style.panel_label(b, "b", "Weight change in anxiety")
    style.plt.colorbar(im, ax=b, shrink=0.75, label="Change of net weight W − V")
    style.save(fig, "model_connectivity")


if __name__ == "__main__":
    main()
