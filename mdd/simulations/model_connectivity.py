"""Figure of the model's signed connectivity: healthy weights and their change in MDD."""

import numpy as np

import style
import wc_mdd as m


def signed(p):
    """Net long-range weight onto each target (rows) from each source (columns): W excites, V inhibits."""
    return p["W"] - p["V"]


def panel(ax, mat, vmax, letter, label):
    shown = np.where(mat == 0, np.nan, mat)
    im = ax.imshow(shown, cmap=style.DIVERGING, vmin=-vmax, vmax=vmax)
    ax.set_facecolor("#f6f5f2")
    for (i, j), v in np.ndenumerate(mat):
        if v:
            ax.text(j, i, f"{v:.2f}".replace("-", "−"), ha="center", va="center", fontsize=5.6,
                    color="white" if abs(v) > 0.6 * vmax else style.INK)
    ax.set_xticks(range(m.N), m.REGIONS, rotation=90)
    ax.set_yticks(range(m.N), m.REGIONS)
    ax.set(xlabel="Source", ylabel="Target")
    ax.grid(visible=False)
    style.panel_label(ax, letter)
    style.plt.colorbar(im, ax=ax, shrink=0.8, label=label)


def main():
    healthy, mdd = signed(m.healthy()), signed(m.mdd())
    fig, (a, b) = style.plt.subplots(1, 2, figsize=(7.4, 3.2), layout="constrained")
    panel(a, healthy, 1.2, "a", "Healthy weight")
    panel(b, np.round(mdd - healthy, 3), 0.6, "b", "Change in MDD")
    style.save(fig, "model_connectivity")


if __name__ == "__main__":
    main()
