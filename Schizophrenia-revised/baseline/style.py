"""Shared figure style, one palette for every figure. Same look as the other reports in this repository."""

import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.colors import LinearSegmentedColormap  # noqa: E402

ROOT = Path(__file__).resolve().parent
FIG_DIR = ROOT.parent / "figures" / "sim"
RES_DIR = ROOT / "results"

HEALTHY, SCZ, TREATED, EXTRA = "#2a78d6", "#eb6834", "#1baf7a", "#6250d6"
RED, AMBER = "#d64550", "#e0a100"
INK, INK_2, MUTED, GRID, BAND = "#0b0b0b", "#52514e", "#8a8984", "#e6e5e1", "#e7e5df"
DIVERGING = LinearSegmentedColormap.from_list("div", ["#104281", "#2a78d6", "#f6f5f2", "#eb6834", "#8f2d0c"])
SEQ = LinearSegmentedColormap.from_list("seq", ["#f6f5f2", "#f3b493", "#eb6834", "#8f2d0c"])
NETWORK = dict(VIS="#781286", SMN="#4682b4", DAN="#00760e", SAL="#c43afa", LIM="#b8a642", FPN="#e69422",
               DMN="#cd3e4e", STR="#1b7f8c", MTL="#8a5a2b", THA="#4d4d4d")   # Yeo et al. 2011 hues for the cortex

plt.rcParams.update({
    "figure.dpi": 150, "savefig.dpi": 220, "font.size": 8.5, "axes.titlesize": 9, "axes.titleweight": "bold",
    "axes.titlelocation": "left", "axes.labelsize": 8.5, "axes.labelcolor": INK_2, "axes.edgecolor": MUTED,
    "axes.linewidth": 0.6, "axes.spines.top": False, "axes.spines.right": False, "axes.grid": True, "axes.axisbelow": True,
    "grid.color": GRID, "grid.linewidth": 0.5, "xtick.color": INK_2, "ytick.color": INK_2,
    "xtick.labelsize": 7.5, "ytick.labelsize": 7.5, "lines.linewidth": 1.5, "lines.markersize": 5,
    "legend.fontsize": 7.5, "legend.frameon": False, "text.color": INK,
})


def save(fig, name, folder=None):
    d = FIG_DIR if folder is None else ROOT.parent / "figures" / folder
    d.mkdir(parents=True, exist_ok=True)
    fig.savefig(d / f"{name}.pdf", bbox_inches="tight")
    fig.savefig(d / f"{name}.png", bbox_inches="tight")
    plt.close(fig)


def save_results(name, data):
    RES_DIR.mkdir(parents=True, exist_ok=True)
    (RES_DIR / f"{name}.json").write_text(json.dumps(data, indent=1, default=float))


def panel(ax, letter, title=""):
    ax.set_title(f"({letter}) {title}".strip(), loc="left", fontsize=9, fontweight="bold", color=INK)
