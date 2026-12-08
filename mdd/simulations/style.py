"""Shared figure style: one palette and one set of mark specs for every simulation figure."""

import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.colors import LinearSegmentedColormap  # noqa: E402

ROOT = Path(__file__).resolve().parent
FIG_DIR = ROOT.parent / "figures" / "sim"
RES_DIR = ROOT / "results"

# Categorical slots in fixed order (validated light-mode palette).
HEALTHY = "#2a78d6"   # slot 1, blue
MDD = "#eb6834"       # slot 2, orange
TREATED = "#1baf7a"   # slot 3, aqua (below 3:1 contrast: always direct-labelled)
EXTRA = "#6250d6"     # slot 7, violet
RED = "#d64550"
AMBER = "#e0a100"
INK = "#0b0b0b"
INK_2 = "#52514e"
MUTED = "#8a8984"
GRID = "#e6e5e1"
BAND = "#e7e5df"      # recessive band for a stimulus
ON = "#e3f3ec"        # recessive band for a treatment that is switched on
# Each region keeps one colour in every figure.
REGION = {"ACC": RED, "AMY": MDD, "AI": AMBER, "dlPFC": EXTRA, "mPFC": HEALTHY, "HPC": TREATED,
          "MDT": MUTED, "VS": INK_2}
# Diverging map for signed weights and correlations (blue negative, red positive).
DIVERGING = LinearSegmentedColormap.from_list("div", ["#104281", "#2a78d6", "#f6f5f2", "#eb6834", "#8f2d0c"])

plt.rcParams.update({
    "figure.dpi": 150,
    "savefig.dpi": 300,
    "font.size": 8.5,
    "axes.titlesize": 9,
    "axes.titleweight": "bold",
    "axes.titlelocation": "left",
    "axes.labelsize": 8.5,
    "axes.labelcolor": INK_2,
    "axes.edgecolor": MUTED,
    "axes.linewidth": 0.6,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.grid": True,
    "grid.color": GRID,
    "grid.linewidth": 0.5,
    "xtick.color": INK_2,
    "ytick.color": INK_2,
    "xtick.labelsize": 7.5,
    "ytick.labelsize": 7.5,
    "lines.linewidth": 1.5,
    "lines.markersize": 5,
    "legend.fontsize": 7.5,
    "legend.frameon": False,
    "text.color": INK,
})


def save(fig, name):
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    fig.savefig(FIG_DIR / f"{name}.pdf", bbox_inches="tight")
    fig.savefig(FIG_DIR / f"{name}.png", bbox_inches="tight")
    plt.close(fig)


def save_results(name, data):
    RES_DIR.mkdir(parents=True, exist_ok=True)
    (RES_DIR / f"{name}.json").write_text(json.dumps(data, indent=2))


def load_results(name):
    return json.loads((RES_DIR / f"{name}.json").read_text())


def panel_label(ax, letter, title=""):
    ax.set_title(f"({letter}) {title}".strip(), loc="left", fontsize=9, fontweight="bold", color=INK)
