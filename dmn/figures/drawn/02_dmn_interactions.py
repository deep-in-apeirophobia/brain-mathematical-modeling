"""Schematic of the DMN and the systems it interacts with (Section 5).

Numbers on the links are explained, with citations, in the figure caption of the report.
Palette and mark specs follow ../anxiety/simulations/style.py.
Run: nix-shell tools/shell.nix --run "python figures/drawn/02_dmn_interactions.py"
"""

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.patches import ArrowStyle, FancyArrowPatch, FancyBboxPatch  # noqa: E402

OUT = Path(__file__).resolve().parent

# Colours copied from ../anxiety/simulations/style.py.
BLUE = "#2a78d6"
ORANGE = "#eb6834"
AQUA = "#1baf7a"
VIOLET = "#6250d6"
RED = "#d64550"
AMBER = "#e0a100"
INK = "#0b0b0b"
INK_2 = "#52514e"
MUTED = "#8a8984"
BAND = "#e7e5df"

plt.rcParams.update({"font.size": 8.5, "text.color": INK, "savefig.dpi": 300})


def tint(hex_colour, a=0.13):
    """Light fill: the colour mixed with white."""
    r, g, b = (int(hex_colour[i:i + 2], 16) for i in (1, 3, 5))
    return "#%02x%02x%02x" % tuple(round(255 - a * (255 - c)) for c in (r, g, b))


def box(ax, x, y, w, h, title, sub, colour):
    ax.add_patch(FancyBboxPatch((x - w / 2, y - h / 2), w, h, boxstyle="round,pad=0.02,rounding_size=0.12",
                                fc=tint(colour), ec=colour, lw=1.1))
    ax.text(x, y + (0.16 if sub else 0), title, ha="center", va="center", fontsize=8, fontweight="bold")
    if sub:
        ax.text(x, y - (0.3 if "\n" in sub else 0.17), sub, ha="center", va="center", fontsize=6.8, color=INK_2,
                linespacing=1.15)


def link(ax, a, b, colour, style="-|>", ls="-", lw=1.4, rad=0.0):
    ax.add_patch(FancyArrowPatch(a, b, arrowstyle=style, mutation_scale=11, color=colour, lw=lw, ls=ls,
                                 connectionstyle=f"arc3,rad={rad}", shrinkA=0, shrinkB=0))


def tag(ax, x, y, n, colour):
    ax.text(x, y, str(n), ha="center", va="center", fontsize=7.5, fontweight="bold", color="white",
            bbox=dict(boxstyle="circle,pad=0.22", fc=colour, ec="none"))


fig, ax = plt.subplots(figsize=(6.3, 3.5))
ax.set_xlim(0, 10.45)
ax.set_ylim(0, 5.6)
ax.axis("off")

box(ax, 5.0, 2.95, 3.3, 1.3, "Default mode network", "mPFC, PCC/precuneus,\nangular gyrus, lateral temporal", BLUE)
box(ax, 5.0, 5.0, 4.4, 0.7, "Sensory hierarchy", "primary, unimodal, heteromodal", MUTED)
box(ax, 1.35, 2.95, 2.5, 0.8, "Salience network", "anterior insula, dACC", ORANGE)
box(ax, 8.8, 2.95, 2.8, 0.8, "Task networks", "dorsal attention, control", VIOLET)
box(ax, 1.5, 0.6, 2.6, 0.8, "Basal forebrain", "parvalbumin neurons", AQUA)
box(ax, 5.0, 0.6, 2.6, 0.8, "Hippocampus", "medial temporal lobe", AQUA)
box(ax, 8.7, 0.6, 2.8, 0.8, "Arousal network", "brainstem, VTA, thalamus", AMBER)

# 1: input from the sensory hierarchy to the rim, output back to every level.
link(ax, (4.55, 4.65), (4.55, 3.6), MUTED)
link(ax, (5.45, 3.6), (5.45, 4.65), BLUE)
tag(ax, 5.0, 4.12, 1, INK_2)
# 2: salience network suppresses the DMN (bar end).
link(ax, (2.6, 2.95), (3.33, 2.95), ORANGE, style=ArrowStyle("-[", widthB=0.9, lengthB=0.0), lw=1.6)
tag(ax, 2.97, 3.22, 2, ORANGE)
# 3: anticorrelation with dorsal attention and control networks.
link(ax, (6.67, 2.95), (7.38, 2.95), RED, style="<|-|>", ls=(0, (3, 2)))
tag(ax, 7.03, 3.22, 3, RED)
# 4: basal forebrain parvalbumin neurons activate the DMN.
link(ax, (2.2, 1.0), (3.9, 2.3), AQUA)
tag(ax, 2.85, 1.78, 4, AQUA)
# 5: hippocampus and DMN coupling.
link(ax, (5.0, 1.0), (5.0, 2.3), AQUA, style="<|-|>")
tag(ax, 5.28, 1.68, 5, AQUA)
# 6: tracts and functional links between the arousal network and the DMN.
link(ax, (7.95, 1.0), (6.1, 2.3), AMBER, style="<|-|>")
tag(ax, 7.25, 1.78, 6, AMBER)

# Legend of mark types.
lx, ly = 0.15, 4.95
link(ax, (lx, ly + 0.2), (lx + 0.55, ly + 0.2), INK_2)
ax.text(lx + 0.65, ly + 0.2, "drives or connects", va="center", fontsize=7, color=INK_2)
link(ax, (lx, ly - 0.1), (lx + 0.55, ly - 0.1), INK_2, style=ArrowStyle("-[", widthB=0.7, lengthB=0.0))
ax.text(lx + 0.65, ly - 0.1, "suppresses", va="center", fontsize=7, color=INK_2)
link(ax, (lx, ly - 0.4), (lx + 0.55, ly - 0.4), INK_2, style="<|-|>", ls=(0, (3, 2)))
ax.text(lx + 0.65, ly - 0.4, "anticorrelated", va="center", fontsize=7, color=INK_2)

fig.savefig(OUT / "02_dmn_interactions.pdf", bbox_inches="tight")
fig.savefig(OUT / "02_dmn_interactions.png", bbox_inches="tight", dpi=150)
