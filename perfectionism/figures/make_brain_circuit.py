"""Schematic of the circuits in Section 3: the CSTC loop and dopamine projections."""

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch  # noqa: E402

OUT = Path(__file__).resolve().parent
BLUE = "#2a78d6"     # CSTC loop (glutamate / loop output)
ORANGE = "#eb6834"   # dopamine
INK = "#0b0b0b"
INK_2 = "#52514e"
FILL = "#f2f1ed"
EDGE = "#8a8984"

plt.rcParams.update({"font.size": 8.5, "font.family": "DejaVu Sans"})

# name -> (x, y, title, subtitle)
BOXES = {
    "dacc": (2.2, 6.0, "dACC", "error signal (ERN)"),
    "ofc": (7.8, 6.0, "OFC", "value, “not just right”"),
    "caud": (5.0, 3.6, "Caudate (striatum)", "action selection, habits"),
    "thal": (8.2, 1.3, "Thalamus", "relay back to cortex"),
    "vta": (1.8, 1.3, "VTA", "dopamine: prediction error"),
}
W, H = 2.9, 1.05


def box(ax, key):
    x, y, title, sub = BOXES[key]
    edge = ORANGE if key == "vta" else EDGE
    ax.add_patch(FancyBboxPatch((x - W / 2, y - H / 2), W, H,
                                boxstyle="round,pad=0.02,rounding_size=0.18",
                                fc=FILL, ec=edge, lw=1.1, zorder=2))
    ax.text(x, y + 0.17, title, ha="center", va="center", weight="bold", color=INK, zorder=3)
    ax.text(x, y - 0.24, sub, ha="center", va="center", color=INK_2, fontsize=7.5, zorder=3)


def arrow(ax, a, b, color, dashed=False, rad=0.0, shrink=24):
    ax.add_patch(FancyArrowPatch(a, b, arrowstyle="-|>", mutation_scale=11,
                                 color=color, lw=1.6, ls="--" if dashed else "-",
                                 connectionstyle=f"arc3,rad={rad}",
                                 shrinkA=shrink, shrinkB=shrink, zorder=1))


fig, ax = plt.subplots(figsize=(5.6, 4.0))
ax.set_xlim(0, 10)
ax.set_ylim(0.2, 7.0)
ax.axis("off")

for k in BOXES:
    box(ax, k)

P = {k: (v[0], v[1]) for k, v in BOXES.items()}
# CSTC loop: cortex -> caudate -> (GPi / SNr) -> thalamus -> cortex
arrow(ax, (7.2, 5.47), (5.6, 4.13), BLUE, shrink=2)
arrow(ax, (2.8, 5.47), (4.4, 4.13), BLUE, shrink=2)
arrow(ax, (5.9, 3.07), (7.6, 1.83), BLUE, shrink=2)
ax.text(7.05, 2.75, "via GPi / SNr", ha="left", va="center", color=BLUE, fontsize=7.5)
arrow(ax, (8.6, 1.83), (8.3, 5.47), BLUE, rad=0.25, shrink=2)
ax.text(9.55, 3.7, "CSTC\nloop", ha="center", va="center", color=BLUE, weight="bold", fontsize=8)
# Dopamine projections
arrow(ax, (2.4, 1.83), (4.1, 3.07), ORANGE, shrink=2)
arrow(ax, (0.9, 1.83), (1.3, 5.47), ORANGE, dashed=True, rad=-0.15, shrink=2)
ax.text(0.05, 3.7, "mesocortical\ndopamine", ha="left", va="center", color=ORANGE,
        fontsize=7.5, rotation=90)
# dACC <-> OFC cortical exchange
ax.add_patch(FancyArrowPatch(P["dacc"], P["ofc"], arrowstyle="<|-|>", mutation_scale=10,
                             color=EDGE, lw=1.1, shrinkA=60, shrinkB=60, zorder=1))

# Legend
ax.plot([3.5, 4.1], [0.45, 0.45], color=BLUE, lw=1.6)
ax.text(4.2, 0.45, "cortico-striatal loop", va="center", fontsize=7.5, color=INK_2)
ax.plot([6.2, 6.8], [0.45, 0.45], color=ORANGE, lw=1.6)
ax.text(6.9, 0.45, "dopamine", va="center", fontsize=7.5, color=INK_2)

fig.tight_layout(pad=0.2)
for ext in ("pdf", "png"):
    fig.savefig(OUT / f"brain_circuit.{ext}", dpi=300, bbox_inches="tight")
