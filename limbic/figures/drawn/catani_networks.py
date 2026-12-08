"""Node-tract schematic of the three limbic networks of Catani et al. (2013), with the amygdala output
pathway to the BNST and hypothalamus. Medial view, anterior to the left; positions are schematic.
Run: nix-shell tools/shell.nix --run "python figures/drawn/catani_networks.py"
Colours and fonts follow ../anxiety/simulations/style.py."""

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch  # noqa: E402

OUT = Path(__file__).resolve().parent

# Palette of ../anxiety/simulations/style.py.
BLUE = "#2a78d6"
ORANGE = "#eb6834"
VIOLET = "#6250d6"
INK = "#0b0b0b"
INK_2 = "#52514e"
MUTED = "#8a8984"
PAPER = "#f6f5f2"

plt.rcParams.update({"font.size": 8.5, "text.color": INK, "savefig.dpi": 300})

# x: anterior (left) to posterior (right); y: ventral (bottom) to dorsal (top).
NODES = {
    "mPFC": (1.15, 5.0, "Medial\nprefrontal"),
    "CING": (4.6, 5.9, "Cingulate"),
    "PCC": (8.9, 5.3, "Posterior cingulate,\nprecuneus"),
    "OFC": (0.95, 2.7, "Orbitofrontal"),
    "BNST": (3.2, 3.5, "BNST,\nhypothalamus"),
    "AT": (5.7, 3.7, "Anterior\nthalamus"),
    "RSC": (9.1, 3.7, "Retrosplenial"),
    "TP": (1.8, 0.45, "Temporal\npole"),
    "AMY": (3.9, 1.25, "Amygdala"),
    "MB": (5.75, 1.3, "Mammillary\nbodies"),
    "HPC": (7.95, 1.85, "Hippocampus"),
    "PHC": (9.4, 0.4, "Parahippocampal"),
}

# (source, target, colour, curvature, dashed, tract label, label x, label y, horizontal alignment)
EDGES = [
    ("HPC", "MB", BLUE, 0.0, False, "fornix", 6.85, 1.3, "center"),
    ("MB", "AT", BLUE, 0.0, False, "mammillothalamic\ntract", 6.0, 2.5, "left"),
    ("AT", "CING", BLUE, 0.0, False, "anterior thalamic\nprojections", 5.35, 4.85, "left"),
    ("PHC", "RSC", BLUE, 0.15, False, "ventral\ncingulum", 9.55, 2.05, "left"),
    ("RSC", "HPC", BLUE, 0.0, False, "", 0, 0, "center"),
    ("TP", "OFC", ORANGE, 0.0, False, "", 0, 0, "center"),
    ("AMY", "OFC", ORANGE, 0.0, False, "", 0, 0, "center"),
    ("TP", "AMY", ORANGE, 0.0, False, "", 0, 0, "center"),
    ("mPFC", "CING", VIOLET, -0.1, False, "dorsal cingulum", 2.85, 5.95, "center"),
    ("CING", "PCC", VIOLET, -0.08, False, "dorsal cingulum", 6.75, 6.12, "center"),
    ("AMY", "BNST", MUTED, 0.0, True, "stria terminalis,\namygdalofugal\npathway", 3.72, 2.35, "left"),
]
UNCINATE = (1.98, 1.6)   # label placed in the wedge between the two uncinate edges


def size(label):
    lines = label.split("\n")
    return 0.4 + 0.092 * max(len(l) for l in lines), 0.26 + 0.24 * len(lines)


def main():
    fig, ax = plt.subplots(figsize=(7.2, 4.3))
    boxes = {}
    for key, (x, y, label) in NODES.items():
        w, h = size(label)
        box = FancyBboxPatch((x - w / 2, y - h / 2), w, h, boxstyle="round,pad=0.03,rounding_size=0.1",
                             fc=PAPER, ec=MUTED, lw=0.8, zorder=2)
        ax.add_patch(box)
        boxes[key] = box
        ax.text(x, y, label, ha="center", va="center", fontsize=7.5, color=INK, zorder=3, linespacing=1.05)
    for a, b, colour, rad, dashed, label, lx, ly, ha in EDGES:
        ax.add_patch(FancyArrowPatch(NODES[a][:2], NODES[b][:2], patchA=boxes[a], patchB=boxes[b],
                                     connectionstyle=f"arc3,rad={rad}", arrowstyle="-", color=colour, lw=2.0,
                                     linestyle=(0, (3.5, 2.2)) if dashed else "-", shrinkA=1.5, shrinkB=1.5,
                                     zorder=1))
        if label:
            ax.text(lx, ly, label, ha=ha, va="center", fontsize=7, style="italic", linespacing=1.0,
                    color=INK_2 if dashed else colour, zorder=3)
    ax.text(*UNCINATE, "uncinate\nfasciculus", ha="center", va="center", fontsize=7, style="italic",
            color=ORANGE, linespacing=1.0, zorder=3)
    ax.annotate("", xy=(0.2, -0.45), xytext=(1.45, -0.45), arrowprops=dict(arrowstyle="-|>", color=MUTED, lw=0.8))
    ax.text(1.55, -0.45, "anterior", va="center", fontsize=7, color=INK_2)
    handles = [Line2D([], [], color=BLUE, lw=2.0, label="Hippocampal–diencephalic and parahippocampal–retrosplenial"),
               Line2D([], [], color=ORANGE, lw=2.0, label="Temporo-amygdala–orbitofrontal"),
               Line2D([], [], color=VIOLET, lw=2.0, label="Default mode (dorsomedial)"),
               Line2D([], [], color=MUTED, lw=2.0, ls=(0, (3.5, 2.2)), label="Amygdala output")]
    fig.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.5, 0.06), ncol=2, frameon=False,
               fontsize=7.5, handlelength=2.4, columnspacing=1.6)
    ax.set_xlim(0.0, 10.8)
    ax.set_ylim(-0.6, 6.4)
    ax.set_aspect("equal")
    ax.axis("off")
    fig.savefig(OUT / "catani_networks.pdf", bbox_inches="tight")
    fig.savefig(OUT / "catani_networks.png", bbox_inches="tight", dpi=150)
    plt.close(fig)


if __name__ == "__main__":
    main()
