"""Figures of the LaTeX reports, drawn from the result files. Both languages include the same files.

    uv run --no-project --with numpy --with scipy --with matplotlib --with pillow python make_figures.py [name ...]

Writes figures/fig-{networks,circuit,series,methods,maps,splits,adhd}: charts as PDF, brain maps as PNG at 300 dpi.
Names on the command line (e.g. `maps adhd`) limit the run to those figures.

Sources
  networks  report/data.json (network of each parcel)
  circuit   drawn by hand; signs follow network.py and model.py
  series    report/data.json["series"]
  methods   results/prediction.json: mean_r and bootstrap[method].mean_r_ci
  maps      results/prediction_maps.npz: {task}__test, {task}__simulator, {task}__seed; r from prediction.json
  splits    results/prediction.json["other_splits"]
  adhd      results/adhd_maps.npz: all_participants__{task}__welch

Brain maps use the rasters of report/brainviews/brainviews.js (parcel ids and shading of four views of the
inflated fsaverage5 surface). Regions 100-127 have no surface and are drawn as tiles.
"""

import base64
import json
import re
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LinearSegmentedColormap, to_rgb
from matplotlib.lines import Line2D
from matplotlib.patches import Circle, FancyArrowPatch, FancyBboxPatch, Patch, Rectangle
from PIL import Image

HERE = Path(__file__).resolve().parent
OUT = HERE / "figures"
RES = HERE / "results"

plt.rcParams.update({
    "font.family": "DejaVu Sans", "font.size": 8, "axes.linewidth": 0.6, "pdf.fonttype": 42,
    "axes.spines.top": False, "axes.spines.right": False, "xtick.major.width": 0.6, "ytick.major.width": 0.6,
    "savefig.dpi": 300, "figure.dpi": 100,
})

TASKS = ["stopsignal", "taskswitch", "bart", "scap", "pamret"]
TASKSHORT = dict(stopsignal="Stop signal", taskswitch="Task switching", bart="Balloon risk", scap="Working memory",
                 pamret="Memory retrieval")
NET7 = ["Vis", "SomMot", "DorsAttn", "SalVentAttn", "Limbic", "Cont", "Default"]
NETLABEL = dict(Vis="Visual", SomMot="Somatomotor", DorsAttn="Dorsal attention",
                SalVentAttn="Salience / ventral attention", Limbic="Limbic", Cont="Frontoparietal control",
                Default="Default mode")
NETRGB = np.array([[120, 18, 134], [70, 130, 180], [0, 118, 14], [196, 58, 250], [220, 248, 164], [230, 148, 34],
                   [205, 62, 78]]) / 255                      # Yeo et al. 2011 colours
METHOD = dict(                                               # labels as in report/app.js
    simulator="Simulator (full)", sim_excitatory_only="Simulator, no long-range inhibition",
    sim_no_dmn_suppression="Simulator, no default-network suppression", sim_no_subcortex="Simulator, cortex only",
    group_mean="Average of other tasks", structural="Structural spread", distance="Distance from seeds",
    actflow_seeds="Activity flow, seeds only", actflow_full="Activity flow, whole map (reference)",
    ceiling="Split-half agreement (reference)")
C_SIM, C_ABL, C_BASE, C_REF = "#1f4e9c", "#7aa6dc", "#e08a2c", "#9a9da3"
DIVERGING = LinearSegmentedColormap.from_list("bwr_soft", ["#1b4f93", "#2a6fbb", "#ecebe6", "#c8323c", "#8e1822"])
WALL, NODATA, INK = np.array([0.62, 0.63, 0.65]), np.array([0.75, 0.75, 0.76]), "#222222"
SUB_LABELS = ["Acc", "Amy", "Cau", "Hip", "Pal", "Put", "Tha"]
CB_LABELS = ["Vis", "SM", "DA", "SVA", "Lim", "FP", "DM"]


def group_color(m):
    return C_SIM if m == "simulator" else C_ABL if m.startswith("sim_") else C_REF if m in ("ceiling", "actflow_full") \
        else C_BASE


# ------------------------------------------------------------------ brain rasters
def load_views():
    """Four views as (name, ids, shade): ids 0 background, 1-100 parcel, 255 medial wall; shade in 0-1."""
    js = (HERE / "report/brainviews/brainviews.js").read_text()
    start = js.index("var BV = ") + len("var BV = ")
    bv, _ = json.JSONDecoder().raw_decode(js[start:])
    views = []
    for v in bv["views"]:
        pairs = np.frombuffer(base64.b64decode(v["ids"]), np.uint8).reshape(-1, 2)      # (value, run length)
        ids = np.repeat(pairs[:, 0], pairs[:, 1]).reshape(v["h"], v["w"])
        sh = np.frombuffer(base64.b64decode(v["shade"]), np.uint8).reshape(v["sh"], v["sw"])
        shade = np.asarray(Image.fromarray(sh).resize((v["w"], v["h"]), Image.BILINEAR), float) / 255
        views.append((v["name"], ids, shade))
    return views


VIEWS = None


def cortex_image(rgb100, layout="row", highlight=(), scale=3):
    """RGBA image of the four views. rgb100: colour of each of the 100 parcels. highlight: parcels to outline."""
    global VIEWS
    VIEWS = VIEWS or load_views()
    by = {n: (i, s) for n, i, s in VIEWS}
    order = (["left-lateral", "left-medial", "right-medial", "right-lateral"] if layout == "row"
             else ["left-lateral", "right-lateral", "left-medial", "right-medial"])
    hl = np.zeros(256, bool)
    hl[[h + 1 for h in highlight if h < 100]] = True
    tiles = []
    for name in order:
        ids, shade = by[name]
        if scale > 1:                                         # upsample so parcel borders stay sharp in print
            ids = np.repeat(np.repeat(ids, scale, 0), scale, 1)
            shade = np.asarray(Image.fromarray((shade * 255).astype(np.uint8)).resize(
                (ids.shape[1], ids.shape[0]), Image.BILINEAR), float) / 255
        lut = np.ones((256, 3))
        lut[1:101] = rgb100
        lut[255] = WALL
        img = lut[ids] * (0.30 + 0.70 * shade[..., None])
        m = hl[ids]
        if m.any():                                           # dark outline just inside each highlighted parcel
            p = np.pad(ids, 1, mode="edge")
            edge = np.zeros_like(m)
            w = max(1, scale)
            for dy in range(-w, w + 1):
                for dx in range(-w, w + 1):
                    q = np.pad(ids, w, mode="edge")[w + dy:w + dy + ids.shape[0], w + dx:w + dx + ids.shape[1]]
                    edge |= q != ids
            img[m & edge] = 0.05
            del p
        alpha = (ids > 0).astype(float)
        tiles.append(np.dstack([img, alpha]))
    if layout == "row":
        return np.concatenate(tiles, 1)
    return np.concatenate([np.concatenate(tiles[:2], 1), np.concatenate(tiles[2:], 1)], 0)


def show_cortex(ax, rgb100, layout="row", highlight=()):
    ax.imshow(cortex_image(rgb100, layout, highlight), interpolation="antialiased")
    ax.set_axis_off()


def show_tiles(ax, rgb28, highlight=(), fs=5.5, stacked=False):
    """Regions 100-127 as tiles: deep structures and cerebellum, left hemisphere on the upper row."""
    ax.set_axis_off()
    groups = [("Deep structures", 0, SUB_LABELS), ("Cerebellum", 14, CB_LABELS)]
    for g, (title, off, labs) in enumerate(groups):
        x0, y0 = (0, -g * 4.5) if stacked else (g * 8.5, 0)
        for side in range(2):                                 # 0 left, 1 right
            for k in range(7):
                i = off + side * 7 + k
                on = (100 + i) in highlight
                ax.add_patch(Rectangle((x0 + k + 0.04, y0 - side - 0.96), 0.92, 0.92, facecolor=rgb28[i],
                                       edgecolor="#111111" if on else "#8a8a8a", linewidth=1.1 if on else 0.3,
                                       zorder=3 if on else 2))
            ax.text(x0 - 0.2, y0 - side - 0.5, "LR"[side], ha="right", va="center", fontsize=fs, color=INK)
        for k, s in enumerate(labs):
            ax.text(x0 + k + 0.5, y0 - 2.12, s, ha="center", va="top", fontsize=fs, color=INK)
        ax.text(x0 + 3.5, y0 + 0.12, title, ha="center", va="bottom", fontsize=fs + 0.5, color=INK)
    if stacked:
        ax.set_xlim(-0.9, 7.1), ax.set_ylim(-7.7, 1.2)
    else:
        ax.set_xlim(-0.9, 15.6), ax.set_ylim(-3.2, 1.2)


def diverging_rgb(values, vmax):
    v = np.asarray(values, float)
    rgb = DIVERGING(np.clip(0.5 + 0.5 * v / vmax, 0, 1))[:, :3]
    rgb[~np.isfinite(v)] = NODATA
    return rgb


def robust_max(v):
    """98th percentile of the absolute values, the default range of the HTML report's maps."""
    a = np.abs(np.asarray(v, float))
    return float(np.percentile(a[np.isfinite(a)], 98)) or 1.0


def colorbar(fig, rect, left, right, label):
    ax = fig.add_axes(rect)
    ax.imshow(np.linspace(0, 1, 256)[None, :], cmap=DIVERGING, aspect="auto", extent=(-1, 1, 0, 1))
    ax.set_yticks([])
    ax.set_xticks([-1, 0, 1], [left, "0", right])
    ax.tick_params(length=2, labelsize=7)
    for s in ax.spines.values():
        s.set_visible(False)
    ax.set_xlabel(label, fontsize=7, labelpad=2)


def save(fig, name, ext):
    OUT.mkdir(exist_ok=True)
    fig.savefig(OUT / f"{name}.{ext}", dpi=300, facecolor="white")
    plt.close(fig)
    print("wrote", f"figures/{name}.{ext}")


# ------------------------------------------------------------------ figures
def fig_networks():
    D = json.loads((HERE / "report/data.json").read_text())
    net = D["regions"]["net"]
    idx = [NET7.index(n) for n in net[:100]]
    fig = plt.figure(figsize=(7.0, 3.45))
    show_cortex(fig.add_axes([0.0, 0.0, 0.63, 0.93]), NETRGB[idx], layout="grid")
    fig.text(0.155, 0.965, "Left hemisphere", ha="center", va="top", fontsize=8, color=INK)
    fig.text(0.47, 0.965, "Right hemisphere", ha="center", va="top", fontsize=8, color=INK)
    handles = [Patch(facecolor=NETRGB[i], edgecolor="#555555", linewidth=0.4,
                     label=f"{NETLABEL[n]} ({idx.count(i)})") for i, n in enumerate(NET7)]
    fig.legend(handles=handles, loc="upper left", bbox_to_anchor=(0.645, 0.95), frameon=False, fontsize=8,
               title="Cortical network (parcels)", title_fontsize=8, alignment="left", handlelength=1.2)
    rgb28 = np.vstack([np.tile([[0.80, 0.80, 0.81]], (14, 1)), NETRGB, NETRGB])
    show_tiles(fig.add_axes([0.655, 0.03, 0.27, 0.44]), rgb28, fs=6.5, stacked=True)
    save(fig, "fig-networks", "png")


def fig_circuit():
    EXC, INH, GAIN = "#1d7a46", "#c0392b", "#6b3fa0"
    fig, ax = plt.subplots(figsize=(7.0, 4.5))
    ax.set_position([0.005, 0.005, 0.99, 0.99])
    ax.set_xlim(0, 14), ax.set_ylim(0, 9), ax.set_axis_off()

    def box(x, y, w, h, title, fc="#f3f4f6", ta="top"):
        ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.02,rounding_size=0.18", facecolor=fc,
                                    edgecolor="#555b66", linewidth=0.8))
        if ta == "top":
            ax.text(x + w / 2, y + h - 0.14, title, ha="center", va="top", fontsize=8, color=INK)
        else:
            ax.text(x + w / 2, y + h / 2, title, ha="center", va="center", fontsize=8, color=INK)

    def pool(x, y, label, inhibitory=False):
        ax.add_patch(Circle((x, y), 0.38, facecolor="#fbe3df" if inhibitory else "#dff1e5",
                            edgecolor=INH if inhibitory else EXC, linewidth=0.9, zorder=3))
        ax.text(x, y, label, ha="center", va="center", fontsize=7.5, color=INK, zorder=4)

    def arrow(a, b, kind="exc", rad=0.0, label=None, lpos=None, la="center"):
        col = dict(exc=EXC, inh=INH, gain=GAIN)[kind]
        style = "|-|,widthA=0,widthB=3.2" if kind == "inh" else "-|>,head_length=4.5,head_width=2.4"
        ax.add_patch(FancyArrowPatch(a, b, arrowstyle=style, connectionstyle=f"arc3,rad={rad}", color=col,
                                     linewidth=1.25, linestyle=(0, (3, 2)) if kind == "gain" else "-",
                                     shrinkA=1.5, shrinkB=1.5, zorder=5, mutation_scale=1))
        if label:
            ax.text(*lpos, label, ha=la, va="center", fontsize=7.5, color=col, zorder=6)

    # cortex
    box(0.9, 5.6, 4.4, 2.1, "Cortical region (driven by the task)")
    box(8.6, 5.6, 4.4, 2.1, "Another cortical region")
    EA, IA, EB, IB = (2.0, 6.35), (4.2, 6.35), (9.7, 6.35), (11.9, 6.35)
    for e, i in ((EA, IA), (EB, IB)):
        pool(*e, "E"), pool(*i, "I", True)
        arrow((e[0] + 0.38, e[1] + 0.14), (i[0] - 0.38, i[1] + 0.14))
        arrow((i[0] - 0.38, i[1] - 0.14), (e[0] + 0.38, e[1] - 0.14), "inh")
    arrow((0.15, 6.35), (EA[0] - 0.4, EA[1]), label="task\ninput", lpos=(0.42, 6.85))
    arrow((EA[0] + 0.1, EA[1] + 0.4), (EB[0] - 0.1, EB[1] + 0.4), rad=-0.32, label="long-range excitation  G",
          lpos=(6.95, 8.72))
    arrow((EB[0] - 0.3, EB[1] - 0.28), (EA[0] + 0.3, EA[1] - 0.3), rad=-0.16)
    arrow((EA[0] + 0.25, EA[1] + 0.32), (IB[0] - 0.12, IB[1] + 0.4), rad=-0.40)
    ax.text(13.1, 8.35, "onto interneurons:\nfeedforward inhibition λ,\ndefault-network suppression κ", ha="right",
            va="center", fontsize=7, color=EXC)

    # thalamus
    box(5.0, 2.25, 4.0, 2.0, "Thalamus")
    REL, TRN = (5.95, 2.95), (8.05, 2.95)
    pool(*REL, "relay"), pool(*TRN, "retic.", True)
    arrow((TRN[0] - 0.38, TRN[1]), (REL[0] + 0.38, REL[1]), "inh")
    arrow((EA[0] + 0.32, EA[1] - 0.26), (REL[0] - 0.3, REL[1] + 0.3), rad=0.10)
    arrow((REL[0] - 0.12, REL[1] + 0.4), (EA[0] + 0.4, EA[1] - 0.1), rad=0.28)
    arrow((EB[0] - 0.32, EB[1] - 0.26), (TRN[0] + 0.12, TRN[1] + 0.4), rad=0.0, label="reticular\ngating  λ_thal",
          lpos=(9.35, 4.85), la="left")
    arrow((REL[0] + 0.2, REL[1] + 0.36), (EB[0] - 0.4, EB[1] - 0.08), rad=-0.12)

    # basal ganglia
    box(1.8, 2.75, 2.1, 1.0, "Striatum", "#eef1f7", "center")
    box(1.8, 0.55, 2.1, 1.0, "Pallidum", "#eef1f7", "center")
    arrow((2.0, 5.95), (2.0, 3.8), label="w_cs", lpos=(2.5, 4.55))
    arrow((2.85, 2.72), (2.85, 1.6), "inh")
    arrow((3.95, 1.05), (REL[0] - 0.1, REL[1] - 0.4), "inh", rad=0.22)
    arrow((REL[0] - 0.4, REL[1] + 0.02), (3.95, 3.25), rad=0.0)

    # cerebellum
    box(10.4, 2.75, 2.6, 1.0, "Cerebellum", "#eef1f7", "center")
    arrow((11.3, 5.95), (11.3, 3.8), rad=0.0)
    arrow((12.1, 3.8), (EB[0] + 0.9, EB[1] - 0.42), rad=0.0, label="w_cb", lpos=(12.55, 4.75))

    # gain systems
    ax.text(6.95, 7.45, "Global gain  g\n(noradrenaline)", ha="center", va="center", fontsize=7.5, color=GAIN,
            bbox=dict(boxstyle="round,pad=0.3", facecolor="#f1ebf8", edgecolor=GAIN, linewidth=0.8))
    arrow((5.95, 7.3), (5.35, 7.0), "gain")
    arrow((7.95, 7.3), (8.55, 7.0), "gain")
    arrow((6.95, 6.95), (6.95, 4.3), "gain")
    ax.text(6.95, 5.45, "all regions", ha="center", va="center", fontsize=6.5, color=GAIN,
            bbox=dict(facecolor="white", edgecolor="none", pad=1))
    ax.text(0.85, 2.0, "Striatal gain\ng_str\n(dopamine)", ha="center", va="center", fontsize=7.5, color=GAIN,
            bbox=dict(boxstyle="round,pad=0.3", facecolor="#f1ebf8", edgecolor=GAIN, linewidth=0.8))
    arrow((1.05, 2.62), (1.8, 3.2), "gain", rad=-0.2)

    handles = [Line2D([], [], color=EXC, lw=1.3, marker=">", markersize=4, markevery=[1], label="excitatory"),
               Line2D([], [], color=INH, lw=1.3, marker="|", markersize=7, markevery=[1], label="inhibitory"),
               Line2D([], [], color=GAIN, lw=1.3, ls=(0, (3, 2)), label="gain (slope of the response curve)")]
    for h in handles[:2]:
        h.set_data([0, 1], [0, 0])
    ax.legend(handles=handles, loc="lower right", bbox_to_anchor=(0.995, 0.02), frameon=True, fontsize=7.5,
              edgecolor="#c9ccd2", handlelength=2.6)
    ax.text(10.4, 2.25, "E excitatory pool, I inhibitory pool", fontsize=6.5, color=INK, ha="left", va="center")
    save(fig, "fig-circuit", "pdf")


def region_label(name):
    """Readable name of a region: '7Networks_LH_DorsAttn_Post_4' -> 'Dorsal attention parcel, left'."""
    m = re.match(r"7Networks_([LR])H_([A-Za-z]+)_", name)
    if m:
        return f"{NETLABEL[m.group(2)]} parcel, {'left' if m.group(1) == 'L' else 'right'}"
    deep = dict(accumb="Accumbens", amyg="Amygdala", caud="Caudate", hippo="Hippocampus", pal="Pallidum",
                put="Putamen", thal="Thalamus")
    if name[1:] in deep:
        return f"{deep[name[1:]]}, {'left' if name[0] == 'L' else 'right'}"
    return name.replace("_", " ")


def fig_series():
    s = json.loads((HERE / "report/data.json").read_text())["series"]
    t, box = np.array(s["t"]), np.array(s["box"]) > 0
    edges = np.flatnonzero(np.diff(np.r_[0, box.astype(int), 0]))
    step = t[1] - t[0]
    bands = [(t[a], t[b - 1] + step) for a, b in zip(edges[::2], edges[1::2])]
    role = ["driven", "not driven", "not driven"]
    names = [region_label(n) for n in s["regions"]]
    cols = ["#c8323c", "#2a6fbb", "#3a9a5b"]
    fig, axes = plt.subplots(2, 1, figsize=(7.0, 3.9), sharex=True)
    for ax, key, ylab in ((axes[0], "E", "Neural activity change"), (axes[1], "bold", "BOLD signal change (%)")):
        for a, b in bands:
            ax.axvspan(a, b, color="#000000", alpha=0.08, linewidth=0)
        ax.axhline(0, color="#888888", linewidth=0.5)
        for y, c, n, r in zip(s[key], cols, names, role):
            ax.plot(t, y, color=c, linewidth=1.1, label=f"{n} ({r})" if r not in n.lower() else n)
        ax.set_ylabel(ylab)
        ax.margins(x=0)
    axes[1].set_xlabel("Time (s)")
    h, lab = axes[0].get_legend_handles_labels()
    h.append(Patch(facecolor="#000000", alpha=0.12, linewidth=0)), lab.append("trial on")
    fig.legend(h, lab, loc="upper center", ncol=2, frameon=False, fontsize=7.5, bbox_to_anchor=(0.5, 1.0))
    fig.tight_layout(rect=(0, 0, 1, 0.9), h_pad=0.6)
    save(fig, "fig-series", "pdf")


def fig_methods():
    P = json.loads((RES / "prediction.json").read_text())
    order = ["ceiling", "actflow_full", "group_mean", "simulator", "sim_excitatory_only", "sim_no_dmn_suppression",
             "sim_no_subcortex", "structural", "actflow_seeds", "distance"]
    order = [m for m in order if m in P["mean_r"]]
    fig, ax = plt.subplots(figsize=(7.0, 0.36 * len(order) + 1.0))
    y = np.arange(len(order))[::-1]
    for yi, m in zip(y, order):
        v, (lo, hi) = P["mean_r"][m], P["bootstrap"][m]["mean_r_ci"]
        ax.barh(yi, v, height=0.62, color=group_color(m), zorder=2)
        ax.plot([lo, hi], [yi, yi], color="#111111", linewidth=1.0, zorder=3)
        ax.plot([lo, lo, hi, hi], [yi - 0.13, yi + 0.13, yi - 0.13, yi + 0.13], " ", zorder=3)
        for x in (lo, hi):
            ax.plot([x, x], [yi - 0.14, yi + 0.14], color="#111111", linewidth=1.0, zorder=3)
        ax.text(max(v, hi) + 0.015, yi, f"{v:.2f}", va="center", ha="left", fontsize=7.5, color=INK)
    ax.set_yticks(y, [METHOD[m] for m in order])
    for lab, m in zip(ax.get_yticklabels(), order):
        lab.set_fontweight("bold" if m == "simulator" else "normal")
    ax.set_xlim(0, 1), ax.set_ylim(-0.6, len(order) - 0.4)
    ax.set_xlabel("Mean correlation with held-out maps")
    ax.xaxis.grid(True, color="#dddddd", linewidth=0.5, zorder=0)
    ax.set_axisbelow(True)
    ax.tick_params(axis="y", length=0)
    handles = [Patch(color=C_SIM, label="Simulator"), Patch(color=C_ABL, label="Simulator with a part removed"),
               Patch(color=C_BASE, label="Baselines with the same input"),
               Patch(color=C_REF, label="References that see more")]
    ax.legend(handles=handles, loc="lower right", frameon=False, fontsize=7.5)
    fig.tight_layout()
    save(fig, "fig-methods", "pdf")


def fig_maps():
    z = np.load(RES / "prediction_maps.npz")
    P = json.loads((RES / "prediction.json").read_text())
    rows = len(TASKS)
    fig = plt.figure(figsize=(7.0, 1.30 * rows + 0.95))
    H = fig.get_figheight()
    top, rh = 1 - 0.30 / H, 1.30 / H
    cols = [(0.045, "Measured (test half)"), (0.53, "Simulator (predicted)")]
    cw = 0.465
    for x0, title in cols:
        fig.text(x0 + cw / 2, 1 - 0.06 / H, title, ha="center", va="top", fontsize=9, color=INK, fontweight="bold")
    for r, task in enumerate(TASKS):
        y0 = top - (r + 1) * rh
        seeds = list(np.flatnonzero(z[f"{task}__seed"] > 0))
        fig.text(0.012, y0 + rh * 0.62, TASKSHORT[task], rotation=90, ha="center", va="center", fontsize=8.5,
                 color=INK)
        for (x0, _), key in zip(cols, ("test", "simulator")):
            v = z[f"{task}__{key}"]
            rgb = diverging_rgb(v, robust_max(v))
            show_cortex(fig.add_axes([x0, y0 + rh * 0.37, cw, rh * 0.63]), rgb[:100], highlight=seeds)
            show_tiles(fig.add_axes([x0 + 0.02, y0 + rh * 0.04, cw - 0.09, rh * 0.33]), rgb[100:], highlight=seeds, fs=5)
        rr = P["per_task"][task]["simulator"]["r"]
        fig.text(0.998, y0 + rh * 0.20, f"r = {rr:.2f}".replace("-", "−"), ha="right", va="center", fontsize=7.5,
                 color=INK)
    colorbar(fig, [0.36, 0.42 / H, 0.28, 0.09 / H], "below baseline", "above baseline",
             "each map scaled to its own range; driven regions outlined in black")
    save(fig, "fig-maps", "png")


def fig_splits():
    P = json.loads((RES / "prediction.json").read_text())
    sp = P.get("other_splits") or []
    ms = ["simulator", "group_mean", "structural", "sim_excitatory_only", "sim_no_dmn_suppression", "sim_no_subcortex",
          "actflow_seeds", "distance"]
    ms = [m for m in ms if sp and m in sp[0]]
    fig, ax = plt.subplots(figsize=(7.0, 0.36 * len(ms) + 1.05))
    y = np.arange(len(ms))[::-1]
    rng = np.random.default_rng(0)
    for yi, m in zip(y, ms):
        a = np.array([s[m] for s in sp])
        ax.scatter(a, yi + rng.uniform(-0.16, 0.16, len(a)), s=16, color=group_color(m), alpha=0.85, linewidth=0,
                   zorder=3)
        ax.plot([a.mean()] * 2, [yi - 0.32, yi + 0.32], color="#111111", linewidth=1.3, zorder=4)
        ax.scatter([P["mean_r"][m]], [yi], marker="D", s=26, facecolor="none", edgecolor="#111111", linewidth=0.9,
                   zorder=5)
    ax.set_yticks(y, [METHOD[m] for m in ms])
    for lab, m in zip(ax.get_yticklabels(), ms):
        lab.set_fontweight("bold" if m == "simulator" else "normal")
    ax.set_ylim(-0.6, len(ms) - 0.4)
    lo = min(0.0, min(s[m] for s in sp for m in ms) - 0.03) if sp else 0
    ax.set_xlim(lo, max(0.6, max(s[m] for s in sp for m in ms) + 0.03) if sp else 1)
    ax.set_xlabel("Mean correlation with held-out maps")
    ax.xaxis.grid(True, color="#dddddd", linewidth=0.5, zorder=0)
    ax.set_axisbelow(True)
    ax.tick_params(axis="y", length=0)
    handles = [Line2D([], [], marker="o", ls="", color="#666666", markersize=4, label=f"one of {len(sp)} other splits"),
               Line2D([], [], marker="|", ls="", color="#111111", markersize=10, markeredgewidth=1.3,
                      label="their mean"),
               Line2D([], [], marker="D", ls="", markerfacecolor="none", color="#111111", markersize=5,
                      label="primary split")]
    ax.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.5, 1.0 + 0.5 / fig.get_figheight()), ncol=3,
              frameon=False, fontsize=7.5)
    fig.tight_layout()
    save(fig, "fig-splits", "pdf")


def fig_adhd():
    z = np.load(RES / "adhd_maps.npz")
    vmax = 3.5                                                # fixed range, as in the HTML report
    rows = len(TASKS)
    rh = 1.08
    fig = plt.figure(figsize=(7.0, rh * rows + 0.62))
    H = fig.get_figheight()
    for r, task in enumerate(TASKS):
        y0 = 1 - (r + 1) * rh / H - 0.04 / H
        rgb = diverging_rgb(z[f"all_participants__{task}__welch"], vmax)
        fig.text(0.012, y0 + rh / H / 2, TASKSHORT[task], rotation=90, ha="center", va="center", fontsize=8.5,
                 color=INK)
        show_cortex(fig.add_axes([0.03, y0, 0.745, rh / H * 0.98]), rgb[:100])
        show_tiles(fig.add_axes([0.782, y0 + rh / H * 0.03, 0.215, rh / H * 0.94]), rgb[100:], stacked=True)
    colorbar(fig, [0.265, 0.36 / H, 0.28, 0.09 / H], f"−{vmax:g}", f"+{vmax:g}",
             "ADHD minus control, Welch t per region")
    save(fig, "fig-adhd", "png")


FIGURES = dict(networks=fig_networks, circuit=fig_circuit, series=fig_series, methods=fig_methods, maps=fig_maps,
               splits=fig_splits, adhd=fig_adhd)

if __name__ == "__main__":
    wanted = [a for a in sys.argv[1:] if not a.startswith("-")] or list(FIGURES)
    for name in wanted:
        FIGURES[name]()
