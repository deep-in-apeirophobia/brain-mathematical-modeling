"""Draw the report figures from results/*.json and results/leadlag_*.npy into figures/report_*.pdf.

    cd Schizophrenia-revised && ./py tools/make_figures.py

Real data only; nothing here is simulated and nothing is per person (every point is a cohort mean, a regression
coefficient or a region-level group average).

    report_gain      gain over own history, AR(2), for every model, COBRE and UCLA side by side
    report_forest    the pre-specified claims H1 to H6 as R2 differences in the three analyses
    report_leadlag   lag score by network block in both cohorts; the 100 regional lag scores, COBRE against UCLA
    report_groups    patient against control forecastability: group means and unadjusted / adjusted differences

Intervals in report_gain and report_forest are the 95% bootstrap intervals over people stored in the result
files. Bars in the right panel of report_groups are the coefficient +/- 1.96 standard errors, with the standard
error taken as coefficient / t from the result file; the tests in the text are permutation tests.
"""

import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parent.parent
RES, FIG = ROOT / "results", ROOT / "figures"
C_COBRE, C_UCLA, C_TRANSFER = "#1f5a8a", "#b5541c", "#6d6d6d"
C_PAT, C_CON = "#a33a3a", "#3a6ea3"
BLOCKS = ["VIS", "SMN", "DAN", "SAL", "LIM", "FPN", "DMN"]
BLOCK_COL = dict(VIS="#7b3294", SMN="#2c7fb8", DAN="#1b9e77", SAL="#d95f8c", LIM="#b8a03c", FPN="#e6842a",
                 DMN="#c0392b")

plt.rcParams.update({"font.size": 8.5, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.titlesize": 9.5, "axes.labelsize": 8.5, "legend.frameon": False,
                     "pdf.fonttype": 42, "font.family": "DejaVu Sans"})


def load(name):
    return json.loads((RES / f"{name}.json").read_text())


def point(ax, y, d, color, filled=True, label=None, marker="o"):
    ax.errorbar(d["mean"], y, xerr=[[d["mean"] - d["lo"]], [d["hi"] - d["mean"]]], fmt=marker, ms=4.5, color=color,
                mfc=color if filled else "white", capsize=2, lw=1.1, label=label)


def save(fig, name):
    FIG.mkdir(exist_ok=True)
    fig.savefig(FIG / f"{name}.pdf", bbox_inches="tight")
    fig.savefig(FIG / f"{name}.png", bbox_inches="tight", dpi=200)
    plt.close(fig)
    print("wrote", name)


# ---------------------------------------------------------------------- 1. gain over own history
def fig_gain(cb, cx, uc, tr):
    rows = [("gs", "AR + global signal"), ("pc1", "AR + 1 comp."), ("pc3", "AR + 3 comp."), ("pc5", "AR + 5 comp."),
            ("pc10", "AR + 10 comp."), ("pc20", "AR + 20 comp."), ("pc40", "AR + 40 comp."),
            ("near", "AR + near (< 40 mm)"), ("far", "AR + far (> 40 mm)"), ("sep_tuned", "Pooled (tuned)"),
            ("var2", "VAR(2)"), ("var_tuned", "VAR(2) (tuned)")]
    fig, axes = plt.subplots(1, 2, figsize=(7.4, 3.9), sharey=True)
    off = 0.17
    for k, (key, _) in enumerate(rows):
        y = len(rows) - 1 - k
        point(axes[0], y + off, cx["h1"]["gain_over_ar2"][key], C_COBRE, True, "100 cortical regions" if k == 0 else None)
        point(axes[0], y - off, cb["h1"]["gain_over_ar2"][key], C_COBRE, False, "114 regions" if k == 0 else None, "s")
        point(axes[1], y + off, uc["h1"]["gain_over_ar2"][key], C_UCLA, True, "within UCLA (5 folds)" if k == 0 else None)
        if key in tr["gain_over_ar2"]:
            point(axes[1], y - off, tr["gain_over_ar2"][key]["all"], C_TRANSFER, False,
                  "transfer (fitted on COBRE)" if key == "gs" else None, "s")
    for ax, title in zip(axes, ("COBRE", "UCLA CNP")):
        ax.axvline(0, color="k", lw=0.6)
        ax.set_title(title)
        ax.set_xlabel("Gain in held-out $R^2$ over AR(2), 2 s ahead")
        ax.set_xlim(left=-0.002)
        ax.grid(axis="x", lw=0.3, alpha=0.5)
        ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.17), ncol=2, fontsize=7.5, columnspacing=1.2)
    axes[0].set_yticks(range(len(rows)))
    axes[0].set_yticklabels([lab for _, lab in rows][::-1])
    fig.tight_layout()
    save(fig, "report_gain")


# ---------------------------------------------------------------------- 2. replication forest
def fig_forest(cx, uc, tr):
    g = lambda d, k: d["h1"]["gain_over_ar2"][k]
    tg = lambda k: tr["gain_over_ar2"][k]["all"]
    gsr = lambda d: d["global_signal_regressed"]["gain_over_ar2"]["var2"]
    ll = lambda d: d["lead_lag"]["var"]["forward_minus_symmetric"]
    rows = [  # label, COBRE cortex, UCLA transfer, UCLA within
        ("H1  VAR(2) minus AR(2)", g(cx, "var2"), tg("var2"), g(uc, "var2")),
        ("H2  AR + global signal minus AR(2)", g(cx, "gs"), tg("gs"), g(uc, "gs")),
        ("H2  as H1, global signal regressed out", gsr(cx), None, gsr(uc)),
        ("H3  VAR (tuned) minus pooled", cx["h1"]["var_tuned_minus_sep_tuned"], tr["var_tuned_minus_sep_tuned"],
         uc["h1"]["var_tuned_minus_sep_tuned"]),
        ("H3  VAR (tuned) minus components", cx["h1"]["var_tuned_minus_pc_tuned"], tr["var_tuned_minus_pc20"],
         uc["h1"]["var_tuned_minus_pc_tuned"]),
        ("H4  AR(6) + 20 comp. minus AR(6)", cx["long_history"]["shared_gain_at_order"]["6"], None,
         uc["long_history"]["shared_gain_at_order"]["6"]),
        ("H5  AR + far minus AR(2)", g(cx, "far"), None, g(uc, "far")),
        ("H5  AR + near minus AR(2)", g(cx, "near"), None, g(uc, "near")),
        ("H6  forward minus direction-blind VAR", ll(cx), tr["lead_lag_gain"]["all"], ll(uc)),
    ]
    fig, ax = plt.subplots(figsize=(7.2, 4.1))
    n = len(rows)
    for k, (lab, a, b, c) in enumerate(rows):
        y = n - 1 - k
        point(ax, y + 0.24, a, C_COBRE, True, "COBRE (cortex, 5 folds)" if k == 0 else None)
        if b is not None:
            point(ax, y, b, C_TRANSFER, False, "UCLA, transfer (fitted on COBRE)" if k == 0 else None, "s")
        point(ax, y - 0.24, c, C_UCLA, True, "UCLA, within (5 folds)" if k == 0 else None, "D")
        if k and lab[:2] != rows[k - 1][0][:2]:
            ax.axhline(y + 0.5, color="0.8", lw=0.5)
    ax.axvline(0, color="k", lw=0.7)
    ax.axvspan(-cx["tie_margin"], cx["tie_margin"], color="0.88", zorder=0, lw=0)
    ax.set_yticks(range(n))
    ax.set_yticklabels([r[0] for r in rows][::-1])
    for t in ax.get_yticklabels():
        t.set_ha("left")
    ax.tick_params(axis="y", pad=198, length=0)
    ax.set_ylim(-0.6, n - 0.4)
    ax.set_xlabel("Difference in held-out $R^2$ (95% bootstrap interval over people)")
    ax.grid(axis="x", lw=0.3, alpha=0.5)
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.13), ncol=3, fontsize=7.5, columnspacing=1.2)
    fig.tight_layout()
    save(fig, "report_forest")


# ---------------------------------------------------------------------- 3. lead-lag pattern
def fig_leadlag(cx, uc, rp):
    a, b = np.load(RES / "leadlag_cobre100.npy"), np.load(RES / "leadlag_ucla.npy")
    la, lb = a.mean(1), b.mean(1)          # lag score of a region, as in controls.py and replicate.py
    try:
        import sys
        sys.path.insert(0, str(ROOT))
        import core
        block = core.atlas()["block"][:len(la)]
    except Exception:                       # the atlas file is not in git; fall back to one colour
        block = None
    fig, axes = plt.subplots(1, 2, figsize=(7.4, 3.5), gridspec_kw=dict(width_ratios=[1.15, 1]))
    ax = axes[0]
    sa, sb = cx["lead_lag"]["pattern"]["lag_score_by_block"], uc["lead_lag"]["pattern"]["lag_score_by_block"]
    x = np.arange(len(BLOCKS))
    ax.bar(x - 0.2, [sa[k] for k in BLOCKS], 0.4, color=C_COBRE, label="COBRE")
    ax.bar(x + 0.2, [sb[k] for k in BLOCKS], 0.4, color=C_UCLA, label="UCLA CNP")
    ax.axhline(0, color="k", lw=0.6)
    ax.set_xticks(x)
    ax.set_xticklabels(BLOCKS)
    ax.set_ylabel("Mean lag score (negative: leads, positive: follows)")
    ax.set_title("Lag score by network")
    ax.legend(loc="upper center")
    ax = axes[1]
    if block is None:
        ax.scatter(la, lb, s=12, color="0.3")
    else:
        for k in BLOCKS:
            m = block == k
            ax.scatter(la[m], lb[m], s=13, color=BLOCK_COL[k], label=k, alpha=0.9, lw=0)
        ax.legend(fontsize=6.5, ncol=2, loc="upper left", handletextpad=0.1, columnspacing=0.6)
    lim = 1.08 * max(np.abs(la).max(), np.abs(lb).max())
    ax.plot([-lim, lim], [-lim, lim], color="0.6", lw=0.6, ls="--")
    ax.axhline(0, color="k", lw=0.4)
    ax.axvline(0, color="k", lw=0.4)
    ax.set_xlim(-lim, lim)
    ax.set_ylim(-lim, lim)
    ax.set_aspect("equal")
    ax.set_xlabel("Lag score, COBRE")
    ax.set_ylabel("Lag score, UCLA CNP")
    ax.set_title(f"100 cortical regions (r = {rp['pattern']['lag_score_r']:.2f})")
    fig.tight_layout()
    save(fig, "report_leadlag")


# ---------------------------------------------------------------------- 4. patients against controls
def fig_groups(cx, uc, tr):
    fig, axes = plt.subplots(1, 2, figsize=(7.4, 3.6), gridspec_kw=dict(width_ratios=[1.1, 1.25]))
    ax = axes[0]
    ws = uc["person_level"]["r2_ar2"]["within_stratum"]
    scan = sorted(ws)
    m = [("COBRE", cx["h1"]["models"]["ar2"]), ("UCLA", uc["h1"]["models"]["ar2"])]
    m += [(f"UCLA\nscan. {'AB'[i]}", ws[s]) for i, s in enumerate(scan)]
    m[1] = ("UCLA\nall", m[1][1])
    x = np.arange(len(m))
    ax.bar(x - 0.2, [d["patient"] for _, d in m], 0.4, color=C_PAT, label="Patients")
    ax.bar(x + 0.2, [d["control"] for _, d in m], 0.4, color=C_CON, label="Controls")
    ax.set_xticks(x)
    ax.set_xticklabels([k for k, _ in m])
    ax.set_ylabel("Mean held-out $R^2$ of AR(2)")
    ax.set_title("Forecastability by group")
    ax.legend(loc="upper right", fontsize=7.5)
    ax.set_ylim(0, 1.25 * max(d["control"] for _, d in m))

    ax = axes[1]
    pc, pu = cx["person_level"]["r2_ar2"], uc["person_level"]["r2_ar2"]
    pt = tr["group_tests"]["r2_ar2"]
    rows = [("COBRE", pc["unadjusted"], pc["adjusted"], pc["adjusted_plus_gs"]),
            ("UCLA, transfer", pt["unadjusted"], pt["adjusted"], None),
            ("UCLA, within", pu["unadjusted"], pu["adjusted"], pu["adjusted_plus_gs"]),
            ("UCLA scanner A", None, ws[scan[0]], None),
            ("UCLA scanner B", None, ws[scan[1]], None)]
    kinds = [("Unadjusted", "o", "0.15", True), ("Adjusted", "s", "0.15", False),
             ("Adjusted + global-signal amplitude", "D", "0.55", True)]
    n = len(rows)
    for k, row in enumerate(rows):
        y = n - 1 - k
        for j, (d, (lab, mk, col, filled)) in enumerate(zip(row[1:], kinds)):
            if d is None:
                continue
            se = abs(d["beta"] / d["t"])
            ax.errorbar(d["beta"], y + 0.25 - 0.25 * j, xerr=1.96 * se, fmt=mk, ms=4.5, color=col,
                        mfc=col if filled else "white", capsize=2, lw=1.1)
    for lab, mk, col, filled in kinds:
        ax.plot([], [], mk, ms=4.5, color=col, mfc=col if filled else "white", label=lab)
    ax.axvline(0, color="k", lw=0.7)
    ax.set_yticks(range(n))
    ax.set_yticklabels([r[0] for r in rows][::-1])
    ax.set_ylim(-0.6, n - 0.3)
    ax.set_xlabel("Patients minus controls, AR(2) $R^2$ ($\\pm$1.96 s.e.)")
    ax.set_xticks([-0.12, -0.08, -0.04, 0])
    ax.set_title("Group difference")
    ax.grid(axis="x", lw=0.3, alpha=0.5)
    ax.legend(loc="upper center", bbox_to_anchor=(0.4, -0.16), ncol=3, fontsize=7, columnspacing=0.8, handletextpad=0.2)
    fig.tight_layout()
    save(fig, "report_groups")


def main():
    cb, cx, uc, rp = load("controls_cobre"), load("controls_cobre100"), load("controls_ucla"), load("replication_ucla")
    fig_gain(cb, cx, uc, rp["transfer"])
    fig_forest(cx, uc, rp["transfer"])
    fig_leadlag(cx, uc, rp)
    fig_groups(cx, uc, rp["transfer"])


if __name__ == "__main__":
    main()
