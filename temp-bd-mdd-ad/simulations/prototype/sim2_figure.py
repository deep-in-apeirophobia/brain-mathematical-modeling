"""Figure for Simulation 2 from saved results (U1, its sensitivity configurations, post-hoc mediation and U1.1).

Usage: nix-shell --run "python prototype/sim2_figure.py"
"""

import json
import sys
from pathlib import Path

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent

import numpy as np  # noqa: E402
import matplotlib  # noqa: E402

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

R = HERE / "results"
DAYS = 15 * 365


def load(name):
    p = R / name
    return json.loads(p.read_text()) if p.exists() else None


def categories(subj):
    """Counts with depressive episodes of any polarity (BD-like subjects included)."""
    c = dict(none=0, AD_noMDE=0, MDE_noAD=0, AD_first=0, MDE_first=0, same_day=0, BD_like=0)
    for s in subj:
        a, d = s["AD"], s["MDE"]
        c["BD_like"] += s["MAN"] is not None
        if a is None and d is None:
            c["none"] += 1
        elif a is not None and d is None:
            c["AD_noMDE"] += 1
        elif a is None:
            c["MDE_noAD"] += 1
        elif a < d:
            c["AD_first"] += 1
        elif d < a:
            c["MDE_first"] += 1
        else:
            c["same_day"] += 1
    return c


def main():
    plt.rcParams.update({"font.size": 10})
    S = load("sim2_summary.json")["summary"]
    subj = load("sim2_subjects_primary.json")
    keep = load("sim2_examples.json")
    med = load("sim2_mediation_posthoc.json")
    subj11 = load("sim2_U1.1_subjects_primary.json")
    med11 = load("sim2_U1.1_mediation_posthoc.json")
    P = json.loads((HERE / "frozen_params.json").read_text())
    fig, ax = plt.subplots(2, 3, figsize=(16, 9.5))

    # (a) outcome categories, U1 and U1.1
    a = ax[0, 0]
    labels = ["no readout", "AD, no MDE", "MDE, no AD", "AD first", "MDE first", "same day", "BD-like (any)"]
    keys = ["none", "AD_noMDE", "MDE_noAD", "AD_first", "MDE_first", "same_day", "BD_like"]
    c1 = categories(subj)
    x = np.arange(len(keys))
    w = 0.4 if subj11 else 0.8
    a.bar(x - (w / 2 if subj11 else 0), [c1[k] / len(subj) * 100 for k in keys], w, color="0.3", label="U1")
    for i, k in enumerate(keys):
        a.text(i - (w / 2 if subj11 else 0), c1[k] / len(subj) * 100, str(c1[k]), ha="center", va="bottom", fontsize=7)
    if subj11:
        c2 = categories(subj11)
        a.bar(x + w / 2, [c2[k] / len(subj11) * 100 for k in keys], w, color="C1", label="U1.1 (post-hoc, η × 3)")
        for i, k in enumerate(keys):
            a.text(i + w / 2, c2[k] / len(subj11) * 100, str(c2[k]), ha="center", va="bottom", fontsize=7, color="C1")
    a.set_xticks(x, labels, rotation=30, ha="right")
    a.set_ylabel("% of 1000 subjects over 15 years")
    a.set_title("(a) outcomes (MDE of either polarity;\nBD-like counted separately as well)")
    a.legend(fontsize=8)

    # (b) lag distribution
    a = ax[0, 1]
    for sj, col, lab in [(subj, "0.3", "U1"), (subj11, "C1", "U1.1")]:
        if not sj:
            continue
        lag = np.array([(s["MDE"] - s["AD"]) / 365 for s in sj if s["AD"] is not None and s["MDE"] is not None])
        a.hist(lag, bins=np.arange(-15, 15.5, 0.5), color=col, alpha=0.7, label=f"{lab} (n = {len(lag)})")
    a.axvline(0, color="k", lw=0.8)
    a.set_xlabel("first depressive episode minus AD onset (years)")
    a.set_ylabel("subjects with both")
    a.set_title("(b) onset lag (positive: AD first)")
    a.legend(fontsize=8)

    # (c) ordering across configurations
    a = ax[0, 2]
    names = list(S)
    pa = [S[k]["P_AD_first_given_both"] for k in names]
    nb = [S[k]["both"] for k in names]
    a.barh(range(len(names)), pa, color="C2")
    for i, (v, nn) in enumerate(zip(pa, nb)):
        a.text(v + 0.01, i, f"n = {nn}", va="center", fontsize=8)
    a.axvline(0.5, color="k", ls=":", lw=1)
    a.set_yticks(range(len(names)), names, fontsize=8)
    a.set_xlim(0, 1)
    a.set_xlabel("P(AD first | AD and unipolar MDD); ties count as not first")
    a.set_title("(c) order of onset vs time scales\nand fold placement (U1)")

    # (d) post-hoc mediation
    a = ax[1, 0]
    arms = ["control (replay)", "clamp excess threat output", "restore reward exposure", "both"]
    short = ["control", "cap N", "restore\nreward", "both"]
    for off, mm, col, lab in [(-0.2, med, "0.3", "U1"), (0.2, med11, "C1", "U1.1")]:
        if not mm or not mm.get("n_matched"):
            continue
        pv = np.array([mm[k]["P_MDE_after"] for k in arms])
        ci = np.array([mm[k]["CI"] for k in arms])
        a.bar(np.arange(4) + off, pv, 0.4, yerr=[pv - ci[:, 0], ci[:, 1] - pv], color=col, capsize=3,
              label=f"{lab} (n = {mm['n_matched']})")
    a.set_xticks(range(4), short)
    a.set_ylim(0, 1.05)
    a.set_ylabel("P(depressive episode after AD onset)")
    a.set_title("(d) post-hoc mediation: replays from AD onset\n(pre-registered version matched no subject)")
    a.legend(fontsize=8)

    # (e) example subjects
    a = ax[1, 1]
    t = np.arange(DAYS) / 365.0
    shown = 0
    for b in range(len(keep["N"])):
        if shown >= 3:
            break
        if subj[b]["AD"] is None and subj[b]["MDE"] is None:
            continue
        off = shown * 1.2
        a.plot(t, np.array(keep["N"][b]) + off, color="C0", lw=0.7, label="threat N" if shown == 0 else None)
        a.plot(t, np.array(keep["S"][b]) * 0.5 + off, color="C3", lw=0.7, label="sgACC S (× 0.5)" if shown == 0 else None)
        a.fill_between(t, off, off + np.minimum(np.array(keep["chronic"][b]), 1.0) * 0.3, color="0.75",
                       label="chronic stress u_c (× 0.3)" if shown == 0 else None)
        a.axhline(P["readout"]["theta_N"] + off, color="C0", ls=":", lw=0.7)
        shown += 1
    a.set_xlabel("years")
    a.set_ylabel("rate (subjects offset by 1.2)")
    a.set_title("(e) example U1 subjects (dotted: θ_N)")
    a.legend(fontsize=7, loc="upper right")

    # (f) incidence by configuration, %
    a = ax[1, 2]
    x = np.arange(len(names))
    a.bar(x - 0.2, [S[k]["AD"] / S[k]["n"] * 100 for k in names], 0.4, label="AD", color="C0")
    a.bar(x + 0.2, [S[k]["MDD"] / S[k]["n"] * 100 for k in names], 0.4, label="unipolar MDD", color="C3")
    a.set_xticks(x, names, rotation=40, ha="right", fontsize=8)
    a.set_ylabel("% of subjects over 15 years")
    a.set_title("(f) 15-year incidence by configuration (U1)")
    a.legend(fontsize=8)
    fig.suptitle("Simulation 2: virtual population, 15 years (U1: 1000 subjects primary, 500 per sensitivity run)",
                 fontsize=12)
    fig.tight_layout()
    fig.savefig(HERE / "figures" / "sim2_population.png", dpi=130)


if __name__ == "__main__":
    main()
