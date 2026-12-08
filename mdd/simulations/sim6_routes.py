"""Simulation 6: which route carries the effect of dlPFC engagement in the negative state."""

import numpy as np

import style
import wc_mdd as m
from sim4_treatments import coupled

N = 100
T_ON, T_OFF = 10.0, 13.0
READ = ["ACC", "mPFC", "HPC", "AMY"]
A = m.IDX


def cut(p):
    p = m.copy(p)
    p["V"][A["mPFC"], A["dlPFC"]] = 0.0
    return p


def effect(p):
    """Change in activity caused by a 3 s dlPFC input: runs with and without it share one noise sequence."""
    runs = []
    for engaged in (False, True):
        proto = m.event(m.Protocol(T_OFF), 1.0).switch(T_ON - 2.0, p)
        if engaged:
            proto.pulse("dlPFC", T_ON, T_OFF, 1.0)
        t, E, _ = m.simulate(m.mdd(), proto, n=N, seed=60, record_every=40)
        runs.append(E)
    trapped = m.window(t, runs[0], T_ON - 1.0, T_ON, "ACC") > m.UP
    return {r: float((m.window(t, runs[1], T_ON + 1.0, T_OFF, r) - m.window(t, runs[0], T_ON + 1.0, T_OFF, r))[trapped].mean())
            for r in READ + ["dlPFC"]}


def main():
    strong = coupled(2.5, restore_drive=False)
    conditions = [("mdd_all", "MDD coupling,\nall routes", m.mdd()),
                  ("mdd_cut", "MDD coupling,\ndlPFC→mPFC cut", cut(m.mdd())),
                  ("strong_all", "dlPFC→ACC 2.5×,\nall routes", strong),
                  ("strong_cut", "dlPFC→ACC 2.5×,\ndlPFC→mPFC cut", cut(strong))]
    out = {key: effect(p) for key, _, p in conditions}
    out["via_acc_share"] = out["strong_cut"]["mPFC"] / out["strong_all"]["mPFC"]
    out["settings"] = {"trials": N, "input": 1.0, "seconds": T_OFF - T_ON}
    style.save_results("sim6_routes", out)

    fig, ax = style.plt.subplots(figsize=(7.4, 2.6), layout="constrained")
    x = np.arange(len(conditions))
    for k, r in enumerate(READ):
        ax.bar(x + (k - 1.5) * 0.2, [out[key][r] for key, _, _ in conditions], width=0.19, color=style.REGION[r],
               label=r)
    ax.axhline(0, color=style.MUTED, lw=0.8)
    ax.set_xticks(x, [name for _, name, _ in conditions])
    ax.set(ylabel=r"Change in activity $\Delta E$")
    ax.grid(axis="x", visible=False)
    ax.legend(loc="lower left", ncols=4, handlelength=1.2)
    style.save(fig, "sim6_routes")


if __name__ == "__main__":
    main()
