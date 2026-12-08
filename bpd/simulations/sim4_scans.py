"""Simulation 4: resting scans of the fast circuit on a euthymic, a manic and a depressed day of the
reference course, against the healthy circuit. BOLD correlations of six edges."""

import numpy as np

import common
import model_b as mb
import style

SEEDS = 10
SECONDS = 480.0
DISCARD = 30.0  # s of BOLD discarded at the start
EDGES = [("Hub", "VS"), ("Hub", "Amy"), ("Hub", "SG"), ("SG", "Amy"), ("VS", "VTA"), ("AI", "Hub")]


def main():
    days = common.representative_days()
    conds = [("healthy", mb.HEALTHY, 0.0, 0.0)] + [(k, mb.BD, v["m"], v["s"]) for k, v in days.items()]
    out = {}
    traces = {}
    for j, (name, p, m, s) in enumerate(conds):
        rates = mb.run_fast(p, np.full(SEEDS, m), np.full(SEEDS, s), SECONDS, sigma=common.SCAN_SIGMA,
                            seed=100 + j)
        y = mb.bold(rates)[int(DISCARD / 2.0):]
        per = [common.corr_pairs(y[:, b, :], EDGES) for b in range(SEEDS)]
        out[name] = {"m": m, "s": s,
                     "mean": {e: float(np.mean([q[e] for q in per])) for e in per[0]},
                     "sd": {e: float(np.std([q[e] for q in per])) for e in per[0]},
                     "rate": dict(zip(mb.REGIONS, mb.regions(rates.mean(axis=(0, 1))).tolist()))}
        z = y[:90, 0, :]
        traces[name] = ((z - z.mean(0)) / z.std(0)).tolist()
    data = {"seeds": SEEDS, "seconds": SECONDS, "days": days, "conditions": out, "traces": traces}
    style.save_results("sim4_scans", data)
    figure(data)


def figure(d):
    plt = style.plt
    fig = plt.figure(figsize=(7.2, 4.6))
    gsp = fig.add_gridspec(2, 3, height_ratios=[1, 1.15])
    t = np.arange(90) * 2.0
    for j, name in enumerate(["euthymic", "manic", "depressed"]):
        a = fig.add_subplot(gsp[0, j])
        y = np.array(d["traces"][name])
        for r in ("Hub", "VS", "Amy", "SG"):
            a.plot(t, y[:, mb.REGIONS.index(r)], color=style.REGION[r], lw=0.9, label=common.LABEL[r])
        day = d["days"][name]["day"]
        style.panel_label(a, "abc"[j], f"{name.capitalize()} day ({day:.0f})")
        a.set_xlabel("time (s)")
        if j == 0:
            a.set_ylabel("BOLD (z)")
            a.legend(loc="lower left", ncol=2, fontsize=6)
    a = fig.add_subplot(gsp[1, :])
    edges = list(d["conditions"]["healthy"]["mean"])
    x = np.arange(len(edges))
    w = 0.2
    for j, name in enumerate(["healthy", "euthymic", "manic", "depressed"]):
        c = d["conditions"][name]
        a.bar(x + (j - 1.5) * w, [c["mean"][e] for e in edges], w, yerr=[c["sd"][e] for e in edges],
              color=style.STATE[name], label=name, error_kw={"lw": 0.6, "capsize": 1.5})
    a.axhline(0, color=style.MUTED, lw=0.6)
    labels = [" –\n".join(common.LABEL[r] for r in e.split("-")) for e in edges]
    a.set_xticks(x, labels, fontsize=7)
    a.set_ylabel("BOLD correlation")
    a.legend(loc="upper right", ncol=4)
    a.grid(axis="x", visible=False)
    style.panel_label(a, "d", "Resting coupling (mean ± SD over scans)")
    fig.tight_layout()
    style.save(fig, "sim4_scans")


if __name__ == "__main__":
    main()
