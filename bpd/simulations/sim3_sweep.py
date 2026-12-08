"""Simulation 3: what sets the mood clock. Share of days manic and depressed and episodes per year as the
reward-loop gain g varies, and when one parameter at a time moves from the BD default."""

import numpy as np

import model_b as mb
import style

RUNS = 16
CHANGES = [
    ("none", "None ($g$ = 1.6)", {}),
    ("g12", "Reward-loop gain $g$ = 1.2", {"g": 1.2}),
    ("g20", "Reward-loop gain $g$ = 2.0", {"g": 2.0}),
    ("tau_a", "Slower adaptation ($\\tau_a$ = 30 d)", {"tau_a": 30.0}),
    ("stress", "Stress input to sgACC +0.4", {"stress": 0.4}),
    ("events", "Larger life events ($\\sigma_\\xi$ = 0.2)", {"sigma_xi": 0.2}),
    ("insula", "Insula gain 1.3 $\\to$ 1.0", {"g_AI": 1.0}),
    ("kappa", "Dopamine gain on VS 1.5 $\\to$ 2.0", {"kappa": 2.0}),
    ("vH", "Hippocampal volume $-$10\\%", {"v_H": 0.977 * 0.9}),
    ("vT", "Thalamic volume $-$10\\%", {"v_T": 0.985 * 0.9}),
]


def stats(p, runs=RUNS):
    land = mb.Landscape(p)
    rows = [mb.course_stats(mb.simulate_course(p, seed=k, land=land)) for k in range(runs)]
    out = {k: float(np.mean([r[k] for r in rows])) for k in rows[0]}
    out["manic_sd"] = float(np.std([r["manic"] for r in rows]))
    out["depressed_sd"] = float(np.std([r["depressed"] for r in rows]))
    out["vta0"] = land.vta0
    return out


def main():
    gs = np.round(np.arange(0.4, 2.41, 0.1), 2)
    sweep = [stats(mb.with_params(mb.BD, g=float(g))) for g in gs]
    changes = {key: dict(stats(mb.with_params(mb.BD, **kw)), label=label) for key, label, kw in CHANGES}
    healthy = stats(mb.HEALTHY)
    first = next(float(g) for g, s in zip(gs, sweep) if s["depressed"] > 0.01)
    data = {"runs": RUNS, "years": 2, "g": gs.tolist(), "sweep": sweep, "changes": changes, "healthy": healthy,
            "g_first_depression": first}
    style.save_results("sim3_sweep", data)
    figure(data)


def figure(d):
    plt = style.plt
    fig, ax = plt.subplots(1, 2, figsize=(7.2, 2.8), gridspec_kw={"width_ratios": [1, 1.25]})
    g = np.array(d["g"])
    sw = d["sweep"]
    a = ax[0]
    a.plot(g, [100 * s["manic"] for s in sw], color=style.BD, marker="o", ms=3, label="days manic")
    a.plot(g, [100 * s["depressed"] for s in sw], color=style.EXTRA, marker="o", ms=3, label="days depressed")
    a.axvline(1.6, color=style.MUTED, lw=0.8, ls=":")
    a.set_xlabel("reward-loop gain $g$")
    a.set_ylabel("% of days")
    a2 = a.twinx()
    a2.plot(g, [s["episodes_per_year"] for s in sw], color=style.INK_2, lw=1.0, ls="--", label="episodes / year")
    a2.set_ylabel("episodes per year", color=style.INK_2)
    a2.grid(False)
    a2.spines["right"].set_visible(True)
    h1, l1 = a.get_legend_handles_labels()
    h2, l2 = a2.get_legend_handles_labels()
    a.legend(h1 + h2, l1 + l2, loc="upper left")
    style.panel_label(a, "a", "Gain of the reward loop")

    a = ax[1]
    keys = list(d["changes"])[::-1]
    y = np.arange(len(keys))
    man = [100 * d["changes"][k]["manic"] for k in keys]
    dep = [100 * d["changes"][k]["depressed"] for k in keys]
    a.barh(y + 0.2, man, 0.4, color=style.BD, label="manic")
    a.barh(y - 0.2, dep, 0.4, color=style.EXTRA, label="depressed")
    a.set_yticks(y, [d["changes"][k]["label"] for k in keys], fontsize=6.5)
    a.set_xlabel("% of days")
    a.legend(loc="lower right")
    a.grid(axis="y", visible=False)
    style.panel_label(a, "b", "One change from the BD default")
    fig.tight_layout()
    style.save(fig, "sim3_sweep")


if __name__ == "__main__":
    main()
