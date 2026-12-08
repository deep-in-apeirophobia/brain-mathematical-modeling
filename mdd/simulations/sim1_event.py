"""Simulation 1: a negative event, reward and task probes, the healthy-to-MDD path and resting activity."""

import numpy as np

import style
import wc_mdd as m

N = 40
SHOWN = ["AMY", "ACC", "mPFC", "AI", "dlPFC"]
LAMBDAS = np.round(np.arange(0.0, 1.0001, 0.04), 2)


def event_run(p, seed):
    t, E, _ = m.simulate(p, m.event(m.Protocol(12.0), 1.0), n=N, seed=seed)
    return t, E


def steady_after_event(p, amp=3.0):
    """Noise-free state 6.5 s after a strong amygdala input."""
    return m.steady(p, m.event(m.Protocol(8.0), 1.0, amp))[0]


def bisect(test, lo, hi, tol=1e-3):
    while hi - lo > tol:
        mid = (lo + hi) / 2
        lo, hi = (lo, mid) if test(mid) else (mid, hi)
    return hi


def attractors(p, seed=11):
    """Noise-free states reached from snapshots of noisy runs after an event: {active regions: share}."""
    t, E, I = m.simulate(p, m.event(m.Protocol(30.0), 1.0), n=60, seed=seed, record_every=40)
    counts = {}
    for at in (2.0, 5.0, 10.0, 20.0, 29.9):
        i = np.searchsorted(t, at)
        end = m.simulate(p, m.Protocol(4.0), n=60, noise=False, record_every=8000, init=(E[i], I[i]))[1][-1]
        for e in end:
            key = "+".join(r for r in m.REGIONS if e[m.IDX[r]] > m.UP) or "rest"
            counts[key] = counts.get(key, 0) + 1
    total = sum(counts.values())
    return {k: v / total for k, v in sorted(counts.items(), key=lambda kv: -kv[1])}


def entered(E):
    """Trials in which ACC or amygdala stays active for a second or more (20 ms samples)."""
    limbic = E[:, :, [m.IDX["ACC"], m.IDX["AMY"]]].max(axis=2)
    smooth = np.apply_along_axis(lambda x: np.convolve(x, np.ones(50) / 50, "valid"), 0, limbic)
    return smooth.max(axis=0) > m.UP


def main():
    H, D = m.healthy(), m.mdd()
    t, Eh = event_run(H, 1)
    _, Ed = event_run(D, 1)
    late = lambda E, r: m.window(t, E, 10.0, 12.0, r)
    mean_h, mean_d = Eh.mean(axis=1), Ed.mean(axis=1)

    amy_h = mean_h[:, m.IDX["AMY"]]
    rest_amy = amy_h[t < 1.0].mean()
    after = t > 1.5
    recovery = float(t[after][np.argmax(amy_h[after] < rest_amy + 0.02)] - 1.5)
    trapped = late(Ed, "ACC") > m.UP

    reward = [m.reward_response(p, seed=2) for p in (H, D)]
    task = [m.task_response(p, seed=3) for p in (H, D)]
    task_scan = {str(a): [m.task_response(p, seed=3, amp=a) for p in (H, D)] for a in (0.5, 0.8)}

    amy_path = [float(steady_after_event(m.mdd(l))[m.IDX["AMY"]]) for l in LAMBDAS]
    rest_path = [float(m.steady(m.mdd(l))[0][m.IDX["AMY"]]) for l in LAMBDAS]
    persist_path = [m.persistence(m.mdd(l), seed=4) for l in LAMBDAS]
    lam_crit = bisect(lambda l: steady_after_event(m.mdd(l))[m.IDX["AMY"]] > m.UP, 0.5, 1.0)
    lam_half = float(LAMBDAS[np.argmax(np.array(persist_path) >= 0.5)])

    rest_T, rest_n = 30.0, 200
    rest_mean, spontaneous = [], []
    for p in (H, D):
        tr, Er, _ = m.simulate(p, m.Protocol(rest_T), n=rest_n, seed=5, record_every=40)
        Er = Er[tr > 2.0]
        enter = entered(Er)
        spontaneous.append(float(enter.mean()))
        rest_mean.append(Er[:, ~enter].mean(axis=(0, 1)))
    rest_change = 100 * (rest_mean[1] / rest_mean[0] - 1)

    # spontaneous entries into the negative state within two minutes, at three noise levels
    noise_scan = {}
    for factor in (0.75, 1.0, 1.25):
        q = m.mdd()
        q["sigma"] = q["sigma"] * factor
        tn, En, _ = m.simulate(q, m.Protocol(120.0), n=100, seed=6, record_every=40)
        noise_scan[str(factor)] = float(entered(En).mean())
    bands = {"12": m.node_band(12.0), "16": m.node_band(16.0)}

    states = attractors(D)
    style.save_results("sim1_event", {
        "settings": {"trials": N, "event": m.EVENT, "reward": m.REWARD, "task": m.TASK, "rest_seconds": rest_T,
                     "rest_trials": rest_n},
        "healthy": {"amy_peak": float(m.window(t, Eh, 1.3, 1.5, "AMY").mean()),
                    "acc_peak": float(m.window(t, Eh, 1.3, 1.5, "ACC").mean()),
                    "amy_recovery_s": recovery, "acc_end": float(late(Eh, "ACC").mean()),
                    "persist": float((late(Eh, "ACC") > m.UP).mean())},
        "mdd": {"amy_peak": float(m.window(t, Ed, 1.3, 1.5, "AMY").mean()),
                "acc_end": float(late(Ed, "ACC").mean()), "persist": float(trapped.mean()),
                "state": {r: float(late(Ed, r)[trapped].mean()) for r in m.REGIONS},
                "steady_event": steady_after_event(D, m.EVENT).tolist()},
        "reward": {"healthy": reward[0], "mdd": reward[1], "drop": 1 - reward[1] / reward[0]},
        "task": {"healthy": task[0], "mdd": task[1], "drop": 1 - task[1] / task[0],
                 "scan_drop": {a: 1 - v[1] / v[0] for a, v in task_scan.items()}},
        "path": {"lambda": LAMBDAS.tolist(), "amy_after_event": amy_path, "amy_rest": rest_path,
                 "persist": persist_path, "lambda_crit": lam_crit, "lambda_half": lam_half},
        "rest": {"healthy": dict(zip(m.REGIONS, rest_mean[0].tolist())),
                 "mdd": dict(zip(m.REGIONS, rest_mean[1].tolist())),
                 "change_pct": dict(zip(m.REGIONS, rest_change.tolist())),
                 "spontaneous": {"healthy": spontaneous[0], "mdd": spontaneous[1]}},
        "attractors": states,
        "noise_scan": noise_scan,
        "node_band": bands,
    })

    fig, axes = style.plt.subplot_mosaic([["a", "b", "c"], ["d", "d", "e"]], figsize=(7.4, 4.8),
                                         layout="constrained")
    for key, mean in (("a", mean_h), ("b", mean_d)):
        ax = axes[key]
        ax.axvspan(1.0, 1.5, color=style.BAND, lw=0, zorder=0)
        for r in SHOWN:
            ax.plot(t[::4], mean[::4, m.IDX[r]], color=style.REGION[r], lw=1.0, label=r)
        ax.set(xlabel="Time (s)", ylabel="Excitatory activity $E$", ylim=(-0.02, 0.62), xlim=(0, 12))
        style.panel_label(ax, key)
    axes["a"].legend(loc="upper right", ncols=2, handlelength=1.2, columnspacing=1.0)

    c = axes["c"]
    x = np.arange(2)
    for k, (vals, colour, name) in enumerate([((reward[0], task[0]), style.HEALTHY, "Healthy"),
                                              ((reward[1], task[1]), style.MDD, "MDD")]):
        bars = c.bar(x + (k - 0.5) * 0.36, vals, width=0.34, color=colour, label=name)
        c.bar_label(bars, fmt="%.2f", fontsize=7, padding=1.5, color=style.INK_2)
    c.set_xticks(x, ["VS, reward", "dlPFC, task"])
    c.set(ylabel=r"Evoked response $\Delta E$", ylim=(0, 0.5))
    c.grid(axis="x", visible=False)
    c.legend(loc="upper left", handlelength=1.2)
    style.panel_label(c, "c")

    d = axes["d"]
    d.axvspan(lam_crit, 1.0, color="#fbe9e1", lw=0, zorder=0)
    d.plot(LAMBDAS, rest_path, "o-", ms=2.5, color=style.HEALTHY, label="AMY, no input (noise-free)")
    d.plot(LAMBDAS, amy_path, "o-", ms=2.5, color=style.MDD, label="AMY, after a strong event (noise-free)")
    d.plot(LAMBDAS, persist_path, "s--", ms=2.5, lw=1.0, color=style.EXTRA,
           label="Share of noisy trials with ACC still active")
    d.set(xlabel=r"MDD scale $\lambda$", ylabel="Activity / share", ylim=(-0.03, 1.03), xlim=(-0.02, 1.02))
    d.legend(loc="upper left", handlelength=1.6)
    style.panel_label(d, "d")

    e = axes["e"]
    order = np.argsort(rest_change)
    e.barh(np.arange(m.N), rest_change[order], height=0.62,
           color=[style.MDD if v > 0 else style.HEALTHY for v in rest_change[order]])
    e.set_yticks(np.arange(m.N), [m.REGIONS[i] for i in order])
    e.axvline(0, color=style.MUTED, lw=0.8)
    e.set(xlabel="Resting activity, MDD vs healthy (%)")
    e.grid(axis="y", visible=False)
    style.panel_label(e, "e")
    style.save(fig, "sim1_event")


if __name__ == "__main__":
    main()
