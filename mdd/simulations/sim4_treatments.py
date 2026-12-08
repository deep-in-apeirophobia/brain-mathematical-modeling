"""Simulation 4: eight treatment scenarios applied to the MDD network in its negative state."""

import numpy as np

import style
import wc_mdd as m

N = 100
T, T_ON, T_SECOND = 60.0, 10.0, 40.0
SWEEP = [0.5, 1.0, 1.5, 2.0, 2.5, 3.0]     # dlPFC -> ACC weight as a multiple of the healthy value
SWEEP_N = 60
A = m.IDX


def base():
    proto = m.Protocol(T)
    m.event(proto, 1.0)
    return m.event(proto, T_SECOND)


def ssri(proto):
    return proto.pulse("AMY", T_ON, T, -0.3).pulse("ACC", T_ON, T, -0.2)


def bursts(proto):
    for k in range(10):
        proto.pulse("dlPFC", T_ON + k, T_ON + k + 0.3, 2.0)
    return proto


def coupled(factor, restore_drive=True):
    """MDD parameters with dlPFC -> ACC inhibition at `factor` times the healthy weight."""
    p, h = m.mdd(), m.healthy()
    p["V"][A["ACC"], A["dlPFC"]] = factor * h["V"][A["ACC"], A["dlPFC"]]
    if restore_drive:
        p["P"][A["dlPFC"]] = h["P"][A["dlPFC"]]
    return p


def cbt():
    return m.mdd(dlpfc_hypo=False, weak_topdown=False, weak_vmpfc=False)


def ketamine(proto, t_off=T_ON + 20.0, after=True):
    block = m.mdd()
    block["c_EE"][[A["AMY"], A["ACC"]]] *= 0.7
    proto.switch(T_ON, block).pulse("dlPFC", T_ON, t_off, -1.0, "I")
    restored = m.mdd(hpc_output=False, dlpfc_hypo=False, weak_topdown=False) if after else m.mdd()
    return proto.switch(t_off, restored)


def scenarios():
    return [
        ("none", "No treatment", base()),
        ("ssri", "SSRI-like", ssri(base())),
        ("dbs", "DBS-like", base().pulse("ACC", T_ON, T, 1.5, "I")),
        ("tms", "TMS-like, no plasticity", bursts(base())),
        ("tms_plasticity", "TMS-like with plasticity", bursts(base()).switch(T_ON, coupled(2.5))),
        ("ketamine", "Ketamine-like", ketamine(base())),
        ("cbt", "CBT-like", base().switch(T_ON, cbt())),
        ("cbt_ssri", "CBT-like + SSRI-like", ssri(base()).switch(T_ON, cbt())),
    ]


def smooth(x, width):
    return np.apply_along_axis(lambda v: np.convolve(v, np.ones(width) / width, "same"), 0, x)


def readouts(t, E):
    acc = smooth(E[:, :, A["ACC"]], 50)                     # 1 s running mean (20 ms samples)
    trapped = acc[(t > 8.5) & (t < 9.5)].mean(axis=0) > m.UP
    acc = acc[:, trapped]
    out_before = acc[(t > 38.0) & (t < 39.5)].mean(axis=0) < m.UP
    mid = (t > T_ON) & (t < T_SECOND - 0.5)
    exit_time = np.where(out_before, t[mid][np.argmax(acc[mid] < m.UP, axis=0)] - T_ON, np.nan)
    end_up = acc[(t > 57.0) & (t < 59.5)].mean(axis=0) > m.UP
    peak = smooth(E[:, :, A["ACC"]], 10)[(t > T_SECOND) & (t < T_SECOND + 5.0)][:, trapped].max(axis=0)
    left = int(out_before.sum())
    return {"trapped": int(trapped.sum()), "left": left, "left_share": float(out_before.mean()),
            "exit_median_s": float(np.nanmedian(exit_time)) if left else None,
            "retrapped": int((end_up & out_before).sum()),
            "retrapped_share": float((end_up & out_before).sum() / left) if left else None,
            "end_negative_share": float(end_up.mean()), "second_peak": float(peak.mean())}


def main():
    D = m.mdd()
    results, traces = {}, {}
    for key, name, proto in scenarios():
        t, E, _ = m.simulate(D, proto, n=N, seed=30, record_every=40)
        results[key] = dict(readouts(t, E), name=name)
        traces[key] = E.mean(axis=1)

    sweep = {"bursts": [], "no_bursts": []}
    for f in SWEEP:
        for key in sweep:
            proto = m.event(m.Protocol(T_SECOND), 1.0).switch(T_ON, coupled(f, restore_drive=False))
            if key == "bursts":
                bursts(proto)
            t2, E2, _ = m.simulate(D, proto, n=SWEEP_N, seed=31, record_every=40)
            sweep[key].append(readouts_sweep(t2, E2))
    reset = sweep["bursts"]
    style.save_results("sim4_treatments", {
        "settings": {"trials": N, "on": T_ON, "second_event": T_SECOND, "sweep_trials": SWEEP_N},
        "scenarios": results, "tms_sweep": dict(sweep, factor=SWEEP),
        "tms_first_reset": next((f for f, r in zip(SWEEP, reset) if r >= 0.5), None),
    })

    fig, axes = style.plt.subplot_mosaic([["none", "ssri", "dbs"], ["tms", "tms_plasticity", "ketamine"],
                                          ["cbt", "cbt_ssri", "sweep"]], figsize=(7.4, 6.0), layout="constrained")
    for k, (key, name, _) in enumerate(scenarios()):
        ax = axes[key]
        if key != "none":
            ax.axvspan(T_ON, T_ON + 10.0 if key == "tms" else T, color=style.ON, lw=0, zorder=0)
        for t0 in (1.0, T_SECOND):
            ax.axvspan(t0, t0 + 0.5, color=style.MUTED, lw=0, zorder=1)
        for r in ("dlPFC", "AMY", "ACC"):
            ax.plot(t[::5], traces[key][::5, A[r]], color=style.REGION[r], lw=0.9, label=r)
        ax.set(ylim=(-0.02, 0.62), xlim=(0, T))
        ax.set_title(f"({'abcdefgh'[k]}) {name}", loc="left", fontsize=8, fontweight="bold")
        if k >= 6:
            ax.set_xlabel("Time (s)")
        if k % 3 == 0:
            ax.set_ylabel("Mean activity $E$")
    axes["dbs"].legend(loc="center right", handlelength=1.2)
    s = axes["sweep"]
    s.plot(SWEEP, reset, "o-", color=style.EXTRA, label="Bursts")
    s.plot(SWEEP, sweep["no_bursts"], "s--", color=style.MUTED, lw=1.0, label="No bursts")
    s.legend(loc="center left", handlelength=1.6)
    s.axvline(0.5, color=style.MDD, lw=0.9, ls="--")
    s.axvline(1.0, color=style.HEALTHY, lw=0.9, ls="--")
    s.set(xlabel=r"dlPFC $\to$ ACC weight ($\times$ healthy)", ylabel="Share leaving the state", ylim=(-0.05, 1.05))
    s.set_title("(i) TMS-like bursts", loc="left", fontsize=8, fontweight="bold")
    style.save(fig, "sim4_treatments")


def readouts_sweep(t, E):
    """Share of trapped trials that the ten bursts take out of the negative state."""
    acc = smooth(E[:, :, A["ACC"]], 50)
    trapped = acc[(t > 8.5) & (t < 9.5)].mean(axis=0) > m.UP
    return float((acc[(t > 36.0) & (t < 39.0)][:, trapped].mean(axis=0) < m.UP).mean())


if __name__ == "__main__":
    main()
