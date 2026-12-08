"""Simulation 5: intrusive-memory suppression, and psilocybin-like and ketamine-like drugs in the negative state."""

import numpy as np

import style
import wc_mdd as m
from sim4_treatments import cbt, ketamine

N_CUE = 200
N_DRUG = 100
CUE_HPC, CUE_AMY, SUPPRESS = 0.6, 0.5, 1.0        # 1 s inputs to hippocampus, amygdala and dlPFC
T, T_ON, T_OFF = 120.0, 10.0, 100.0
SETTLE = 30.0          # seconds of drug before connectivity is measured (hemodynamic transient)
A = m.IDX
PAIRS = [("mPFC", "ACC"), ("mPFC", "HPC"), ("mPFC", "AI")]


def cue_trial(p, suppress, seed):
    proto = m.Protocol(8.0).pulse("HPC", 1.0, 2.0, CUE_HPC).pulse("AMY", 1.0, 2.0, CUE_AMY)
    if suppress:
        proto.pulse("dlPFC", 1.0, 2.0, SUPPRESS)
    t, E, _ = m.simulate(p, proto, n=N_CUE, seed=seed, record_every=40)
    return {"triggered": float((m.window(t, E, 6.5, 8.0, "ACC") > m.UP).mean()),
            "hpc": float(m.window(t, E, 1.3, 2.0, "HPC").mean())}


def psilocybin(p):
    q = m.copy(p)
    q["sigma"][[A["ACC"], A["mPFC"], A["AI"], A["dlPFC"]]] *= 3.0
    return q


def drug_run(p, drug, seed=50):
    proto = m.event(m.Protocol(T), 1.0)
    if drug == "psilocybin":
        proto.switch(T_ON, psilocybin(p)).switch(T_OFF, p)
    elif drug == "ketamine":
        ketamine(proto, t_off=T_OFF, after=False)
    t, E, _ = m.simulate(p, proto, n=N_DRUG, seed=seed)
    acc = E[:, :, A["ACC"]]
    trapped = acc[(t > 8.5) & (t < T_ON)].mean(axis=0) > m.UP
    use = trapped if trapped.any() else np.ones_like(trapped)       # the healthy network is never trapped
    on = (t > T_ON + SETTLE) & (t <= T_OFF)
    fcs = m.fc(m.bold(t, E[:, use], burn=T_ON + SETTLE, stop=T_OFF))
    mean = m.fisher_mean(fcs)
    recovered = acc[t > T - 5.0].mean(axis=0)[use] < m.UP
    out = {"trials": int(use.sum()), "mean_acc": float(acc[on][:, use].mean()),
           "recovered": float(recovered.mean()) if trapped.any() else None,
           "pairs": {f"{a}-{b}": float(mean[A[a], A[b]]) for a, b in PAIRS}}
    return out, t[::8], acc[::8][:, use].mean(axis=1)


def main():
    networks = [("Healthy", m.healthy()), ("MDD", m.mdd()), ("MDD after\nCBT-like training", cbt())]
    cue = {name.replace("\n", " "): {"plain": cue_trial(p, False, 40), "suppress": cue_trial(p, True, 40)}
           for name, p in networks}

    runs = [("Healthy", m.healthy(), None), ("Healthy + psilocybin-like", m.healthy(), "psilocybin"),
            ("MDD", m.mdd(), None), ("MDD + psilocybin-like", m.mdd(), "psilocybin"),
            ("MDD + ketamine-like", m.mdd(), "ketamine")]
    drugs, traces = {}, {}
    for name, p, drug in runs:
        drugs[name], t, traces[name] = drug_run(p, drug)
    style.save_results("sim5_memory_drugs", {
        "settings": {"cue_trials": N_CUE, "drug_trials": N_DRUG, "cue_hpc": CUE_HPC, "cue_amy": CUE_AMY,
                     "suppress": SUPPRESS, "drug_on": [T_ON, T_OFF], "settle": SETTLE},
        "cue": cue, "drugs": drugs})

    fig, axes = style.plt.subplot_mosaic([["a", "b"], ["c", "c"]], figsize=(7.4, 5.0), layout="constrained")
    a = axes["a"]
    x = np.arange(len(networks))
    for k, (key, colour, label) in enumerate([("plain", style.MUTED, "No suppression"),
                                              ("suppress", style.HEALTHY, "dlPFC engaged")]):
        bars = a.bar(x + (k - 0.5) * 0.36, [cue[n.replace("\n", " ")][key]["triggered"] for n, _ in networks],
                     width=0.34, color=colour, label=label)
        a.bar_label(bars, labels=[f"{100 * b.get_height():.0f}%" for b in bars], fontsize=7, padding=1.5,
                    color=style.INK_2)
    a.set_xticks(x, [n for n, _ in networks])
    a.set(ylabel="Share of cues that trigger the state", ylim=(0, 1))
    a.grid(axis="x", visible=False)
    a.legend(loc="upper left", handlelength=1.2)
    style.panel_label(a, "a")

    b = axes["b"]
    colours = ["#2a78d6", "#86b6ef", style.MDD, style.EXTRA, style.TREATED]
    x = np.arange(len(PAIRS))
    for k, ((name, _, _), colour) in enumerate(zip(runs, colours)):
        b.bar(x + (k - 2) * 0.16, [drugs[name]["pairs"][f"{p}-{q}"] for p, q in PAIRS], width=0.15, color=colour,
              label=name)
    b.axhline(0, color=style.MUTED, lw=0.8)
    b.set_xticks(x, [f"{p}–{q}" for p, q in PAIRS])
    b.set(ylabel="BOLD correlation", ylim=(-0.4, 1.45))
    b.grid(axis="x", visible=False)
    b.legend(loc="upper left", ncols=2, handlelength=1.2, columnspacing=1.0, fontsize=6.8)
    style.panel_label(b, "b")

    c = axes["c"]
    c.axvspan(T_ON, T_OFF, color=style.BAND, lw=0, zorder=0)
    for name, colour in (("MDD", style.MDD), ("MDD + psilocybin-like", style.EXTRA),
                         ("MDD + ketamine-like", style.TREATED)):
        c.plot(t, traces[name], color=colour, lw=1.0, label=name)
    c.set(xlabel="Time (s)", ylabel="Mean ACC activity", xlim=(0, T), ylim=(-0.02, 0.62))
    c.legend(loc="upper right", ncols=3, handlelength=1.2)
    style.panel_label(c, "c")
    style.save(fig, "sim5_memory_drugs")


if __name__ == "__main__":
    main()
