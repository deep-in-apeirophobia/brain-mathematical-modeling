"""Simulation 3: generalisation to weaker threats, and ending the anxious state with a safety signal to vmPFC."""

import numpy as np

import style
import wc_anx as m
from sim1_threat import STATE_T, persistent

N = 60
AMPS = np.round(np.arange(0.2, 1.2001, 0.1), 2)        # uncertain-threat strength, insula input
CUES = np.round(np.arange(0.6, 1.8001, 0.1), 2)        # cue strength, BLA input
SAFETY = np.round(np.arange(0.0, 1.6001, 0.2), 2)      # safety signal, vmPFC input for 2 s


def threat_scan(p, seed):
    ps = [p] * len(AMPS)
    B = len(AMPS) * N
    amp = np.repeat(AMPS, N)
    dt = p["dt"]
    ai, hp = m.IDX["AI"], m.IDX["HPC"]
    u = np.zeros((B, m.N))
    u[:, ai] = amp
    u[:, hp] = amp * m.CONTEXT / m.UNCERTAIN

    def extra(k, E):
        return u if 2.0 <= k * dt < 22.0 else 0.0

    t, E, _ = m.simulate(ps, m.Protocol(STATE_T), n=N, seed=seed, record_every=50, extra=extra)
    return persistent(t, E, len(AMPS)).tolist()


def cue_scan(p, seed):
    ps = [p] * len(CUES)
    amp = np.repeat(CUES, N)
    dt = p["dt"]
    u = np.zeros((len(CUES) * N, m.N))
    u[:, m.IDX["BLA"]] = amp

    def extra(k, E):
        return u if 2.0 <= k * dt < 3.0 else 0.0

    t, E, _ = m.simulate(ps, m.Protocol(6.0), n=N, seed=seed, record_every=20, extra=extra)
    ce = E[:, :, m.IDX["CeA"]]
    peak = ce[(t >= 2.0) & (t < 5.0)].max(axis=0) - ce[t < 2.0].mean(axis=0)
    return peak.reshape(len(CUES), N).mean(axis=1).tolist()


def anxious_states(p, n, seed):
    """Trials of p put into the anxious state by an uncertain threat: (E, I, adaptation) at the end."""
    t, E, I = m.simulate(p, m.uncertain(m.Protocol(STATE_T), 2.0), n=n, seed=seed, record_every=50)
    on = m.window(t, E, STATE_T - 4.0, STATE_T, "BNST") > m.UP
    return E[-1][on], I[-1][on], E[-1][on][:, m.IDX["CeA"]]


def safety_scan(p, seed, n_start=200):
    """Share of anxious trials that end the state within 10 s of a 2 s vmPFC input of each strength."""
    E0, I0, a0 = anxious_states(p, n_start, seed)
    k = len(E0)
    res = []
    for s in SAFETY:
        proto = m.Protocol(14.0).pulse("vmPFC", 2.0, 4.0, s)
        t, E, _ = m.simulate(p, proto, n=k, seed=seed + 1, record_every=50, init=(E0, I0, a0))
        res.append(float((m.window(t, E, 12.0, 14.0, "BNST") <= m.UP).mean()))
    return res, k


def survival(ps, seed, n_start=200, T=300.0):
    """Share of anxious states still present over time, for parameter sets that share the starting states of
    the first set. Returns time and one curve per set, and the median lifetime of each."""
    E0, I0, a0 = anxious_states(ps[0], n_start, seed)
    k = len(E0)
    init = (np.tile(E0, (len(ps), 1)), np.tile(I0, (len(ps), 1)), np.tile(a0, len(ps)))
    t, E, _ = m.simulate(ps, m.Protocol(T), n=k, seed=seed + 1, record_every=500, init=init)
    bn = E[:, :, m.IDX["BNST"]]
    # a state has ended once BNST stays below threshold: the last time it was above
    above = bn > m.UP
    last = np.where(above.any(axis=0), t[len(t) - 1 - np.argmax(above[::-1], axis=0)], 0.0)
    ended_at = np.where(above[-1], np.inf, last)
    curves, medians = [], []
    for j in range(len(ps)):
        e = ended_at[j * k:(j + 1) * k]
        curves.append([float((e > x).mean()) for x in t])
        medians.append(float(np.median(e)) if np.isfinite(np.median(e)) else None)
    return t.tolist(), curves, medians, k


def main():
    H, A = m.healthy(), m.anxiety()
    Av = m.anxiety(vmpfc=False)
    out = {"amps": AMPS.tolist(), "cues": CUES.tolist(), "safety": SAFETY.tolist(), "settings": {"trials": N}}
    out["threat"] = {"healthy": threat_scan(H, 1), "anxiety": threat_scan(A, 1)}
    out["cue"] = {"healthy": cue_scan(H, 2), "anxiety": cue_scan(A, 2)}
    sa, ka = safety_scan(A, 3)
    sv, kv = safety_scan(Av, 3)
    out["safety_end"] = {"anxiety": sa, "anxiety_vmpfc_intact": sv, "n_states": [ka, kv]}
    ts, curves, med, ks = survival([A, Av], 5)
    out["survival"] = {"t": ts, "anxiety": curves[0], "vmpfc_intact": curves[1], "median_s": med, "n_states": ks}
    style.save_results("sim3_safety", out)
    figure(out)


def figure(out):
    plt = style.plt
    fig, axes = plt.subplots(2, 2, figsize=(7.4, 5.2), layout="constrained")
    (a, b), (c, d) = axes
    for name in ("healthy", "anxiety"):
        a.plot(out["cues"], out["cue"][name], color=style.STATE[name], marker="o", ms=3, label=name.capitalize())
        b.plot(out["amps"], np.array(out["threat"][name]) * 100, color=style.STATE[name], marker="o", ms=3,
               label=name.capitalize())
    a.set(xlabel="Cue strength (BLA input)", ylabel="CeA response")
    a.legend()
    style.panel_label(a, "a", "Cue response")
    b.axvline(0.8, color=style.MUTED, ls="--", lw=0.8)
    b.set(xlabel="Threat strength (insula input)", ylabel="Persistent trials (%)", ylim=(-3, 103))
    b.legend()
    style.panel_label(b, "b", "Weaker threats")
    se = out["safety_end"]
    c.plot(out["safety"], np.array(se["anxiety"]) * 100, color=style.ANX, marker="o", ms=3, label="Anxiety")
    c.plot(out["safety"], np.array(se["anxiety_vmpfc_intact"]) * 100, color=style.EXTRA, marker="s", ms=3,
           label="Anxiety, vmPFC brake intact")
    c.set(xlabel="Safety signal (vmPFC input)", ylabel="States ended (%)", ylim=(-3, 103))
    c.legend()
    style.panel_label(c, "c", "Safety signal")
    sv = out["survival"]
    d.plot(sv["t"], np.array(sv["anxiety"]) * 100, color=style.ANX, label="Anxiety")
    d.plot(sv["t"], np.array(sv["vmpfc_intact"]) * 100, color=style.EXTRA, label="Anxiety, vmPFC brake intact")
    d.set(xlabel="Time since the threat ended (s)", ylabel="States still present (%)", ylim=(-3, 103))
    d.legend()
    style.panel_label(d, "d", "Lifetime of the anxious state")
    style.save(fig, "sim3_safety")


if __name__ == "__main__":
    main()
