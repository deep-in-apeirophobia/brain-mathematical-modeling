"""Simulation 5: treatments as parameter changes of the anxiety network.

Treatment sizes follow the research document's table (notes/anxiety-doc.md, section 5). The document's
CBT entry also strengthens dlPFC to vmPFC; the dlPFC is not in this model, so CBT restores the vmPFC drive
instead.
"""

import numpy as np

import style
import wc_anx as m
from sim1_threat import STATE_T, persistent
from sim3_safety import anxious_states

N = 100


def ssri(p):
    """Chronic SSRI-like: amygdala input gain down 25%, insula input gain down 15%."""
    q = m.copy(p)
    q["gain"][m.IDX["BLA"]] *= 0.75
    q["gain"][m.IDX["CeA"]] *= 0.75
    q["gain"][m.IDX["AI"]] *= 0.85
    return q


def benzo(p):
    """Benzodiazepine-like: input gain down 30% in amygdala, BNST and insula."""
    q = m.copy(p)
    for r in ("BLA", "CeA", "BNST", "AI"):
        q["gain"][m.IDX[r]] *= 0.7
    return q


def cbt(p):
    """CBT/exposure-like: vmPFC inhibition of amygdala and BNST up 80%, insula to amygdala down 35%,
    vmPFC drive restored."""
    q = m.copy(p)
    for r in ("CeA", "BLA", "BNST"):
        q["V"][m.IDX[r], m.IDX["vmPFC"]] *= 1.8
    q["W"][m.IDX["BLA"], m.IDX["AI"]] *= 0.65
    q["P"][m.IDX["vmPFC"]] += 0.15
    return q


TREATMENTS = {"none": lambda p: p, "ssri": ssri, "benzo": benzo, "cbt": cbt,
              "ssri_cbt": lambda p: cbt(ssri(p))}
LABELS = {"none": "Untreated", "ssri": "SSRI-like", "benzo": "Benzodiazepine-like", "cbt": "CBT-like",
          "ssri_cbt": "SSRI + CBT"}


def main():
    A, H = m.anxiety(), m.healthy()
    keys = list(TREATMENTS)
    ps = [TREATMENTS[k](A) for k in keys] + [H]
    out = {"keys": keys, "labels": [LABELS[k] for k in keys], "settings": {"trials": N}}

    # prevention: does an uncertain threat leave a persistent state?
    t, E, _ = m.simulate(ps, m.uncertain(m.Protocol(STATE_T), 2.0), n=N, seed=1, record_every=50)
    pers = persistent(t, E, len(ps))
    base = E[t < 2.0].mean(axis=0).reshape(len(ps), N, m.N).mean(axis=1)
    during = E[(t >= 12.0) & (t < 22.0)].mean(axis=0).reshape(len(ps), N, m.N).mean(axis=1) - base
    out["persist"] = pers.tolist()
    out["bnst_during"] = during[:, m.IDX["BNST"]].tolist()

    # cue response of CeA and resting activity
    t, E, _ = m.simulate(ps, m.cue(m.Protocol(6.0), 2.0), n=40, seed=2, record_every=20)
    ce = E[:, :, m.IDX["CeA"]]
    peak = ce[(t >= 2.0) & (t < 5.0)].max(axis=0) - ce[t < 2.0].mean(axis=0)
    out["cue"] = peak.reshape(len(ps), 40).mean(axis=1).tolist()
    out["rest"] = {r: [float(m.steady(p)[0][m.IDX[r]]) for p in ps] for r in m.REGIONS}

    # ending an ongoing state: switch to the treated network once the state has formed
    E0, I0, a0 = anxious_states(A, 200, 3)
    ended = []
    for k in keys:
        tt, Ee, _ = m.simulate(TREATMENTS[k](A), m.Protocol(20.0), n=len(E0), seed=4, record_every=50,
                               init=(E0, I0, a0))
        ended.append(float((m.window(tt, Ee, 18.0, 20.0, "BNST") <= m.UP).mean()))
    out["ended"] = ended
    out["n_states"] = int(len(E0))

    # threat strength needed for persistence (generalisation) under each treatment
    amps = np.round(np.arange(0.2, 1.6001, 0.2), 2)
    tp = [TREATMENTS[k](A) for k in keys]
    B = len(tp) * len(amps) * 60
    stacked = [q for q in tp for _ in amps]
    ampv = np.tile(np.repeat(amps, 60), len(tp))
    u = np.zeros((B, m.N))
    u[:, m.IDX["AI"]] = ampv
    u[:, m.IDX["HPC"]] = ampv * m.CONTEXT / m.UNCERTAIN

    def extra(k, E):
        return u if 2.0 <= k * A["dt"] < 22.0 else 0.0

    t, E, _ = m.simulate(stacked, m.Protocol(STATE_T), n=60, seed=5, record_every=50, extra=extra)
    pr = persistent(t, E, len(stacked)).reshape(len(tp), len(amps))
    out["amps"] = amps.tolist()
    out["persist_by_amp"] = pr.tolist()
    style.save_results("sim5_treatments", out)
    figure(out)


def figure(out):
    plt = style.plt
    keys, labels = out["keys"], out["labels"]
    n = len(keys)
    cols = [style.ANX, style.AQUA, style.AMBER, style.HEALTHY, style.EXTRA]
    fig, (a, b, c) = plt.subplots(1, 3, figsize=(7.4, 2.8), layout="constrained")
    x = np.arange(n)
    a.bar(x, np.array(out["persist"][:n]) * 100, color=cols)
    a.set_xticks(x, labels, rotation=35, ha="right")
    a.set(ylabel="Persistent trials (%)", ylim=(0, 100))
    style.panel_label(a, "a", "Prevention")
    b.bar(x, np.array(out["ended"]) * 100, color=cols)
    b.set_xticks(x, labels, rotation=35, ha="right")
    b.set(ylabel="Anxious states ended (%)", ylim=(0, 100))
    style.panel_label(b, "b", "Ending a formed state")
    for k, lab, col in zip(range(n), labels, cols):
        c.plot(out["amps"], np.array(out["persist_by_amp"][k]) * 100, color=col, marker="o", ms=3, label=lab)
    c.set(xlabel="Threat strength (insula input)", ylabel="Persistent trials (%)", ylim=(-3, 103))
    c.text(0.98, 0.02, "Colours as in (a)", transform=c.transAxes, ha="right", va="bottom", fontsize=6.5,
           color=style.INK_2)
    style.panel_label(c, "c", "Threat strength")
    style.save(fig, "sim5_treatments")


if __name__ == "__main__":
    main()
