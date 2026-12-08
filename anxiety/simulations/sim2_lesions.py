"""Simulation 2: virtual lesions. Each anxiety change removed from the anxiety network, added alone to the
healthy network, and added in pairs."""

import itertools

import numpy as np

import style
import wc_anx as m
from sim1_threat import STATE_T, persistent

N = 100
N_PAIR = 60
KEYS = list(m.CHANGES)


def persistence(ps, seed, n=N):
    t, E, _ = m.simulate(ps, m.uncertain(m.Protocol(STATE_T), 2.0), n=n, seed=seed, record_every=50)
    return persistent(t, E, len(ps)).tolist()


def cue_peak(ps, seed, n=40):
    """Mean CeA rise during the 3 s after a 1 s cue, per parameter set."""
    t, E, _ = m.simulate(ps, m.cue(m.Protocol(6.0), 2.0), n=n, seed=seed, record_every=20)
    ce = E[:, :, m.IDX["CeA"]]
    peak = ce[(t >= 2.0) & (t < 5.0)].max(axis=0) - ce[t < 2.0].mean(axis=0)
    return peak.reshape(len(ps), n).mean(axis=1).tolist()


def rest_lc(ps):
    return [float(m.steady(p)[0][m.IDX["LC"]]) for p in ps]


def main():
    removed = [m.anxiety(**{k: False}) for k in KEYS]
    added = [m.only(k) for k in KEYS]
    full = [m.anxiety(), m.healthy()]
    out = {"keys": KEYS, "labels": [m.CHANGES[k][0] for k in KEYS], "settings": {"trials": N, "pair_trials": N_PAIR}}
    pf = persistence(full, 1)
    out["full"] = dict(persist=pf[0], healthy_persist=pf[1], cue=cue_peak(full, 2), lc=rest_lc(full))
    out["removed"] = dict(persist=persistence(removed, 3), cue=cue_peak(removed, 4), lc=rest_lc(removed))
    out["added"] = dict(persist=persistence(added, 5), cue=cue_peak(added, 6), lc=rest_lc(added))

    pairs = list(itertools.combinations(range(len(KEYS)), 2))
    pair_ps = []
    for i, j in pairs:
        p = m.healthy()
        for k in (i, j):
            m.CHANGES[KEYS[k]][1](p, 1.0)
        pair_ps.append(p)
    pp = persistence(pair_ps, 7, n=N_PAIR)
    out["pairs"] = [dict(a=KEYS[i], b=KEYS[j], persist=v) for (i, j), v in zip(pairs, pp)]

    triples = list(itertools.combinations(range(len(KEYS)), 3))
    trip_ps = []
    for tri in triples:
        p = m.healthy()
        for k in tri:
            m.CHANGES[KEYS[k]][1](p, 1.0)
        trip_ps.append(p)
    tp = persistence(trip_ps, 8, n=N_PAIR)
    out["triples"] = [dict(keys=[KEYS[k] for k in tri], persist=v) for tri, v in zip(triples, tp)]
    style.save_results("sim2_lesions", out)
    figure(out)


def figure(out):
    plt = style.plt
    labels = out["labels"]
    short = dict(zip(out["keys"], ["BLA", "BNST", "Insula", "dACC", "vmPFC", "HPC", "LC"]))
    n = len(labels)
    fig, (a, c, d) = plt.subplots(1, 3, figsize=(7.4, 2.9), layout="constrained",
                                  gridspec_kw=dict(width_ratios=[1.1, 1.1, 1]))
    y = np.arange(n)
    a.barh(y, np.array(out["removed"]["persist"]) * 100, color=style.ANX)
    a.axvline(out["full"]["persist"] * 100, color=style.INK_2, ls="--", lw=0.8)
    a.set_yticks(y, labels)
    a.invert_yaxis()
    a.set(xlabel="Persistent trials (%)", xlim=(0, 100))
    style.panel_label(a, "a", "One change removed")

    mat = np.full((n, n), np.nan)
    idx = {k: i for i, k in enumerate(out["keys"])}
    for pr in out["pairs"]:
        i, j = idx[pr["a"]], idx[pr["b"]]
        mat[j, i] = pr["persist"] * 100
    c.imshow(mat, cmap="Oranges", vmin=0, vmax=100)
    for (i, j), v in np.ndenumerate(mat):
        if not np.isnan(v):
            c.text(j, i, f"{v:.0f}", ha="center", va="center", fontsize=6.5, color=style.INK)
    names = [short[k] for k in out["keys"]]
    c.set_xticks(range(n), names, rotation=90)
    c.set_yticks(range(n), names)
    c.grid(visible=False)
    style.panel_label(c, "b", "Pairs added to healthy (%)")

    top = sorted(out["triples"], key=lambda t: -t["persist"])[:8]
    yy = np.arange(len(top))
    d.barh(yy, [t["persist"] * 100 for t in top], color=style.HEALTHY)
    d.set_yticks(yy, [" + ".join(short[k] for k in t["keys"]) for t in top])
    d.invert_yaxis()
    d.set(xlabel="Persistent trials (%)", xlim=(0, 100))
    style.panel_label(d, "c", "Best triples added")
    style.save(fig, "sim2_lesions")


if __name__ == "__main__":
    main()
