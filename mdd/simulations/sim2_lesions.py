"""Simulation 2: virtual lesions. Each MDD change removed alone, added alone, and added in pairs and triples."""

from itertools import combinations

import numpy as np

import style
import wc_mdd as m

N = 200
N_SETS = 40
KEYS = list(m.CHANGES)
SHORT = ["AMY excit.", "ACC excit.", "Insula", "dlPFC hypo.", "Top-down", "vmPFC reg.", "ACC-DMN",
         "HPC output", "Reward", "Thal. loop"]


def subset(keys):
    p = m.healthy()
    for k in keys:
        m.CHANGES[k][1](p, 1.0)
    return p


def main():
    full = m.mdd()
    base = {"persist": m.persistence(full, n=N, seed=1), "reward": m.reward_response(full, n=N, seed=2)}
    healthy = {"persist": m.persistence(m.healthy(), n=N, seed=1),
               "reward": m.reward_response(m.healthy(), n=N, seed=2)}
    removed, alone = {}, {}
    for k in KEYS:
        without, only = m.mdd(**{k: False}), m.only(k)
        removed[k] = {"persist": m.persistence(without, n=N, seed=1), "reward": m.reward_response(without, n=N, seed=2)}
        alone[k] = {"persist": m.persistence(only, n=N, seed=1), "reward": m.reward_response(only, n=N, seed=2)}

    pairs = np.full((len(KEYS), len(KEYS)), np.nan)
    for i, j in combinations(range(len(KEYS)), 2):
        pairs[i, j] = pairs[j, i] = m.persistence(subset([KEYS[i], KEYS[j]]), n=N_SETS, seed=3)
    triples = {c: m.persistence(subset([KEYS[i] for i in c]), n=N_SETS, seed=3)
               for c in combinations(range(len(KEYS)), 3)}
    best = sorted(triples.items(), key=lambda kv: -kv[1])[:5]
    excit = subset(["amy_excitability", "acc_excitability"])
    # the full set without both excitability changes
    no_excit = m.mdd(amy_excitability=False, acc_excitability=False)

    style.save_results("sim2_lesions", {
        "settings": {"trials": N, "trials_sets": N_SETS, "wait": 8.0},
        "full": base, "healthy": healthy, "removed": removed, "alone": alone,
        "alone_max_persist": max(v["persist"] for v in alone.values()),
        "removed_min_persist": min(v["persist"] for v in removed.values()),
        "removed_min_key": min(removed, key=lambda k: removed[k]["persist"]),
        "pairs": {f"{KEYS[i]}+{KEYS[j]}": float(pairs[i, j]) for i, j in combinations(range(len(KEYS)), 2)},
        "pairs_max": float(np.nanmax(pairs)),
        "pairs_over_half": int((np.nan_to_num(pairs) >= 0.5).sum() // 2),
        "triples_max": best[0][1],
        "triples_over_half": int(sum(v >= 0.5 for v in triples.values())),
        "triples_best": [{"set": [KEYS[i] for i in c], "persist": v} for c, v in best],
        "both_excitability": m.persistence(excit, n=N, seed=1),
        "without_both_excitability": m.persistence(no_excit, n=N, seed=1),
    })

    fig, axes = style.plt.subplot_mosaic([["a", "b", "c"]], figsize=(7.4, 3.1), layout="constrained",
                                         width_ratios=[1, 1, 1.25])
    y = np.arange(len(KEYS))[::-1]
    a = axes["a"]
    a.barh(y, [removed[k]["persist"] for k in KEYS], height=0.62, color=style.MDD)
    a.axvline(base["persist"], color=style.INK_2, lw=0.9, ls="--")
    a.set_yticks(y, SHORT)
    a.set(xlabel="Share of trials that persist", xlim=(0, 1.05))
    a.grid(axis="y", visible=False)
    style.panel_label(a, "a")

    b = axes["b"]
    b.barh(y + 0.19, [alone[k]["reward"] for k in KEYS], height=0.36, color=style.HEALTHY, label="Healthy + change")
    b.barh(y - 0.19, [removed[k]["reward"] for k in KEYS], height=0.36, color=style.MDD, label="MDD − change")
    b.axvline(base["reward"], color=style.INK_2, lw=0.9, ls="--")
    b.axvline(healthy["reward"], color=style.INK_2, lw=0.9, ls=":")
    b.set_yticks(y, [""] * len(KEYS))
    b.set(xlabel=r"VS reward response $\Delta E$")
    b.grid(axis="y", visible=False)
    b.legend(loc="upper center", bbox_to_anchor=(0.5, -0.2), ncols=1, handlelength=1.2)
    style.panel_label(b, "b")

    c = axes["c"]
    im = c.imshow(pairs, cmap="Oranges", vmin=0, vmax=1)
    c.set_xticks(range(len(KEYS)), SHORT, rotation=90, fontsize=6.5)
    c.set_yticks(range(len(KEYS)), SHORT, fontsize=6.5)
    c.grid(visible=False)
    fig.colorbar(im, ax=c, shrink=0.75, label="Share that persist")
    style.panel_label(c, "c")
    style.save(fig, "sim2_lesions")


if __name__ == "__main__":
    main()
