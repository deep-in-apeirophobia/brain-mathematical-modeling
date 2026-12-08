"""P4: the stress-linked subset of the MDD changes in the eight-region Wilson-Cowan model.

Subsets (applied together at scale lam):
  S1 = amygdala excitability, weak top-down control, weak vmPFC regulation, hippocampal output, dlPFC hypoactivity
  S2 = S1 + insula salience
Left out: ACC excitability, ACC-DMN coupling, reward blunting, thalamic loop.

Per (subset, lam): the noise-free state at rest and after the standard negative event (0.5 s amygdala input of
1.5); noisy trials after the event (3 seeds x 60 trials, 31 s): share of trials with each region active
(E > 0.15) at 9.5-10.5 s (the window of wc_mdd.persistence) and at 29.5-30.5 s, how long the amygdala stays
active, and the state of each trial (rest, amygdala-led, ACC/mPFC-led); the ventral striatum reward response.
At lam = 1: each left-out change added singly, an attractor census, spontaneous entries at rest, and the effect
of the noise amplitude on the amygdala-led state.
"""

import os
import time
from multiprocessing import Pool

import numpy as np

import _common as C

wc = C.wc
S1 = ["amy_excitability", "weak_topdown", "weak_vmpfc", "hpc_output", "dlpfc_hypo"]
S2 = S1 + ["insula_salience"]
LEFT_OUT = ["acc_excitability", "acc_dmn", "reward", "thalamic"]
LAMS = np.round(np.arange(0.0, 1.5001, 0.05), 2)
SEEDS = [11, 12, 13]
TRIALS = 60
T_EVENT = 31.0
UP = wc.UP
R = wc.IDX


def params(keys, lam=1.0, sigma_factor=1.0):
    p = wc.healthy()
    for k in keys:
        wc.CHANGES[k][1](p, lam)
    p["sigma"] = p["sigma"] * sigma_factor
    return p


def active_set(e):
    return "+".join(r for r in wc.REGIONS if e[R[r]] > UP) or "rest"


def classify(e):
    """State of one trial from mean activity e (8,): rest, amygdala-led, ACC/mPFC-led, or other."""
    on = e > UP
    if not on.any():
        return "rest"
    if on[R["ACC"]] and on[R["mPFC"]]:
        return "acc_led"
    if (on[R["AMY"]] or on[R["AI"]]) and not on[R["ACC"]] and not on[R["mPFC"]]:
        return "amy_led"
    return "other"


def event_trials(p, seeds=SEEDS, n=TRIALS, T=T_EVENT):
    """Noisy trials after the standard negative event at t = 1 s."""
    rows = {"w10": [], "w30": [], "dwell": [], "e3": []}
    for sd in seeds:
        t, E, _ = wc.simulate(p, wc.event(wc.Protocol(T), 1.0), n=n, seed=sd, record_every=40)
        rows["w10"].append(E[(t >= 9.5) & (t < 10.5)].mean(axis=0))
        rows["w30"].append(E[(t >= 29.5) & (t < 30.5)].mean(axis=0))
        rows["e3"].append(E[(t >= 2.5) & (t < 3.0)].mean(axis=0))
        amy = E[:, :, R["AMY"]]
        k = 5   # 100 ms moving average of 20 ms samples
        sm = np.apply_along_axis(lambda x: np.convolve(x, np.ones(k) / k, "valid"), 0, amy)
        ts = t[k - 1:]
        after = ts > 1.5
        for j in range(n):
            below = np.flatnonzero(sm[after, j] < UP)
            rows["dwell"].append(float(ts[after][below[0]] - 1.5) if len(below) else float(T - 1.5))
    w10, w30, e3 = (np.concatenate(rows[k]) for k in ("w10", "w30", "e3"))
    dwell = np.array(rows["dwell"])
    per_seed_acc = [float((x[:, R["ACC"]] > UP).mean()) for x in rows["w10"]]
    per_seed_amy = [float((x[:, R["AMY"]] > UP).mean()) for x in rows["w10"]]
    states10 = [classify(e) for e in w10]
    states30 = [classify(e) for e in w30]
    labels = ("rest", "amy_led", "acc_led", "other")
    acc_led = w10[np.array(states10) == "acc_led"]
    amy_led3 = e3[np.array([classify(e) for e in e3]) == "amy_led"]
    return {
        "n": int(len(w10)),
        "active10": {r: float((w10[:, R[r]] > UP).mean()) for r in wc.REGIONS},
        "active30": {r: float((w30[:, R[r]] > UP).mean()) for r in wc.REGIONS},
        "persist_acc": float((w10[:, R["ACC"]] > UP).mean()),
        "persist_acc_by_seed": per_seed_acc, "persist_amy_by_seed": per_seed_amy,
        "states10": {s: states10.count(s) / len(states10) for s in labels},
        "states30": {s: states30.count(s) / len(states30) for s in labels},
        "amy_dwell_median": float(np.median(dwell)), "amy_dwell_mean": float(dwell.mean()),
        "amy_dwell_p90": float(np.percentile(dwell, 90)), "amy_dwell_censored": float(np.mean(dwell >= T - 1.5)),
        "profile_acc_led": acc_led.mean(axis=0).tolist() if len(acc_led) else None,
        "profile_amy_led_3s": amy_led3.mean(axis=0).tolist() if len(amy_led3) else None,
        "n_amy_led_3s": int(len(amy_led3)),
    }


def noise_free(p):
    rest = wc.steady(p, T=4.0)[0]
    ev = wc.steady(p, wc.event(wc.Protocol(8.0), 1.0))[0]
    strong = wc.steady(p, wc.event(wc.Protocol(8.0), 1.0, 3.0))[0]
    return {"rest": active_set(rest), "after_event": active_set(ev), "after_strong_event": active_set(strong),
            "after_event_E": ev.tolist(), "bistable": active_set(rest) != active_set(ev)}


def census(p, seed=21, n=60):
    """Noise-free states reached from snapshots of noisy runs after an event (as mdd/sim1_event.attractors)."""
    t, E, I = wc.simulate(p, wc.event(wc.Protocol(30.0), 1.0), n=n, seed=seed, record_every=40)
    counts = {}
    for at in (2.0, 5.0, 10.0, 20.0, 29.9):
        i = np.searchsorted(t, at)
        end = wc.simulate(p, wc.Protocol(4.0), n=n, noise=False, record_every=8000, init=(E[i], I[i]))[1][-1]
        for e in end:
            key = active_set(e)
            counts[key] = counts.get(key, 0) + 1
    total = sum(counts.values())
    return {k: v / total for k, v in sorted(counts.items(), key=lambda kv: -kv[1])}


def spontaneous(p, seed=31, n=60, T=60.0):
    """Share of trials at rest (no event) in which the amygdala, or the ACC, stays active for >= 1 s."""
    t, E, _ = wc.simulate(p, wc.Protocol(T), n=n, seed=seed, record_every=40)
    E = E[t > 2.0]
    out = {}
    for r in ("AMY", "ACC"):
        sm = np.apply_along_axis(lambda x: np.convolve(x, np.ones(50) / 50, "valid"), 0, E[:, :, R[r]])
        out[r] = float((sm.max(axis=0) > UP).mean())
    return out


def task_grid(args):
    name, keys, lam = args
    p = params(keys, lam)
    out = {"subset": name, "lam": float(lam), **noise_free(p), **event_trials(p),
           "reward": wc.reward_response(p, n=60, seed=2)}
    return out


def task_condition(args):
    name, keys = args
    p = params(keys, 1.0)
    return {"name": name, "keys": keys, **noise_free(p), **event_trials(p),
            "reward": wc.reward_response(p, n=60, seed=2), "census": census(p), "spontaneous": spontaneous(p)}


def task_noise(args):
    name, keys, f = args
    p = params(keys, 1.0, f)
    return {"name": name, "sigma_factor": f, **event_trials(p)}


def lam_crit(keys):
    """Smallest lam at which the noise-free network stays in a non-rest state after the standard event."""
    lo, hi = 0.0, 1.5
    if noise_free(params(keys, hi))["after_event"] == "rest":
        return None
    while hi - lo > 1e-3:
        mid = (lo + hi) / 2
        lo, hi = (lo, mid) if noise_free(params(keys, mid))["after_event"] != "rest" else (mid, hi)
    return hi


def main():
    t0 = time.time()
    grid_tasks = [(name, keys, lam) for name, keys in (("S1", S1), ("S2", S2)) for lam in LAMS]
    conds = [("healthy", []), ("full_mdd", list(wc.CHANGES)), ("only_amy", ["amy_excitability"]),
             ("S1", S1), ("S2", S2)]
    conds += [(f"S1+{x}", S1 + [x]) for x in LEFT_OUT] + [(f"S2+{x}", S2 + [x]) for x in LEFT_OUT]
    conds += [("S1+acc_excitability+reward", S1 + ["acc_excitability", "reward"]),
              ("S2+acc_excitability+reward", S2 + ["acc_excitability", "reward"])]
    noise_tasks = [(name, keys, f) for name, keys in (("S1", S1), ("only_amy", ["amy_excitability"]),
                                                     ("full_mdd", list(wc.CHANGES)))
                   for f in (0.5, 0.75, 1.0, 1.25)]
    with Pool(min(14, os.cpu_count() or 4)) as pool:
        r_grid = pool.map_async(task_grid, grid_tasks, chunksize=1)
        r_cond = pool.map_async(task_condition, conds, chunksize=1)
        r_noise = pool.map_async(task_noise, noise_tasks, chunksize=1)
        r_crit = pool.map_async(lam_crit, [S1, S2, ["amy_excitability"]], chunksize=1)
        grid, cond, noise, crit = r_grid.get(), r_cond.get(), r_noise.get(), r_crit.get()
    print(f"simulations {time.time() - t0:.0f} s")
    cond = {c["name"]: c for c in cond}
    h_reward = cond["healthy"]["reward"]
    for c in cond.values():
        c["reward_rel"] = c["reward"] / h_reward
        c["mdd_like"] = bool(c["persist_acc"] >= 0.5 and c["reward_rel"] <= 0.5)
    data = {
        "settings": {"S1": S1, "S2": S2, "left_out": LEFT_OUT, "lam": LAMS, "seeds": SEEDS, "trials_per_seed": TRIALS,
                     "event": wc.EVENT, "active_threshold": UP, "trial_seconds": T_EVENT,
                     "states": {"rest": "no region > 0.15",
                                "amy_led": "AMY or AI > 0.15, ACC and mPFC not",
                                "acc_led": "ACC and mPFC > 0.15", "other": "anything else"},
                     "mdd_like": "ACC persistence >= 0.5 and reward response <= 50% of healthy",
                     "amy_dwell": "time after event end until 100-ms mean AMY < 0.15 (capped at 29.5 s)"},
        "grid": grid, "conditions": cond, "noise": noise,
        "lam_crit_noise_free": {"S1": crit[0], "S2": crit[1], "only_amy": crit[2]},
    }
    C.save_json("p4_mdd_stress_subset", data)
    figure(C.load_json("p4_mdd_stress_subset"))
    print(f"done {time.time() - t0:.0f} s")


def figure(d):
    plt = C.plt
    fig, ax = plt.subplots(2, 3, figsize=(12.5, 7.8), layout="constrained")
    g = d["grid"]
    col = {"S1": C.INK, "S2": C.BLUE}

    a = ax[0, 0]
    for name in ("S1", "S2"):
        rows = [r for r in g if r["subset"] == name]
        lam = [r["lam"] for r in rows]
        a.plot(lam, [100 * r["states10"]["amy_led"] for r in rows], color=col[name], ls="--", marker="o", ms=3,
               label=f"{name}: amygdala-led")
        a.plot(lam, [100 * r["states10"]["acc_led"] for r in rows], color=col[name], marker="s", ms=3,
               label=f"{name}: ACC/mPFC-led")
    for name, v in d["lam_crit_noise_free"].items():
        if v is not None and name in col:
            a.axvline(v, color=col[name], lw=0.8, ls=":")
    a.axvspan(1.0, 1.5, color="#f1f0ec", lw=0, zorder=0)
    a.text(1.25, 50, "λ > 1:\nextrapolated", fontsize=7.5, color=C.INK_2, va="center", ha="center")
    a.text(0.70, 25, "dotted: noise-free\namygdala attractor\nappears (λ ≈ 0.72)", fontsize=7.5, color=C.INK_2,
           ha="right", va="top")
    a.set(xlabel="joint scale λ of the stress subset", ylabel="% of trials in state 8.5 s after the event",
          ylim=(-2, 102))
    a.legend(loc="upper left", fontsize=7.5)
    C.panel(a, "a", "State 8.5 s after a negative event")

    a = ax[0, 1]
    for name in ("S1", "S2"):
        rows = [r for r in g if r["subset"] == name]
        a.semilogy([r["lam"] for r in rows], [max(r["amy_dwell_median"], 0.02) for r in rows], color=col[name],
                   marker="o", ms=3, label=f"{name}, median")
        a.semilogy([r["lam"] for r in rows], [max(r["amy_dwell_p90"], 0.02) for r in rows], color=col[name],
                   ls=":", lw=1.2, label=f"{name}, 90th percentile")
    for name, v in d["lam_crit_noise_free"].items():
        if v is not None and name in col:
            a.axvline(v, color=col[name], lw=0.8, ls=":")
    a.axvspan(1.0, 1.5, color="#f1f0ec", lw=0, zorder=0)
    a.set(xlabel="joint scale λ", ylabel="amygdala active after event end (s)", ylim=(0.02, 40))
    a.legend(loc="upper left", fontsize=7.5)
    C.panel(a, "b", "How long the amygdala stays on")

    a = ax[0, 2]
    c = d["conditions"]
    x = np.arange(len(wc.REGIONS))
    prof = [("S1, amygdala-led (2.5-3 s)", c["S1"]["profile_amy_led_3s"], C.ORANGE),
            ("full MDD, ACC/mPFC-led (9.5-10.5 s)", c["full_mdd"]["profile_acc_led"], C.VIOLET)]
    for i, (text, pr, cl) in enumerate(prof):
        if pr is not None:
            a.bar(x + (i - 0.5) * 0.38, pr, width=0.36, color=cl, label=text)
    a.axhline(UP, color=C.MUTED, ls=":", lw=0.8)
    a.set_xticks(x, wc.REGIONS)
    a.set(ylabel="mean activity E", ylim=(0, 0.6))
    a.legend(loc="upper right", fontsize=7.5)
    a.grid(axis="x", visible=False)
    C.panel(a, "c", "Which regions carry each state")

    names = ["healthy", "only_amy", "S1"] + [f"S1+{x}" for x in LEFT_OUT] + ["S2"] + \
            [f"S2+{x}" for x in LEFT_OUT] + ["S1+acc_excitability+reward", "full_mdd"]
    short = {"healthy": "healthy", "only_amy": "AMY excitability only", "full_mdd": "full MDD (10 changes)",
             "acc_excitability": "ACC excit.", "acc_dmn": "ACC–DMN", "reward": "reward", "thalamic": "thalamic"}

    def lab(n):
        if n in short:
            return short[n]
        parts = n.split("+")
        return parts[0] + "".join(" + " + short[p] for p in parts[1:])

    y = np.arange(len(names))[::-1]
    a = ax[1, 0]
    a.barh(y + 0.2, [100 * c[n]["persist_acc"] for n in names], 0.38, color=C.VIOLET,
           label="ACC/mPFC state at 8.5 s")
    a.barh(y - 0.2, [100 * c[n]["active10"]["AMY"] for n in names], 0.38, color=C.ORANGE,
           label="amygdala active at 8.5 s")
    a.set_yticks(y, [lab(n) for n in names], fontsize=7.5)
    a.set(xlabel="% of 180 trials", xlim=(0, 105))
    a.grid(axis="y", visible=False)
    a.legend(loc="upper right", fontsize=7.5)
    C.panel(a, "d", "One left-out change added (λ = 1)")

    a = ax[1, 1]
    a.barh(y, [100 * c[n]["reward_rel"] for n in names], 0.6, color=C.INK_2)
    a.axvline(50, color=C.MUTED, ls=":", lw=0.8)
    a.set_yticks(y, [""] * len(names))
    a.set(xlabel="VS reward response (% of healthy)", xlim=(0, 110))
    a.grid(axis="y", visible=False)
    for yy, n in zip(y, names):
        if c[n]["mdd_like"]:
            a.text(c[n]["reward_rel"] * 100 + 2, yy, "MDD-like", va="center", fontsize=7.5, color=C.INK)
    C.panel(a, "e", "Reward response")

    a = ax[1, 2]
    for name, cl in (("only_amy", C.ORANGE), ("S1", C.INK), ("full_mdd", C.VIOLET)):
        rows = sorted((r for r in d["noise"] if r["name"] == name), key=lambda r: r["sigma_factor"])
        a.semilogy([r["sigma_factor"] for r in rows], [max(r["amy_dwell_median"], 0.02) for r in rows], color=cl,
                   marker="o", label=lab(name))
    a.axvline(1.0, color=C.MUTED, lw=0.8, ls=":")
    a.set(xlabel="noise amplitude (× model default σ = 0.012)",
          ylabel="median amygdala dwell (s; capped at 29.5 s)", ylim=(0.1, 40))
    a.legend(loc="lower left", fontsize=7.5)
    C.panel(a, "f", "Amygdala state lifetime vs noise (λ = 1)")
    C.save_fig(fig, "p4_mdd_stress_subset")


if __name__ == "__main__":
    main()
