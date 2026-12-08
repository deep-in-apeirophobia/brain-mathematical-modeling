"""Simulation 3: from circuit gain to drift rate in a virtual cohort.

Two-stage model of a two-choice task.
  Stage 1 (circuit): one Wilson–Cowan E–I pair per option. Baseline input puts E at the
  midpoint of its sigmoid, where the slope is proportional to G. The stimulus adds
  mu*(1 +/- c). Rate noise is added after the sigmoid, so gain scales the signal but
  not the noise.
  Stage 2 (decision): an accumulator integrates E1 - E2, plus its own noise, until it
  reaches +/- a/2.
  RT = decision time + non-decision time Ter.

Each virtual participant has their own G, boundary and Ter. Two variants:
  A: the ADHD group has a lower mean G, nothing else.
  B: as A, plus lapses: runs of trials on which the task set of simulation 2 has dropped
     out and gain falls to a quarter (10% of trials in ADHD, 2% in controls).
In each variant the ADHD mean G is calibrated so the EZ-diffusion drift rate differs by
g = -0.63 (Karalunas et al. 2014); every other effect is a prediction.
"""

import numpy as np
import matplotlib.pyplot as plt
from scipy.optimize import brentq
from scipy.stats import exponnorm

import style
from style import ADHD, CONTROL, INK_2, MUTED, TREATED
from wc import WCParams, sigmoid

SENS = WCParams(w_EE=2.0, w_EI=2.5, w_IE=3.0, w_II=1.0)
MU, COH = 0.1, 0.1           # stimulus strength and coherence (keeps E near mid-sigmoid)
SIGMA = 0.02                 # rate noise in the sensory populations
KAPPA = 0.034                # accumulator gain (per ms)
S_ACC = 0.01                 # accumulator noise (per sqrt ms), independent of G
A0 = 0.47                    # mean boundary separation (accumulator units)
TER0, TER_SD = 350.0, 40.0   # non-decision time (ms)
G_SD, A_LOGSD = 0.06, 0.15   # between-person variability
N_PER_GROUP, N_TRIALS, N_REPS = 60, 300, 8
LAPSE_RUN = 3.0              # mean length of a lapse, in trials
LAPSE_GAIN = 0.25            # gain multiplier while the task set is down
TARGET_DRIFT_G = -0.63

PUBLISHED = {  # ADHD minus control, Hedges g / Cohen d
    "drift": (-0.63, "Karalunas et al. 2014"),
    "tau": (0.99, "Kofler et al. 2013"),
    "sd_rt": (0.76, "Kofler et al. 2013"),
    "boundary": (0.01, "Karalunas et al. 2014"),
    "ter": (-0.32, "Karalunas et al. 2014"),
}


def baseline_input():
    """Background input that puts E at its sigmoid midpoint when G = 1 and no stimulus."""
    def mismatch(Ib):
        E, I = 0.5, 0.3
        for _ in range(4000):
            E += 0.1 * (-E + sigmoid(SENS.w_EE * E - SENS.w_EI * I + Ib, SENS.a_E, SENS.theta_E))
            I += 0.05 * (-I + sigmoid(SENS.w_IE * E - SENS.w_II * I, SENS.a_I, SENS.theta_I))
        return SENS.w_EE * E - SENS.w_EI * I + Ib - SENS.theta_E
    return brentq(mismatch, -2, 6)


IB = baseline_input()


def run_trials(G, a, ter, seed, dt=1.0, tmax=4000.0):
    """G, a, ter: arrays with one entry per trial. Returns RT (ms, nan if no response)
    and whether the response was correct."""
    rng = np.random.default_rng(seed)
    n = len(G)
    p = SENS
    # start each pair at its own pre-stimulus fixed point
    E = np.full((2, n), 0.5); I = np.full((2, n), 0.3)
    for _ in range(600):
        E += 0.1 * (-E + sigmoid(p.w_EE * E - p.w_EI * I + IB, p.a_E, p.theta_E, G))
        I += 0.05 * (-I + sigmoid(p.w_IE * E - p.w_II * I, p.a_I, p.theta_I, G))
    stim = np.array([MU * (1 + COH), MU * (1 - COH)])[:, None]
    X = np.zeros(n)
    rt = np.full(n, np.nan); correct = np.zeros(n, bool)
    qE = SIGMA * np.sqrt(dt / p.tau_E); qI = SIGMA * np.sqrt(dt / p.tau_I)
    idx = np.arange(n)  # trials still deciding; finished ones are dropped every 100 ms
    for k in range(int(tmax / dt)):
        g = G[idx]
        dE = (-E + sigmoid(p.w_EE * E - p.w_EI * I + IB + stim, p.a_E, p.theta_E, g)) / p.tau_E
        dI = (-I + sigmoid(p.w_IE * E - p.w_II * I, p.a_I, p.theta_I, g)) / p.tau_I
        m = len(idx)
        E += dt * dE + qE * rng.standard_normal((2, m))
        I += dt * dI + qI * rng.standard_normal((2, m))
        X += KAPPA * dt * (E[0] - E[1]) + S_ACC * np.sqrt(dt) * rng.standard_normal(m)
        open_ = np.isnan(rt[idx])
        hit = open_ & (np.abs(X) >= a[idx] / 2)
        rt[idx[hit]] = (k + 1) * dt + ter[idx[hit]]
        correct[idx[hit]] = X[hit] > 0
        if k % 100 == 99:
            keep = np.isnan(rt[idx])
            if not keep.any():
                break
            idx, E, I, X = idx[keep], E[:, keep], I[:, keep], X[keep]
    return rt, correct


def ez_diffusion(pc, mrt, vrt, n, s=0.1):
    """EZ-diffusion (Wagenmakers et al. 2007). RTs in seconds."""
    pc = min(max(pc, 0.5 + 1 / (2 * n)), 1 - 1 / (2 * n))
    L = np.log(pc / (1 - pc))
    x = L * (L * pc ** 2 - L * pc + pc - 0.5) / vrt
    v = np.sign(pc - 0.5) * s * x ** 0.25
    a = s ** 2 * L / v
    y = -v * a / s ** 2
    mdt = (a / (2 * v)) * (1 - np.exp(y)) / (1 + np.exp(y))
    return v, a, mrt - mdt


def summarise(rt_ms, correct):
    ok = ~np.isnan(rt_ms)
    rts = rt_ms[ok & correct] / 1000.0
    pc = correct[ok].mean()
    v, a, ter = ez_diffusion(pc, rts.mean(), rts.var(), ok.sum())
    K, mu, sig = exponnorm.fit(rts)
    return {"accuracy": pc, "mean_rt": rts.mean(), "sd_rt": rts.std(),
            "drift": v, "boundary": a, "ter": ter,
            "mu": mu, "sigma": sig, "tau": K * sig}


def cohort(G_mean, seed, lapse=0.0, n=N_PER_GROUP):
    """One group of virtual participants. `lapse` is the long-run fraction of trials on
    which the task set has dropped out (simulation 2); lapses come in runs (two-state
    Markov chain, mean run LAPSE_RUN trials) and multiply the gain by LAPSE_GAIN."""
    rng = np.random.default_rng(seed)
    G = np.clip(rng.normal(G_mean, G_SD, n), 0.3, None)
    a = A0 * np.exp(rng.normal(0, A_LOGSD, n))
    ter = rng.normal(TER0, TER_SD, n)
    q_out = 1.0 / LAPSE_RUN
    q_in = lapse * q_out / (1 - lapse) if lapse > 0 else 0.0
    state = np.zeros((n, N_TRIALS), bool)
    state[:, 0] = rng.random(n) < lapse
    for t in range(1, N_TRIALS):
        u = rng.random(n)
        state[:, t] = np.where(state[:, t - 1], u >= q_out, u < q_in)
    G_trial = G[:, None] * np.where(state, LAPSE_GAIN, 1.0)
    rt, cor = run_trials(G_trial.ravel(), np.repeat(a, N_TRIALS),
                         np.repeat(ter, N_TRIALS), seed=seed + 1)
    rt = rt.reshape(n, N_TRIALS); cor = cor.reshape(n, N_TRIALS)
    people = [summarise(rt[i], cor[i]) for i in range(n)]
    out = {k: np.array([p[k] for p in people]) for k in people[0]}
    out["omissions"] = np.isnan(rt).mean(axis=1)
    return out, rt, cor


def hedges_g(x_adhd, x_ctrl):
    n1, n2 = len(x_adhd), len(x_ctrl)
    sp = np.sqrt(((n1 - 1) * x_adhd.var(ddof=1) + (n2 - 1) * x_ctrl.var(ddof=1)) / (n1 + n2 - 2))
    return (x_adhd.mean() - x_ctrl.mean()) / sp * (1 - 3 / (4 * (n1 + n2) - 9))


MEASURES = ["drift", "tau", "sd_rt", "boundary", "ter", "accuracy", "mean_rt"]


def effects(reps_a, reps_b):
    """Hedges g of every measure, group a minus group b, one value per replicate."""
    return {m: np.array([hedges_g(a[0][m], b[0][m]) for a, b in zip(reps_a, reps_b)])
            for m in MEASURES}


def calibrate(variant, ctrl_reps):
    """Find the ADHD mean gain whose average drift effect equals TARGET_DRIFT_G, by linear
    interpolation over a grid run with common random numbers."""
    rows = []
    for Gm in G_GRID:
        reps = [cohort(Gm, seed=100 * r + 50, lapse=variant["lapse_adhd"]) for r in range(N_REPS)]
        e = effects(reps, ctrl_reps)
        rows.append((Gm, {m: float(v.mean()) for m, v in e.items()}))
    d = np.array([r[1]["drift"] for r in rows])
    order = np.argsort(d)
    G_star = float(np.interp(TARGET_DRIFT_G, d[order], np.array(G_GRID)[order]))
    return G_star, rows


VARIANTS = {
    "A": {"label": "A: lower gain", "lapse_ctrl": 0.0, "lapse_adhd": 0.0},
    "B": {"label": "B: lower gain + lapses", "lapse_ctrl": 0.02, "lapse_adhd": 0.10},
}
G_GRID = [0.86, 0.90, 0.94, 0.98, 1.0]


def main():
    results = {}
    for key, var in VARIANTS.items():
        ctrl = [cohort(1.0, seed=100 * r, lapse=var["lapse_ctrl"]) for r in range(N_REPS)]
        G_star, grid_rows = calibrate(var, ctrl)
        adhd = [cohort(G_star, seed=100 * r + 50, lapse=var["lapse_adhd"]) for r in range(N_REPS)]
        # medication: the same people with gain and lapse rate restored to control levels
        treated = [cohort(1.0, seed=100 * r + 50, lapse=var["lapse_ctrl"]) for r in range(N_REPS)]
        eff = effects(adhd, ctrl)
        eff_tx = effects(treated, adhd)
        results[key] = {
            "label": var["label"], "G_adhd": G_star, "grid": grid_rows,
            "lapse_ctrl": var["lapse_ctrl"], "lapse_adhd": var["lapse_adhd"],
            "omissions": {name: float(np.mean([r[0]["omissions"].mean() for r in reps]))
                          for name, reps in [("control", ctrl), ("adhd", adhd)]},
            "effects": {m: {"mean": float(v.mean()), "min": float(v.min()), "max": float(v.max())}
                        for m, v in eff.items()},
            "treatment_effects": {m: {"mean": float(v.mean()), "min": float(v.min()),
                                      "max": float(v.max())} for m, v in eff_tx.items()},
            "group_means": {name: {m: float(np.mean([r[0][m].mean() for r in reps]))
                                   for m in MEASURES + ["mu", "sigma"]}
                            for name, reps in [("control", ctrl), ("adhd", adhd)]},
            "_reps": (ctrl, adhd),
        }
        print(key, f"G_adhd={G_star:.3f}",
              {m: round(results[key]["effects"][m]["mean"], 2) for m in MEASURES})

    bins = np.linspace(0.3, 2.4, 64)
    hist = {}
    for key in results:
        ctrl, adhd = results[key]["_reps"]
        hist[key] = {name: np.histogram(np.concatenate([r[1][r[2]] for r in reps]) / 1000,
                                        bins=bins, density=True)[0].tolist()
                     for name, reps in [("control", ctrl), ("adhd", adhd)]}
    for key in results:
        results[key].pop("_reps")
    out = {"variants": results, "hist": hist, "bins": bins.tolist(),
           "n_per_group": N_PER_GROUP, "n_trials": N_TRIALS,
           "n_reps": N_REPS, "G_sd": G_SD, "lapse_run": LAPSE_RUN, "lapse_gain": LAPSE_GAIN,
           "published": {k: {"g": v[0], "source": v[1]} for k, v in PUBLISHED.items()},
           "settings": {"mu": MU, "coherence": COH, "sigma": SIGMA, "kappa": KAPPA,
                        "s_acc": S_ACC, "a0": A0, "ter_ms": TER0}}
    style.save_results("sim3_decision", out)
    plot(out)


def plot(out):
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 2.9), constrained_layout=True,
                             gridspec_kw={"width_ratios": [1, 1.2]})
    ax = axes[0]
    bins = np.array(out["bins"])
    for name, col, lab in [("control", CONTROL, "control"), ("adhd", ADHD, "ADHD-like (model A)")]:
        ax.step(bins[:-1], out["hist"]["A"][name], where="post", color=col, lw=1.5, label=lab)
    gm = out["variants"]["A"]["group_means"]
    ax.text(1.25, 1.25, f"mean RT: {gm['control']['mean_rt']*1000:.0f} → {gm['adhd']['mean_rt']*1000:.0f} ms\n"
                        f"τ: {gm['control']['tau']*1000:.0f} → {gm['adhd']['tau']*1000:.0f} ms\n"
                        f"accuracy: {gm['control']['accuracy']*100:.0f}% → {gm['adhd']['accuracy']*100:.0f}%",
            fontsize=7, color=INK_2)
    ax.set_xlabel("reaction time, correct trials (s)"); ax.set_ylabel("density")
    ax.set_title("(a) Pooled RT distributions shift only slightly", loc="left")
    ax.legend(loc="upper right")

    ax = axes[1]
    order = ["drift", "tau", "sd_rt", "boundary", "ter"]
    names = {"drift": "drift rate v (calibrated)", "tau": "ex-Gaussian τ", "sd_rt": "RT SD",
             "boundary": "boundary a", "ter": "non-decision Ter"}
    y = np.arange(len(order))[::-1].astype(float)
    ax.axvline(0, color=MUTED, lw=0.8)
    for yi, k in zip(y, order):
        for dy, key, col in [(0.2, "A", MUTED), (0.0, "B", CONTROL)]:
            e = out["variants"][key]["effects"][k]
            ax.plot([e["min"], e["max"]], [yi + dy] * 2, color=col, lw=1.4)
            ax.plot(e["mean"], yi + dy, "o", ms=5.5, color=col, mec="white", mew=1)
        ax.plot(out["published"][k]["g"], yi - 0.2, "D", ms=5, mfc="white", mec=INK_2, mew=1.3)
    ax.set_yticks(y); ax.set_yticklabels([names[k] for k in order])
    ax.grid(axis="y", visible=False)
    ax.set_xlabel("effect size g (ADHD − control)")
    ax.plot([], [], "o", color=MUTED, label=VARIANTS["A"]["label"])
    ax.plot([], [], "o", color=CONTROL, label=VARIANTS["B"]["label"])
    ax.plot([], [], "D", mfc="white", mec=INK_2, label="published")
    ax.legend(loc="upper right", fontsize=6.5)
    ax.set_xlim(-1.4, 1.6)
    ax.set_title("(b) Model vs. published effect sizes", loc="left")
    style.save(fig, "sim3_decision")


if __name__ == "__main__":
    import sys
    if "--plot" in sys.argv:
        plot(__import__("json").loads((style.RES_DIR / "sim3_decision.json").read_text()))
    else:
        main()
