"""Simulation 6: latch sharpness and one-sided perturbation of the trigger units.

(a) Spread of the decision variable at commitment against beta, with theta as given (the ignition point moves) and
with theta lowered so the ignition point stays at the default. (b) Accuracy and RT against beta.
(c) Unilateral suppression or excitation of the left trigger unit: psychometric curves.
(d) RT and |k1| at commitment for left and right choices under suppression.
"""

from dataclasses import replace

import numpy as np
from scipy.optimize import curve_fit

import model7 as M
import sim1_latch as S1
import style
from style import plt

BETAS = [1.5, 2.5, 4, 6, 9, 12, 18, 24]
G4 = np.array([-1.5, -0.5, 0.5, 1.5])
BIASES = [-3.0, -1.5, 0.0, 1.5]


def run(p, n_per=300, seed=61, bias=(0.0, 0.0), gammas=G4):
    g = np.repeat(gammas, n_per)
    r = M.simulate(g, p, seed=seed, bias=bias)
    resp = r["choice"] != 0
    k1c = np.abs(r["k1_latch"][resp])
    correct = r["choice"] == np.sign(g)
    weak = resp & (np.abs(g) == 0.5)
    return dict(sd=float(np.std(k1c)), mean=float(np.mean(k1c)), acc_weak=float(np.mean(correct[weak])),
                acc=float(np.mean(correct[resp])), rt=float(np.mean(r["rt"][resp])),
                prem=float(np.mean(k1c < p.theta)), no_resp=float(np.mean(~resp))), r


def main():
    p = M.Params()
    ign0 = S1.ignition_point(p.beta, p.theta)
    rows = []
    for b in BETAS:
        off = S1.ignition_point(b, p.theta) - p.theta
        a, _ = run(replace(p, beta=b))
        c, _ = run(replace(p, beta=b, theta=ign0 - off))
        rows.append(dict(beta=b, ign_offset=off, given=a, matched=c, theta_matched=ign0 - off))
        print(b, a["sd"], c["sd"], flush=True)

    sd_m = np.array([r_["matched"]["sd"] for r_ in rows])
    bb = np.array(BETAS, float)
    (c_inv, floor), _ = curve_fit(lambda x, c, f: c / x + f, bb, sd_m, p0=(0.5, 0.2))
    # residual check of the 1/beta law
    pred = c_inv / bb + floor
    max_rel_dev = float(np.max(np.abs(pred - sd_m) / sd_m))

    logistic = lambda x, k, x0: 1 / (1 + np.exp(-k * (x - x0)))
    G6 = M.GAMMAS
    pert = []
    for bias in BIASES:
        _, r = run(p, n_per=400, seed=71, bias=(0.0, bias), gammas=G6)
        g, ch = r["gamma"], r["choice"]
        resp = ch != 0
        (k, x0), _ = curve_fit(logistic, g[resp], (ch[resp] == 1).astype(float), p0=(2, 0))
        prow = [float(np.mean(ch[resp & (g == v)] == 1)) for v in G6]
        rt_l = float(np.mean(r["rt"][resp & (ch == -1)]))
        rt_r = float(np.mean(r["rt"][resp & (ch == 1)]))
        k1_l = float(np.mean(np.abs(r["k1_latch"][resp & (ch == -1)])))
        k1_r = float(np.mean(np.abs(r["k1_latch"][resp & (ch == 1)])))
        # same-evidence comparison: trials with gamma = -0.5 (left is correct) and +0.5
        rt_lw = float(np.mean(r["rt"][resp & (g == -0.5)]))
        rt_rw = float(np.mean(r["rt"][resp & (g == 0.5)]))
        pert.append(dict(bias=bias, x0=float(x0), slope=float(k), p_right=prow, rt_left=rt_l, rt_right=rt_r,
                         k1_left=k1_l, k1_right=k1_r, rt_left_weak=rt_lw, rt_right_weak=rt_rw,
                         no_resp=float(np.mean(~resp))))
        print(bias, x0, rt_l, rt_r, k1_l, k1_r, flush=True)

    res = dict(rows=rows, c_inv=float(c_inv), floor=float(floor), max_rel_dev=max_rel_dev, ign0=ign0, pert=pert)
    style.save_results("sim6_latch", res)
    plot(res)


def plot(res):
    from matplotlib.ticker import NullFormatter
    rows, pert = res["rows"], res["pert"]
    bb = np.array([r_["beta"] for r_ in rows], float)
    sd_m = np.array([r_["matched"]["sd"] for r_ in rows])
    c_inv, floor = res["c_inv"], res["floor"]
    ticks = [1.5, 3, 6, 12, 24]
    fig, ax = plt.subplots(1, 4, figsize=(11.5, 2.9))
    a = ax[0]
    a.plot(bb, [r_["given"]["sd"] for r_ in rows], "o-", color=style.AMBER, label="θ as given")
    a.plot(bb, sd_m, "s-", color=style.INK, label="ignition point fixed")
    xx = np.linspace(1.3, 25, 200)
    a.plot(xx, c_inv / xx + floor, color=style.MUTED, lw=0.8, ls=":", label="c/β + floor")
    a.set_xscale("log")
    a.set_xticks(ticks, [f"{t:g}" for t in ticks])
    a.xaxis.set_minor_formatter(NullFormatter())
    a.set_xlabel("latch sharpness β")
    a.set_ylabel("SD of |κ₁| at commitment")
    a.legend(loc="upper right")
    style.panel_label(a, "a", "DV spread")

    a = ax[1]
    a.plot(bb, [100 * r_["matched"]["acc_weak"] for r_ in rows], "s-", color=style.INK, label="accuracy, |γ| = 0.5")
    a.set_ylim(70, 100)
    a.set_xscale("log")
    a.set_xticks(ticks, [f"{t:g}" for t in ticks])
    a.xaxis.set_minor_formatter(NullFormatter())
    a.set_ylabel("correct (%)")
    a.set_xlabel("β (ignition point fixed)")
    a2 = a.twinx()
    a2.plot(bb, [r_["matched"]["rt"] for r_ in rows], "o--", color=style.AQUA, label="mean RT")
    a2.set_ylim(0.5, 0.8)
    a2.set_ylabel("mean RT (s)", color=style.AQUA)
    a2.spines["right"].set_visible(True)
    a2.grid(False)
    h1, l1 = a.get_legend_handles_labels()
    h2, l2 = a2.get_legend_handles_labels()
    a.legend(h1 + h2, l1 + l2, loc="lower left")
    style.panel_label(a, "b", "Speed and accuracy")

    x = np.arange(len(pert))
    labels = [f"{p_['bias']:+g}" if p_["bias"] else "0" for p_ in pert]
    a = ax[2]
    a.plot(x, [p_["k1_left"] for p_ in pert], "o-", color=style.BD, label="left choices")
    a.plot(x, [p_["k1_right"] for p_ in pert], "s-", color=style.HEALTHY, label="right choices")
    a.set_xticks(x, labels)
    a.set_xlabel("extra input to the left trigger unit")
    a.set_ylabel("mean |κ₁| at commitment")
    a.legend(loc="upper right")
    style.panel_label(a, "c", "Evidence at commitment")

    a = ax[3]
    a.plot(x, [p_["rt_left_weak"] for p_ in pert], "o-", color=style.BD, label="γ = −0.5 (left correct)")
    a.plot(x, [p_["rt_right_weak"] for p_ in pert], "s-", color=style.HEALTHY, label="γ = +0.5 (right correct)")
    a.set_xticks(x, labels)
    a.set_xlabel("extra input to the left trigger unit")
    a.set_ylabel("mean RT (s)")
    a.legend(loc="upper right")
    style.panel_label(a, "d", "Reaction times")
    fig.tight_layout()
    style.save(fig, "sim6_latch")


if __name__ == "__main__":
    if "--plot" in __import__("sys").argv:
        plot(style.load_results("sim6_latch"))
    else:
        main()
