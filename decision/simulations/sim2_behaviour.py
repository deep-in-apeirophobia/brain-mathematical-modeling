"""Simulation 2: behaviour in the reaction-time clicks task.

(a) Psychometric curve against the review's numbers. (b) Chronometric curve, correct and error trials.
(c) Decision variable at commitment; commitments below theta are premature. (d) Accuracy by DV at commitment.
"""

import numpy as np
from scipy.optimize import curve_fit

import common as C
import model7 as M
import style
from style import plt

REVIEW_P = {-1.5: 0.04, -0.5: 0.22, 0.5: 0.77, 1.5: 0.96}   # Section 5.2 of the review


def main():
    p = M.Params()
    r = C.rt_task()
    g, ch, rt = r["gamma"], r["choice"], r["rt"]
    resp = ch != 0
    beh = M.behaviour(r)
    correct = (ch == np.sign(g))

    logistic = lambda x, k, x0: 1 / (1 + np.exp(-k * (x - x0)))
    (k_slope, x0), _ = curve_fit(logistic, g[resp], (ch[resp] == 1).astype(float), p0=(2, 0))

    weak = resp & (np.abs(g) == 0.5)
    rt_corr_weak = float(np.mean(rt[weak & correct]))
    rt_err_weak = float(np.mean(rt[weak & ~correct]))
    acc = {float(v): float(np.mean(correct[resp & (np.abs(g) == v)])) for v in (0.5, 1.5, 3.0)}

    k1c = np.abs(r["k1_latch"])
    prem = resp & (k1c < p.theta)
    frac_prem = float(prem.sum() / resp.sum())
    acc_prem = float(np.mean(correct[prem]))
    acc_rest = float(np.mean(correct[resp & ~prem]))
    # premature commitments by decision time (tertiles of latch time)
    tl = r["t_latch"]
    q = np.nanquantile(tl[resp], [1 / 3, 2 / 3])
    terc = [resp & (tl <= q[0]), resp & (tl > q[0]) & (tl <= q[1]), resp & (tl > q[1])]
    prem_by_t = [float(np.mean(prem[s])) for s in terc]
    acc_by_t = [float(np.mean(correct[s])) for s in terc]

    fig, ax = plt.subplots(1, 4, figsize=(11, 2.9))
    a = ax[0]
    gg = np.linspace(-3.2, 3.2, 200)
    a.plot(gg, logistic(gg, k_slope, x0), color=style.MUTED, lw=1)
    a.plot([b["gamma"] for b in beh], [b["p_right"] for b in beh], "o", color=style.INK, label="model")
    a.plot(list(REVIEW_P), list(REVIEW_P.values()), "s", mfc="none", color=style.BD, label="review")
    a.set_xlabel("log click-rate ratio, log(r_R / r_L)")
    a.set_ylabel("P(choose right)")
    a.legend(loc="upper left")
    style.panel_label(a, "a", "Psychometric")

    a = ax[1]
    ag = np.unique(np.abs(g))
    for sel, col, lab in [(correct, style.INK, "correct"), (~correct, style.RED, "error")]:
        m = [np.mean(rt[resp & sel & (np.abs(g) == v)]) if np.sum(resp & sel & (np.abs(g) == v)) > 10 else np.nan
             for v in ag]
        a.plot(ag, m, "o-", color=col, label=lab)
    a.set_xlabel("|log(r_R / r_L)|")
    a.set_ylabel("mean RT (s)")
    a.legend()
    style.panel_label(a, "b", "Chronometric")

    a = ax[2]
    bins = np.linspace(0, 2.6, 53)
    a.hist(k1c[resp & ~prem], bins, color=style.MUTED, alpha=0.8, label="after θ")
    a.hist(k1c[prem], bins, color=style.RED, alpha=0.9, label="premature")
    a.axvline(p.theta, color=style.INK, lw=0.8, ls=":")
    a.set_xlabel("|κ₁| at commitment")
    a.set_ylabel("trials")
    a.legend(loc="upper left")
    style.panel_label(a, "c", "DV at commitment")

    a = ax[3]
    eb = np.array([0, 0.6, 0.9, 1.1, 1.3, 1.45, 1.6, 1.8, 2.0, 2.6])
    mids, accs, ns = [], [], []
    for lo, hi in zip(eb[:-1], eb[1:]):
        s = resp & (k1c >= lo) & (k1c < hi)
        if s.sum() >= 15:
            mids.append((lo + hi) / 2)
            accs.append(np.mean(correct[s]))
            ns.append(s.sum())
    a.plot(mids, accs, "o-", color=style.INK)
    a.axvline(p.theta, color=style.INK, lw=0.8, ls=":")
    a.set_ylim(0.4, 1.02)
    a.set_xlabel("|κ₁| at commitment")
    a.set_ylabel("P(correct)")
    style.panel_label(a, "d", "Accuracy")
    fig.tight_layout()
    style.save(fig, "sim2_behaviour")

    res = dict(beh=beh, logistic_slope=float(k_slope), logistic_x0=float(x0), acc=acc,
               rt_min=float(min(b["rt"] for b in beh)), rt_max=float(max(b["rt"] for b in beh)),
               rt_corr_weak=rt_corr_weak, rt_err_weak=rt_err_weak,
               no_resp=float(np.mean(~resp)), frac_prem=frac_prem, acc_prem=acc_prem, acc_rest=acc_rest,
               prem_by_t=prem_by_t, acc_by_t=acc_by_t, tercile_edges=[float(x) for x in q],
               k1_commit_mean=float(np.mean(k1c[resp])), k1_commit_sd=float(np.std(k1c[resp])),
               n_trials=int(len(g)))
    style.save_results("sim2_behaviour", res)
    print(res)


if __name__ == "__main__":
    main()
