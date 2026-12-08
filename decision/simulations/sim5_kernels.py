"""Simulation 5: psychophysical kernels.

(a) Reaction-time task: kernel aligned to the latch and to the response.
(b) Fixed-duration task: kernel from stimulus onset, with and without the latch.
(c) Fixed-duration task: kernel aligned to the neurally inferred commitment time of Simulation 4.
"""

from dataclasses import replace

import numpy as np

import common as C
import model7 as M
import style
from style import plt

DUR = 1.0


def window_mean(t, k, lo, hi):
    s = (t >= lo) & (t < hi)
    return float(np.mean(k[s]))


def main():
    p = M.Params()
    rt = C.rt_task()
    tA, kA_latch, nA = C.kernel(rt, rt["t_latch"])
    _, kA_resp, _ = C.kernel(rt, rt["rt"])
    peak_latch = float(tA[np.argmax(kA_latch)])
    peak_resp = float(tA[np.argmax(kA_resp)])
    pre_latch = window_mean(tA, kA_latch, -0.2, 0.0)
    post_latch = window_mean(tA, kA_latch, 0.03, 0.2)

    fx = C.fixed_task(dur=DUR)
    # onset kernels need many trials: weak evidence (|gamma| = 0.5), 8 chunks of 4000 trials, no recording
    def big(pp, seed0):
        ks, accs = [], []
        for c in range(8):
            g = np.random.default_rng(seed0 + c).choice(np.array([-0.5, 0.5]), 4000)
            rr = M.simulate(g, pp, seed=seed0 + 100 + c)
            tb_, k_ = C.onset_kernel(rr, DUR)
            ks.append(k_)
            accs.append(np.mean(rr["choice_forced"] == np.sign(g)))
            frac_l = np.mean(np.isfinite(rr["t_latch"]))
        k_all = np.array(ks)
        return tb_, k_all.mean(0), k_all.std(0) / np.sqrt(len(ks)), float(np.mean(accs)), float(frac_l)
    tb, kb, kb_se, acc_fixed_weak, frac_latched_weak = big(replace(p, t_max=DUR), 500)
    rng_ctrl = replace(p, t_max=DUR, theta=99.0)       # no latch: a perfect integrator read at the end
    _, kb_ctrl, kb_ctrl_se, acc_ctrl, _ = big(rng_ctrl, 600)
    early, late = float(kb[:2].mean()), float(kb[-2:].mean())
    early_c, late_c = float(kb_ctrl[:2].mean()), float(kb_ctrl[-2:].mean())

    d = np.load(style.RES_DIR / "sim4_nTc.npz")
    nTc = d["nTc"]
    tc, kc, nc = C.kernel(fx, nTc, window=(-0.4, 0.3), choice_key="choice_forced")
    pre_n = window_mean(tc, kc, -0.2, 0.0)
    post_n = window_mean(tc, kc, 0.05, 0.3)
    tt, kt, _ = C.kernel(fx, fx["t_latch"], window=(-0.4, 0.3), choice_key="choice_forced")
    post_true = window_mean(tt, kt, 0.03, 0.3)

    fig, ax = plt.subplots(1, 3, figsize=(10, 2.9))
    a = ax[0]
    a.plot(tA, kA_latch, color=style.HEALTHY, label="aligned to latch")
    a.plot(tA, kA_resp, color=style.AMBER, label="aligned to response")
    a.axvline(0, color=style.MUTED, lw=0.6)
    a.axhline(0, color=style.MUTED, lw=0.6)
    a.set_xlabel("time from event (s)")
    a.set_ylabel("choice-weighted residual clicks (Hz)")
    a.legend(loc="upper left")
    style.panel_label(a, "a", "Reaction-time task")

    a = ax[1]
    a.errorbar(tb, kb, yerr=kb_se, fmt="o-", color=style.INK, ms=3.5, capsize=0, label="with latch")
    a.errorbar(tb, kb_ctrl, yerr=kb_ctrl_se, fmt="s--", color=style.MUTED, ms=3.5, capsize=0, label="no latch")
    a.set_ylim(0, None)
    a.set_xlabel("time from stimulus onset (s)")
    a.set_ylabel("kernel (Hz)")
    a.legend(loc="lower left")
    style.panel_label(a, "b", "Fixed duration, onset")

    a = ax[2]
    a.plot(tc, kc, color=style.INK, label="inferred commitment")
    a.plot(tt, kt, color=style.MUTED, lw=1, label="true latch")
    a.axvline(0, color=style.MUTED, lw=0.6)
    a.axhline(0, color=style.MUTED, lw=0.6)
    a.set_xlabel("time from commitment (s)")
    a.set_ylabel("kernel (Hz)")
    a.legend(loc="upper left")
    style.panel_label(a, "c", "Fixed duration, commitment")
    fig.tight_layout()
    style.save(fig, "sim5_kernels")

    res = dict(peak_latch=peak_latch, peak_resp=peak_resp, pre_latch=pre_latch, post_latch=post_latch,
               onset_t=tb.tolist(), onset_k=kb.tolist(), onset_k_ctrl=kb_ctrl.tolist(), early=early, late=late,
               early_ctrl=early_c, late_ctrl=late_c, late_over_early=late / early, late_over_early_ctrl=late_c / early_c,
               acc_ctrl=acc_ctrl, acc_fixed_weak=acc_fixed_weak, frac_latched_weak=frac_latched_weak,
               onset_k_se=kb_se.tolist(),
               acc_fixed=float(np.mean(fx["choice_forced"] == np.sign(fx["gamma"]))),
               pre_nTc=pre_n, post_nTc=post_n, post_true=post_true, n_nTc=nc)
    style.save_results("sim5_kernels", res)
    print(res)


if __name__ == "__main__":
    main()
