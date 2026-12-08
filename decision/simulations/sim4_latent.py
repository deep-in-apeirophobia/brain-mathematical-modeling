"""Simulation 4: latent trajectories and the neurally inferred commitment time (fixed-duration task).

Trials last 1 s, as in fixed-duration clicks tasks; if no latch occurs the choice is forced by the sign of k1.
(a) Trajectories in the (k1, k2) plane. (b) Angle between the input-driven and the commitment directions, estimated
from simulated spikes. (c) Inferred against true commitment time (cross-validated). (d) Distribution of commitment
times across the stimulus.
"""

import numpy as np

import common as C
import model7 as M
import style
from style import plt

DUR = 1.0


def input_mode(counts, res, dt, window=0.04):
    """Click-triggered change of population activity before the latch (spike counts), signed by click side."""
    R, L = res["R"], res["L"]
    n, T, N = counts.shape
    w = int(round(window / dt))
    acc = np.zeros(N)
    m = 0
    step = int(round(dt / M.DT))
    for i in range(n):
        tl = res["t_latch"][i] if np.isfinite(res["t_latch"][i]) else DUR
        for side, arr in ((1, R[i]), (-1, L[i])):
            for c in np.where(arr > 0)[0]:
                j = c // step
                if j - w < 0 or (c * M.DT + window) > tl or j + w >= T:
                    continue
                acc += side * (counts[i, j:j + w].mean(0) - counts[i, j - w:j].mean(0))
                m += 1
    u = acc / m
    return u / np.linalg.norm(u)


def main():
    p = M.Params()
    r = C.fixed_task(dur=DUR)
    net = r["net"]
    dt = r["rec_dt"]
    counts = C.spikes(r["r"], dt, seed=9).astype(float)
    tl = r["t_latch"]
    ch = r["choice_forced"]
    n = len(ch)
    latched = np.isfinite(tl)
    frac_latched = float(latched.mean())

    rng = np.random.default_rng(0)
    half = rng.permutation(n) < n // 2
    nTc = np.full(n, np.nan)
    sgn = np.zeros(n, int)
    for train in (half, ~half):
        u = C.commitment_mode(counts[train], tl[train], ch[train], dt)
        tt, ss = C.infer_commitment(counts[~train], u, dt, DUR)
        nTc[~train], sgn[~train] = tt, ss
    u_c = C.commitment_mode(counts, tl, ch, dt)
    u_in = input_mode(counts, r, dt)
    angle = float(np.degrees(np.arccos(np.clip(abs(u_c @ u_in), 0, 1))))
    # the same angle from the true rates instead of spikes (no Poisson noise)
    u_c_true = C.commitment_mode(r["r"].astype(float), tl, ch, dt)
    u_in_true = input_mode(r["r"].astype(float), r, dt)
    angle_true = float(np.degrees(np.arccos(np.clip(abs(u_c_true @ u_in_true), 0, 1))))
    # loading of the estimated modes on m1 and m2 (cosine)
    cos = lambda a, b: float(abs(a @ b) / np.linalg.norm(a) / np.linalg.norm(b))
    load = dict(uc_m1=cos(u_c, net.m1), uc_m2=cos(u_c, net.m2), uin_m1=cos(u_in, net.m1), uin_m2=cos(u_in, net.m2))

    both = latched & np.isfinite(nTc)
    err = nTc[both] - tl[both]
    hit = float(np.mean(np.isfinite(nTc[latched])))
    false_pos = float(np.mean(np.isfinite(nTc[~latched]))) if (~latched).any() else 0.0
    sign_agree = float(np.mean(sgn[both] == r["choice"][both]))
    corr = float(np.corrcoef(nTc[both], tl[both])[0, 1])

    fig, ax = plt.subplots(1, 4, figsize=(11.5, 2.9))
    a = ax[0]
    tt = np.arange(r["k1"].shape[1]) * dt
    show = np.where(latched)[0][:40]
    for i in show:
        col = C.RIGHT if ch[i] == 1 else C.LEFT
        a.plot(r["k1"][i], r["k2"][i], color=col, lw=0.5, alpha=0.6)
        j = int(round(tl[i] / dt))
        a.plot(r["k1"][i, j], r["k2"][i, j], "o", color=style.INK, ms=2)
    a.set_xlabel("κ₁ (integration mode)")
    a.set_ylabel("κ₂ (commitment mode)")
    style.panel_label(a, "a", "Latent trajectories")

    a = ax[1]
    a.bar([0, 1], [angle, angle_true], color=[style.INK_2, style.MUTED], width=0.6)
    for x, v in zip([0, 1], [angle, angle_true]):
        a.text(x, v + 2, f"{v:.0f}°", ha="center", fontsize=8)
    a.set_xticks([0, 1], ["from spikes", "from rates"])
    a.set_ylim(0, 100)
    a.axhline(90, color=style.MUTED, lw=0.6, ls=":")
    a.set_ylabel("angle: input vs commitment mode (°)")
    style.panel_label(a, "b", "Two directions")

    a = ax[2]
    a.plot(tl[both], nTc[both], "o", ms=2.5, color=style.INK, alpha=0.5)
    a.plot([0, DUR], [0, DUR], color=style.MUTED, lw=0.8)
    a.set_xlabel("true latch time (s)")
    a.set_ylabel("inferred commitment time (s)")
    a.text(0.03, 0.97, f"median |error| = {1000 * np.median(np.abs(err)):.0f} ms", transform=a.transAxes, va="top",
           fontsize=7)
    style.panel_label(a, "c", "Inferred commitment")

    a = ax[3]
    a.hist(nTc[np.isfinite(nTc)], np.arange(0, DUR + 0.11, 0.05), color=style.INK_2)
    a.axvline(DUR, color=style.RED, lw=0.8, ls="--")
    a.text(DUR, a.get_ylim()[1] * 0.95, " stimulus end", color=style.RED, fontsize=7, va="top")
    a.set_xlabel("inferred commitment time (s)")
    a.set_ylabel("trials")
    style.panel_label(a, "d", "Commitment times")
    fig.tight_layout()
    style.save(fig, "sim4_latent")

    res = dict(dur=DUR, n=n, frac_latched=frac_latched, angle_spikes=angle, angle_rates=angle_true, load=load,
               nTc_hit=hit, nTc_false=false_pos, nTc_median_abs_err=float(np.median(np.abs(err))),
               nTc_mean_err=float(np.mean(err)), nTc_corr=corr, nTc_sign_agree=sign_agree,
               latch_median=float(np.nanmedian(tl)), latch_q10=float(np.nanquantile(tl, 0.1)),
               latch_q90=float(np.nanquantile(tl, 0.9)), nTc_sd=float(np.nanstd(nTc)),
               acc_latched=float(np.mean(ch[latched] == np.sign(r["gamma"][latched]))),
               acc_unlatched=float(np.mean(ch[~latched] == np.sign(r["gamma"][~latched]))) if (~latched).any() else None)
    np.savez_compressed(style.RES_DIR / "sim4_nTc.npz", nTc=nTc, sgn=sgn)
    style.save_results("sim4_latent", res)
    print(res)


if __name__ == "__main__":
    main()
