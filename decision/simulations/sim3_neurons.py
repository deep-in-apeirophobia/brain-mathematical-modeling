"""Simulation 3: ramping and stepping single neurons.

Neurons are typed by their loadings: ramp-type load mainly on m1, step-type mainly on m2.
(a) Trial averages from stimulus onset (preferred choice). (b) Single trials of a step-type neuron sorted by latch
time. (c) Averages aligned to the latch. (d) Step-versus-ramp model comparison on simulated spikes, per neuron,
against the neuron's loading angle.
"""

import numpy as np

import common as C
import model7 as M
import style
from style import plt


def loglik(counts, rate, dt):
    lam = np.clip(rate, 0.1, None) * dt
    return np.sum(counts * np.log(lam) - lam)


def compare_step_ramp(counts, t_end, choice, dt, t0=0.05):
    """Per-neuron model comparison on single trials, one free parameter per trial in each model.

    Step: rate r0 before a trial-specific time, r_c (choice-specific, shared) after.
    Ramp: rate r0 + s t with a trial-specific slope s.
    Window: t0 to the trial's response. Returns total log-likelihood difference (step - ramp) per neuron.
    """
    n, T, N = counts.shape
    out = np.zeros(N)
    slopes = np.arange(-80, 161, 2.0)
    for k in range(N):
        segs = []
        for i in range(n):
            a, b = int(t0 / dt), int(min(t_end[i], T * dt) / dt)
            if b - a >= 8:
                segs.append((i, counts[i, a:b, k]))
        r0 = np.mean(np.concatenate([s[:int(0.1 / dt)] for _, s in segs])) / dt
        rc = {c: np.mean(np.concatenate([s[-int(0.05 / dt):] for i, s in segs if choice[i] == c])) / dt
              for c in (-1, 1)}
        ll_step = ll_ramp = 0.0
        for i, s in segs:
            L = len(s)
            t = (np.arange(L) + 0.5) * dt
            # step: best switch time on a 10-ms grid (including no switch)
            best = loglik(s, np.full(L, r0), dt)
            cs = np.concatenate([[0], np.cumsum(s)])
            lam0, lam1 = max(r0, 0.1) * dt, max(rc[choice[i]], 0.1) * dt
            for j in range(0, L, 2):
                n0, n1 = cs[j], cs[L] - cs[j]
                v = n0 * np.log(lam0) - j * lam0 + n1 * np.log(lam1) - (L - j) * lam1
                best = max(best, v)
            ll_step += best
            # ramp: best slope
            rates = r0 + slopes[:, None] * t[None, :]
            lam = np.clip(rates, 0.1, None) * dt
            ll_ramp += np.max(np.sum(s[None, :] * np.log(lam) - lam, axis=1))
        out[k] = ll_step - ll_ramp
    return out


def main():
    r = C.neuron_run()
    net = r["net"]
    dt = r["rec_dt"]
    rates = r["r"]                                     # trials x time x neurons (Hz)
    counts = C.spikes(rates, dt, seed=5)
    ch = r["choice"]
    tl = r["t_latch"]
    resp = ch != 0
    phi = np.degrees(np.arctan2(np.abs(net.m2), np.abs(net.m1)))
    mag = np.hypot(net.m1, net.m2)

    # trial-averaged rates for the preferred choice
    T = rates.shape[1]
    t = np.arange(T) * dt
    ramp_ids = [i for i in np.argsort(-np.abs(net.m1)) if phi[i] < 20][:3]
    step_ids = [i for i in np.argsort(-np.abs(net.m2)) if phi[i] > 70][:3]

    def pref_avg(i, sign_vec):
        pref = int(np.sign(sign_vec[i]))
        sel = resp & (ch == pref)
        return rates[sel, :, i].mean(0)

    # choice selectivity at the response for every neuron
    j_resp = np.clip(np.round(np.nan_to_num(r["rt"]) / dt).astype(int), 0, T - 1)
    r_at = rates[np.arange(len(ch)), j_resp, :]
    sel_idx = np.abs(r_at[resp & (ch == 1)].mean(0) - r_at[resp & (ch == -1)].mean(0))
    selective = sel_idx > 5.0

    use = resp
    dll = compare_step_ramp(counts[use], r["rt"][use], ch[use], dt)
    step_better = dll > 0
    frac_step = float(np.mean(step_better[selective]))
    frac_step_ramp_type = float(np.mean(step_better[selective & (phi < 45)]))
    frac_step_step_type = float(np.mean(step_better[selective & (phi >= 45)]))
    # the same comparison with the window ending 20 ms before the latch (deliberation only)
    dll_pre = compare_step_ramp(counts[use], tl[use] - 0.02, ch[use], dt)
    sb_pre = dll_pre > 0
    frac_step_pre = float(np.mean(sb_pre[selective]))
    frac_step_pre_ramp_type = float(np.mean(sb_pre[selective & (phi < 45)]))
    frac_step_pre_step_type = float(np.mean(sb_pre[selective & (phi >= 45)]))

    # rise of the averages: time for the trial-averaged preferred-choice rate to go from 10% to 90% of its change
    def rise_time(v):
        lo, hi = v[:int(0.05 / dt)].mean(), v[int(1.0 / dt):int(1.2 / dt)].mean()
        a = np.argmax(v > lo + 0.1 * (hi - lo))
        b = np.argmax(v > lo + 0.9 * (hi - lo))
        return (b - a) * dt
    rise_ramp = float(np.mean([rise_time(pref_avg(i, net.m1)) for i in ramp_ids]))
    rise_step = float(np.mean([rise_time(pref_avg(i, net.m2)) for i in step_ids]))
    # single-trial step: mean change across the latch within 40 ms, for step-type neurons (Hz)
    jumps = []
    for i in np.where(resp)[0]:
        j = int(round(tl[i] / dt))
        for k in step_ids:
            pref = np.sign(net.m2[k])
            if ch[i] == pref and j + 12 < T and j - 4 > 0:
                jumps.append(rates[i, j + 4:j + 12, k].mean() - rates[i, j - 4:j, k].mean())
    step_jump = float(np.mean(jumps))

    fig, ax = plt.subplots(1, 4, figsize=(11.5, 2.9))
    a = ax[0]
    shades = [1.0, 0.7, 0.45]
    for i, sh in zip(ramp_ids, shades):
        a.plot(t, pref_avg(i, net.m1), color=C.RAMP, alpha=sh, lw=1.3)
    for i, sh in zip(step_ids, shades):
        a.plot(t, pref_avg(i, net.m2), color=C.STEP, alpha=sh, lw=1.3, ls="--")
    a.plot([], [], color=C.RAMP, label="ramp-type (m₁)")
    a.plot([], [], color=C.STEP, ls="--", label="step-type (m₂)")
    a.set_xlim(0, 1.2)
    a.set_xlabel("time from stimulus onset (s)")
    a.set_ylabel("rate (Hz)")
    a.legend(loc="upper left")
    style.panel_label(a, "a", "Trial averages")

    a = ax[1]
    k = step_ids[0]
    pref = int(np.sign(net.m2[k]))
    idx = np.where(resp & (ch == pref))[0]
    idx = idx[np.argsort(tl[idx])][::max(1, len(idx) // 60)][:60]
    a.imshow(rates[idx, :int(1.2 / dt), k], aspect="auto", cmap="Blues", extent=(0, 1.2, len(idx), 0),
             interpolation="nearest")
    a.plot(tl[idx], np.arange(len(idx)) + 0.5, "|", color=style.RED, ms=3)
    a.set_xlabel("time from stimulus onset (s)")
    a.set_ylabel("trial (sorted by latch time)")
    a.grid(False)
    style.panel_label(a, "b", "Step-type neuron")

    a = ax[2]
    lags = np.arange(-int(0.4 / dt), int(0.2 / dt))
    for ids, vec, col, ls in [(ramp_ids, net.m1, C.RAMP, "-"), (step_ids, net.m2, C.STEP, "--")]:
        for kk, sh in zip(ids, shades):
            pref = int(np.sign(vec[kk]))
            rows = []
            for i in np.where(resp & (ch == pref))[0]:
                j = int(round(tl[i] / dt)) + lags
                if j[0] >= 0 and j[-1] < T:
                    rows.append(rates[i, j, kk])
            a.plot(lags * dt, np.mean(rows, 0), color=col, ls=ls, alpha=sh, lw=1.3)
    a.axvline(0, color=style.RED, lw=0.8, ls=":")
    a.set_xlabel("time from latch (s)")
    a.set_ylabel("rate (Hz)")
    style.panel_label(a, "c", "Aligned to the latch")

    a = ax[3]
    x = np.arange(2)
    w = 0.36
    v_full = [100 * frac_step_ramp_type, 100 * frac_step_step_type]
    v_pre = [100 * frac_step_pre_ramp_type, 100 * frac_step_pre_step_type]
    a.bar(x - w / 2, v_full, w, color=style.INK_2, label="window to response")
    a.bar(x + w / 2, v_pre, w, color=style.MUTED, label="window to latch")
    for xi, v in zip(list(x - w / 2) + list(x + w / 2), v_full + v_pre):
        a.text(xi, v + 1.5, f"{v:.0f}", ha="center", fontsize=7)
    a.set_xticks(x, ["ramp-type", "step-type"])
    a.set_ylim(0, 125)
    a.set_ylabel("neurons better fit by a step (%)")
    a.legend(loc="upper center", ncol=2, fontsize=6.5)
    style.panel_label(a, "d", "Step or ramp?")
    fig.tight_layout()
    style.save(fig, "sim3_neurons")

    res = dict(n_selective=int(selective.sum()), frac_step=frac_step, frac_step_ramp_type=frac_step_ramp_type,
               frac_step_step_type=frac_step_step_type, n_ramp_type_sel=int((selective & (phi < 45)).sum()),
               n_step_type_sel=int((selective & (phi >= 45)).sum()), rise_ramp=rise_ramp, rise_step=rise_step,
               step_jump=step_jump, max_rate_ramp=float(max(pref_avg(i, net.m1).max() for i in ramp_ids)),
               max_rate_step=float(max(pref_avg(i, net.m2).max() for i in step_ids)),
               base_rate=float(rates[:, :int(0.05 / dt), :].mean()), n_trials=int(use.sum()),
               corr_phi_dll=float(np.corrcoef(phi[selective], dll[selective])[0, 1]),
               frac_step_pre=frac_step_pre, frac_step_pre_ramp_type=frac_step_pre_ramp_type,
               frac_step_pre_step_type=frac_step_pre_step_type)
    style.save_results("sim3_neurons", res)
    print(res)


STEPC = style.BD
RAMPC = style.HEALTHY

if __name__ == "__main__":
    main()
