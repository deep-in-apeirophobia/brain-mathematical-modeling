"""Shared runs and analysis helpers used by several simulations."""

from dataclasses import replace

import numpy as np

import model7 as M
import style

RIGHT = style.HEALTHY    # right choices / right-preferring units: blue
LEFT = style.BD          # left: orange
RAMP = style.HEALTHY
STEP = style.BD

_CACHE = {}


def rt_task(n_per=600, seed=11, p=M.Params(), record=None):
    """Reaction-time clicks task, six click-rate ratios."""
    key = ("rt", n_per, seed, p, record)
    if key not in _CACHE:
        g = np.repeat(M.GAMMAS, n_per)
        _CACHE[key] = M.simulate(g, p, seed=seed, record=record)
    return _CACHE[key]


def fixed_task(n=600, seed=21, dur=1.0, record="full", gammas=(-1.5, -0.5, 0.5, 1.5)):
    """Fixed-duration clicks task (stimulus of `dur` s, choice forced at the end if no latch)."""
    key = ("fixed", n, seed, dur, record, gammas)
    if key not in _CACHE:
        p = replace(M.Params(), t_max=dur)
        rng = np.random.default_rng(seed)
        g = rng.choice(np.array(gammas), n)
        _CACHE[key] = M.simulate(g, p, seed=seed, record=record)
    return _CACHE[key]


def residual_clicks(res):
    """Click difference minus its expectation for the trial's rates, per 1-ms step (clicks per step)."""
    p = M.Params()
    g = res["gamma"]
    rR = p.total_rate / (1 + np.exp(-g))
    expected = (2 * rR - p.total_rate) * M.DT
    return (res["R"] - res["L"]).astype(float) - expected[:, None]


def kernel(res, align, window=(-0.4, 0.2), choice_key="choice", smooth=0.02, mask=None):
    """Choice-weighted residual clicks around an event time per trial (s). Returns (t, kernel in clicks/s, n).

    Bins outside the stimulus are left out of the average, so each time point averages only trials with clicks there.
    """
    dclick = residual_clicks(res)
    n_steps = dclick.shape[1]
    ch = res[choice_key].astype(float)
    lags = np.arange(int(round(window[0] / M.DT)), int(round(window[1] / M.DT)))
    ok = np.isfinite(align) & (ch != 0)
    if mask is not None:
        ok &= mask
    idx = np.round(align[ok] / M.DT).astype(int)[:, None] + lags[None, :]
    valid = (idx >= 0) & (idx < n_steps)
    vals = np.where(valid, dclick[ok][np.arange(ok.sum())[:, None], np.clip(idx, 0, n_steps - 1)], np.nan)
    vals = vals * ch[ok][:, None]
    k = np.nanmean(vals, axis=0) / M.DT
    w = max(1, int(round(smooth / M.DT)))
    ks = np.convolve(np.nan_to_num(k), np.ones(w) / w, mode="same")
    return lags * M.DT, ks, int(ok.sum())


def onset_kernel(res, t_end, bin_s=0.1, choice_key="choice_forced"):
    """Kernel from stimulus onset in bins (fixed-duration task): mean choice-weighted residual clicks per second."""
    dclick = residual_clicks(res)
    ch = res[choice_key].astype(float)
    nb = int(round(t_end / bin_s))
    step = int(round(bin_s / M.DT))
    out = []
    for b in range(nb):
        out.append(np.mean(dclick[:, b * step:(b + 1) * step].sum(1) * ch) / bin_s)
    return (np.arange(nb) + 0.5) * bin_s, np.array(out)


def spikes(rates, dt, seed=0):
    rng = np.random.default_rng(seed)
    return rng.poisson(np.clip(rates, 0, None) * dt).astype(np.int16)


def neuron_run(n_per=150, seed=31, gammas=(-1.5, -0.5, 0.5, 1.5)):
    """Reaction-time task with the full population recorded (5-ms samples)."""
    key = ("neurons", n_per, seed, gammas)
    if key not in _CACHE:
        g = np.repeat(np.array(gammas), n_per)
        _CACHE[key] = M.simulate(g, M.Params(), seed=seed, record="full", rec_every=5)
    return _CACHE[key]


def smooth_counts(counts, width):
    """Boxcar-smooth spike counts along time (axis 1), width in samples."""
    k = np.ones(width) / width
    return np.apply_along_axis(lambda v: np.convolve(v, k, mode="same"), 1, counts)


def commitment_mode(counts, t_latch, choice, dt, pre=0.02, post=0.08):
    """Population direction that separates activity just after from just before the latch, signed by choice."""
    n, T, N = counts.shape
    d = []
    for i in np.where(np.isfinite(t_latch))[0]:
        j = int(round(t_latch[i] / dt))
        a, b = j - int(round(pre / dt)), j + int(round(post / dt))
        if a - 4 < 0 or b + 4 > T:
            continue
        d.append(choice[i] * (counts[i, b:b + 4].mean(0) - counts[i, a - 4:a].mean(0)))
    u = np.mean(d, 0)
    return u / np.linalg.norm(u)


def infer_commitment(counts, u, dt, t_stim, width=6, frac=0.5, hold=0.04):
    """Neurally inferred commitment time per trial: first time the projection on the commitment mode moves more
    than `frac` of the population-average jump away from its pre-stimulus-period baseline and stays there for `hold`.
    Returns (time, sign); NaN when no such crossing occurs before t_stim + 0.1 s."""
    z = smooth_counts(counts @ u, width) / dt          # Hz along the mode
    n, T = z.shape
    base = np.median(z[:, :int(0.1 / dt)])
    late = z[:, int((t_stim + 0.25) / dt):int((t_stim + 0.4) / dt)]
    jump = np.median(np.abs(late.mean(1) - base))
    out_t, out_s = np.full(n, np.nan), np.zeros(n, int)
    h = int(round(hold / dt))
    last = min(T - h, int((t_stim + 0.1) / dt))
    for i in range(n):
        dev = z[i] - base
        above = np.abs(dev) > frac * jump
        for j in range(int(0.05 / dt), last):
            if above[j:j + h].all() and np.all(np.sign(dev[j:j + h]) == np.sign(dev[j])):
                out_t[i] = j * dt
                out_s[i] = int(np.sign(dev[j]))
                break
    return out_t, out_s
