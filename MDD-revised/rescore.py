"""Siegle 2007 amygdala curves rescored under one back-to-back trial train.

Replaces the isolated-trial scores in empirical.py as the headline comparison.
Every candidate, including the linear baselines, passes through the same
pipeline: word train -> AMY activity -> haemodynamic kernel -> scan midpoints
-> five-point temporal filter -> subtraction of each trial's first scan.

The published curve is one temporally smoothed group mean. Its late scans share
raw scans with the scans used for fitting, so "late" below is an extrapolation
within one smoothed curve and not an independent holdout.
"""
from itertools import product
import numpy as np
from circuit import BIN, params, save, simulate
from empirical import hrf, digitize
from mapping import parallel

TRIAL = 12.          # s, no gap between trials
WORD = 1.            # s into the trial
SCAN = 1.5           # s
TRIALS = 18          # 6 negative, 6 positive, 6 neutral per simulated run
SKIP = 3             # trials dropped at the start: 36 s of kernel history
FIT = slice(1, 5)    # scans 2 to 5 set the one free scale
LATE = slice(5, 8)
# Table 2 of the paper gives window-mean standard errors of .028 (left) and
# .037 (right) for the group difference. Single scans are at least as noisy.
SE = .03
FILTER = np.array([1, 2, 3, 2, 1]) / 9.   # assumed; the paper gives no weights
DECAY = np.geomspace(.05, 40., 81)
SHIFT = 0.           # s added to every scan time, for the sub-scan timing check in timing.py


def sequences(count, seed=2007):
    rng = np.random.default_rng(seed)
    return [rng.permutation(np.repeat([0, 1, 2], TRIALS // 3)) for _ in range(count)]


def scanner(peak=6, smooth=True):
    """Matrix from 10 ms AMY bins of one run to filtered scans."""
    grid = (np.arange(round(TRIALS * TRIAL / BIN)) + .5) * BIN
    mid = (np.arange(TRIALS * 8) + .5) * SCAN + SHIFT
    H = hrf(mid[:, None] - grid[None, :], peak) * BIN
    if smooth:
        F = np.zeros((len(mid), len(mid)))
        for k, w in zip(range(-2, 3), FILTER):
            F += w * np.eye(len(mid), k=k)
        H = F @ H
    return H


def epochs(bold, seq):
    """Negative-word trials, each referenced to its own first scan."""
    rows = []
    for i in np.flatnonzero(seq == 0):
        if SKIP <= i < TRIALS - 1:
            y = bold[..., 8 * i:8 * i + 8]
            rows.append(y - y[..., :1])
    return np.concatenate([np.atleast_2d(r) for r in rows])


def circuit(job):
    """Trial-locked response of one group. Returns [trial, scan]."""
    lam, g, noise, weak, paths, count, peak, smooth = job
    p = params(lam, gain=g, noise=noise)
    H = scanner(peak, smooth)
    out = []
    for k, seq in enumerate(sequences(count)):
        amp = np.where(seq == 0, 1.5, weak)
        stim = [('AMY', TRIAL * i + WORD, TRIAL * i + WORD + .2, a)
                for i, a in enumerate(amp) if a > 0]
        o, _ = simulate(p, stim, TRIALS * TRIAL, n=paths if noise else 1,
                        seed=31000 + k if noise else None)
        out.append(epochs(o[:, :, 1] @ H.T, seq))
    return np.concatenate(out)


def linear(kernel, weak, count, peak=6, smooth=True):
    """The same train through a fixed impulse response per word."""
    H = scanner(peak, smooth)
    n = H.shape[1]
    k = np.atleast_2d(kernel)
    out = []
    for seq in sequences(count):
        x = np.zeros((len(k), n))
        for i, kind in enumerate(seq):
            j = round((TRIAL * i + WORD) / BIN)
            m = min(k.shape[1], n - j)
            x[:, j:j + m] += (1. if kind == 0 else weak / 1.5) * k[:, :m]
        out.append(np.stack([epochs(r, seq).mean(0) for r in x @ H.T]))
    return np.mean(out, axis=0)


def kernels():
    t = (np.arange(6000) + .5) * BIN
    box = (t < .2).astype(float)
    return box, np.where(t < .2, 1., np.exp(-(t - .2)[None, :] / DECAY[:, None]))


def rmse(r):
    return float(np.sqrt(np.mean(np.square(r))))


def fit(shape, y, rows=FIT):
    a = shape[rows]
    return max(0., float(a @ y[rows]) / max(1e-20, float(a @ a)))


def score(shape, y, control=None, depressed=None, obs=None):
    """One non-negative scale. Early fit with late extrapolation, and a full fit."""
    s = fit(shape, y)
    full = fit(shape, y, slice(1, 8))
    d = dict(scale=s, prediction=s * shape, early=rmse(s * shape[FIT] - y[FIT]),
             late=rmse(s * shape[LATE] - y[LATE]), late_in_se=rmse(s * shape[LATE] - y[LATE]) / SE,
             full_scale=full, full=rmse(full * shape[1:] - y[1:]),
             full_in_se=rmse(full * shape[1:] - y[1:]) / SE)
    if control is not None:
        # Signed group curves under the scale fitted to the contrast.
        d['groups'] = dict(
            control=dict(prediction=s * control, error=rmse(s * control[1:] - obs['control'][1:])),
            depressed=dict(prediction=s * depressed, error=rmse(s * depressed[1:] - obs['depressed'][1:])))
    return d


def baselines(y, weak, count, peak=6, smooth=True):
    box, exp = kernels()
    brief = linear(box, weak, count, peak, smooth)[0]
    shapes = linear(exp, weak, count, peak, smooth)
    early = [rmse(fit(s, y) * s[FIT] - y[FIT]) for s in shapes]
    k = int(np.argmin(early))
    out = dict(brief=score(brief, y), decay=dict(tau=float(DECAY[k]), **score(shapes[k], y)))
    out['carry'] = dict(late=rmse(y[LATE] - y[4]), late_in_se=rmse(y[LATE] - y[4]) / SE)
    out['zero'] = dict(late=rmse(y[LATE]), full=rmse(y[1:]), full_in_se=rmse(y[1:]) / SE)
    return out


def bootstrap(c, d, y, rng, n=400):
    """Simulation uncertainty only: resample simulated trials within group."""
    late, full = [], []
    for _ in range(n):
        shape = d[rng.integers(0, len(d), len(d))].mean(0) - c[rng.integers(0, len(c), len(c))].mean(0)
        r = score(shape, y)
        late.append(r['late'])
        full.append(r['full'])
    return dict(late=np.quantile(late, [.025, .975]), full=np.quantile(full, [.025, .975]))


def cell(g, noise, weak, paths, count, obs, peak=6, smooth=True, boot=False, keys=('bilateral',)):
    c, d = [circuit((lam, g, noise, weak, paths, count, peak, smooth)) for lam in (0., 1.)]
    out = {}
    for key in keys:
        y = obs[key]['contrast']
        r = score(d.mean(0) - c.mean(0), y, c.mean(0), d.mean(0), obs[key])
        r.update(g=g, noise=noise, other_word=weak, trials=[len(c), len(d)])
        if boot and key == 'bilateral':
            r['simulation_interval'] = bootstrap(c, d, y, np.random.default_rng(91))
        out[key] = r
    return out if len(keys) > 1 else out[keys[0]]


def main_job(job):
    g, weak = job
    return cell(g, 1., weak, 12, 12, digitize(), boot=True, keys=('bilateral', 'left', 'right'))


def sweep_job(job):
    g, noise, weak = job
    return cell(g, noise, weak, 6, 8, digitize())


def hrf_job(job):
    g, weak, peak, smooth = job
    obs = digitize()
    y = obs['bilateral']['contrast']
    r = cell(g, 1., weak, 6, 8, obs, peak, smooth)
    b = baselines(y, weak, 8, peak, smooth)
    return dict(g=g, other_word=weak, peak=peak, smooth=smooth, late=r['late'], full=r['full'],
                brief_late=b['brief']['late'], brief_full=b['brief']['full'],
                decay_late=b['decay']['late'], decay_full=b['decay']['full'])


def readout(obs_rng_draws=400):
    """Sensitivity of the linear baselines to reading the published lines."""
    rng = np.random.default_rng(2027)
    box, _ = kernels()
    rows = []
    for weak in (0., .75):
        brief = linear(box, weak, 12)[0]
        late = [score(brief, digitize(rng)['bilateral']['contrast'])['late'] for _ in range(obs_rng_draws)]
        rows.append(dict(other_word=weak, brief_late=np.quantile(late, [.025, .5, .975])))
    return rows


if __name__ == '__main__':
    obs = digitize()
    y = obs['bilateral']['contrast']
    main = parallel(main_job, list(product([0., 2.], [0., .75])), 4)
    base = {str(w): {k: baselines(obs[k]['contrast'], w, 12) for k in ('bilateral', 'left', 'right')}
            for w in (0., .75)}
    sweep = parallel(sweep_job, list(product([0., 1., 2., 4.], [0., .5, .75, 1., 1.25], [0., .75])), 4)
    cases = parallel(hrf_job, list(product([0., 2.], [0., .75], [5, 6, 7], [False, True])), 4)
    save('rescore', dict(
        note='Late scans are an extrapolation within one smoothed curve, not an independent holdout.',
        se=SE, scan_midpoints_after_word=(np.arange(8) + .5) * SCAN - WORD, targets=obs,
        circuit=main, baselines=base, sweep=sweep, hrf_cases=cases, readout=readout()))
