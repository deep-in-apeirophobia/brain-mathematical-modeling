"""Forward-only candidate selection, common test rows, aggregate paired scores."""
import json
from pathlib import Path

import numpy as np

from dynamics import process, orbit
from observation import BOUNDS, marginals, sensor, predict, losses

HERE = Path(__file__).resolve().parent
RESULTS = HERE / 'results'
CUT = 28
LEVELS = np.ceil(np.array([1/3, .2, .4])[:, None]*BOUNDS).astype(int)
SIGNAL = [.15, .4, .65, .8]
RHO = [.4, .72, .9, .97]
SCALES = [2, 6, 18, 42]


def save(name, value):
    def plain(v):
        if isinstance(v, np.ndarray):
            return v.tolist()
        return v.item()
    (RESULTS / (name+'.json')).write_text(
        json.dumps(value, default=plain, allow_nan=False, indent=2)+'\n')


def pairs(y, h, cut=CUT):
    """Include origins >= cut (1-based), require both scores at both endpoints."""
    ok = np.isfinite(y).all(2)
    return ok[:, :-h] & ok[:, h:] & (np.arange(y.shape[1]-h) >= cut-1)


def person_mean(values, ok):
    n = ok.sum(1)
    return np.where(ok, values, 0).sum(1)[n > 0] / n[n > 0]


def interval(delta, seed=146):
    rng = np.random.default_rng(seed)
    means = rng.choice(delta, (10000, len(delta))).mean(1)
    # Range of the mean when any one person is left out: a check on single-person influence.
    without = (delta.sum()-delta)/(len(delta)-1)
    return dict(mean=delta.mean(), ci=np.quantile(means, [.025, .975]),
                leave_one_out=[without.min(), without.max()],
                lower=int((delta < 0).sum()), n=len(delta))


def configs():
    yield 'marginal', dict(family='recovery', speed=.4, direct=True), [0], 0.
    yield 'phase', dict(family='phase'), SIGNAL, 0.
    yield 'weak_phase', dict(family='phase'), [0.,.01,.05,.1]+SIGNAL, 0.
    for rho in RHO:
        for name, options in [('recovery', {}), ('direct', dict(direct=True)),
                              ('original_brake', dict(original_brake=True)),
                              ('shared', {}), ('direct_shared', dict(direct=True))]:
            yield name, dict(family='recovery', speed=rho, **options), SIGNAL, .15 if name in ('shared','direct_shared') else 0.
        yield 'hybrid', dict(family='hybrid', speed=rho), SIGNAL, 0.
    for speed in SCALES:
        for shape in [.6, 1., 1.8]:
            name = 'memoryless' if shape == 1 else 'duration'
            yield name, dict(family='spells', speed=speed, shape=shape), SIGNAL, 0.


def select(train):
    """Inner validation over complete next-day pairs. No test days passed here."""
    inner = 14
    margins = marginals(train[:, :inner])
    ok = pairs(train, 1, inner)
    grid = {}
    for name, kwargs, signals, shared in configs():
        model = process(**kwargs)
        for signal in signals:
            obs = sensor(model, margins, signal, shared)
            nll = losses(model, obs, train)
            score = person_mean(nll[:, 1:], ok).mean()
            grid.setdefault(name, []).append(dict(process=kwargs, signal=signal,
                                                  shared=shared, validation=score))
    return {k:min(v, key=lambda a:a['validation']) for k,v in grid.items()}, grid


def build(spec, margins):
    model = process(**spec['process'])
    return model, sensor(model, margins, spec['signal'], spec['shared'])


def ewma_forecast(y, h, cut=CUT):
    """Select a separate smoothing weight per output using training pairs only."""
    from empirical import ewma
    grid = np.array([.1, .2, .3, .5, .7, .9, 1.])
    candidates = np.stack([ewma(y, a)[:, :-h] for a in grid])
    train = pairs(y[:, :cut], h, 1)
    scores = []
    for pred in candidates:
        err = (pred[:, :cut-h] - y[:, h:cut])**2
        scores.append([person_mean(v, train).mean() for v in err.transpose(2, 0, 1)])
    best = np.argmin(scores, axis=0)
    return np.stack([candidates[i, ..., j] for j, i in enumerate(best)], -1), grid[best]


def baselines(y, h, cut=CUT):
    """OLS, shared coefficients, per-person intercept via centering. Common ranges."""
    x = y / BOUNDS
    center = np.nanmean(x[:, :cut], axis=1, keepdims=True)
    z = x-center
    a, b = z[:, :-h], z[:, h:]
    fit = np.isfinite(a+b).all(2) & (np.arange(a.shape[1])+h < cut)
    u, v = a[fit], b[fit]
    coef = np.linalg.lstsq(u, v, rcond=None)[0]
    axis = np.linalg.svd(u@coef, full_matrices=False)[2][0]
    diag = (u*v).sum(0)/(u*u).sum(0)
    # Richer own-history model with recency weighting, using only observations to date.
    total = np.zeros_like(z[:, 0])
    count = np.zeros_like(total)
    smooth = np.empty_like(a)
    for t, row in enumerate(a.transpose(1, 0, 2)):
        total = .8*total + np.nan_to_num(row)
        count = .8*count + np.isfinite(row)
        smooth[:, t] = total/np.maximum(count, 1e-10)
    features = np.stack([a, smooth], -1)
    richer = np.stack([features[..., j, :] @ np.linalg.lstsq(
        features[fit][:, j, :], v[:, j], rcond=None)[0] for j in range(2)], -1)
    guesses = dict(mean=np.zeros_like(a), persistence=a, own=a*diag, history=richer,
                   rank_one=a@coef@np.outer(axis, axis), var=a@coef)
    preds = {k:np.clip(center + guess, 0, 1)*BOUNDS for k,guess in guesses.items()}
    preds['ewma'], _ = ewma_forecast(y, h, cut)
    return preds


def evaluate(y, outputs, h, cut=CUT):
    ok = pairs(y, h, cut)
    target = y[:, h:]
    rows = baselines(y, h, cut)
    rows.update({k:v[h][:, :-h, :2] for k,v in outputs.items()})
    per = {}
    result = {}
    for k, pred in rows.items():
        square = (pred-target)**2
        loss = person_mean((square/BOUNDS**2).mean(2), ok)
        per[k] = loss
        result[k] = dict(rmse_pct=100*np.sqrt(loss.mean()),
                         rmse=[np.sqrt(person_mean(v, ok).mean()) for v in square.transpose(2,0,1)],
                         mae=[person_mean(v, ok).mean() for v in np.sqrt(square).transpose(2,0,1)])
    nll = {k:person_mean(v[h][:, :-h, -1], ok) for k,v in outputs.items()}
    for k, loss in per.items():
        result[k]['vs_history'] = interval(1e4*(loss-per['history']))
        result[k]['vs_own'] = interval(1e4*(loss-per['own']))
        for ref in ('ewma', 'recovery'):
            result[k]['vs_'+ref] = interval(1e4*(loss-per[ref]))
        if k in nll:
            result[k]['nll'] = nll[k].mean()
            result[k]['vs_recovery_nll'] = interval(nll[k]-nll['recovery'])
            result[k]['vs_marginal_nll'] = interval(nll[k]-nll['marginal'])
    return dict(people=ok.any(1).sum(), pairs=ok.sum(), models=result, ewma_alpha=ewma_forecast(y,h,cut)[1])


def review_scale(y, outputs, h):
    """Compare using the review's participant-SD loss and narrower eligibility."""
    from empirical import score_forecasts, baseline_losses
    reference = baseline_losses(y, h)
    rows = {}
    scaled = {}
    forecasts = {k:v[h][:, :-h, :2] for k,v in outputs.items()}
    forecasts['ewma'] = ewma_forecast(y, h)[0]
    for name,pred in forecasts.items():
        aligned = np.full_like(y, np.nan)
        aligned[:, h:] = pred
        score = score_forecasts(aligned, y, h)
        mse = score['per_participant_mse']
        scaled[name] = mse
        sub = score['participants']
        subset = pairs(y,h)[sub]
        balanced = person_mean(np.mean(((pred[sub]-y[sub,h:])/BOUNDS)**2, axis=2), subset)
        rows[name] = dict(range_rmse_pct=100*np.sqrt(balanced.mean()), rmse=score['rmse'], vs_own=interval(mse-reference['ar_separate']),
                          vs_rank_one=interval(mse-reference['rank_one']))
    for name in rows:
        rows[name]['vs_ewma'] = interval(scaled[name]-scaled['ewma'])
        rows[name]['median_person_mse'] = np.median(scaled[name])
    return dict(models=rows, people=score['n_people'], pairs=score['n_pairs'])


def run(y):
    selected, grid = select(y[:, :CUT])
    save('selection', grid)
    # Sensitivity added after inspecting the first results. Isolate the readout
    # by fixing recovery and signal parameters to the circuit's selected values.
    matched = {**selected['recovery']['process'], 'direct': True}
    selected['matched'] = {**selected['recovery'], 'process': matched, 'post_hoc': True,
                           'validation': next(g['validation'] for g in grid['direct']
                                              if g['process'] == matched
                                              and g['signal'] == selected['recovery']['signal'])}
    selected['long_tail'] = {**selected['duration'], 'process': {
        **selected['duration']['process'], 'cap': 42}, 'post_hoc': True, 'validation': None}
    print('Selected', selected, flush=True)
    margins = marginals(y[:, :CUT])
    outputs = {}
    for name, spec in selected.items():
        model, obs = build(spec, margins)
        outputs[name] = predict(model, obs, y, levels=LEVELS)
    from controls import ordinal
    outputs['ordinal'], kernel = ordinal(y, CUT, LEVELS)
    result = dict(period=orbit()[0], selection=selected, ordinal=kernel,
                  scores={h:evaluate(y, outputs, h) for h in (1, 3)},
                  review_scale={h:review_scale(y, outputs, h) for h in (1, 3)})
    save('forecasts', result)
    return outputs


if __name__ == '__main__':
    from empirical import load_data
    from alerts import assess
    y = load_data()
    outputs = run(y)
    save('alerts', assess(y, outputs))
