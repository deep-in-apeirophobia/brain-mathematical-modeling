"""Exploratory challenges to the main comparison, specified after the first fit."""
import json
import numpy as np

from forecasts import (BOUNDS, CUT, RESULTS, build, configs, ewma_forecast, interval,
                       marginals, pairs, person_mean, predict, save)
from observation import sensor, losses
from dynamics import process

NAMES = ['recovery', 'phase', 'duration', 'direct', 'matched']


def compare(y, cut, chosen, shrink, allow_gap):
    """Fixed selected laws. Compare available origins against targets even after missed days."""
    margin = marginals(y[:, :cut], shrink=shrink)
    preds = {k:predict(*build(chosen[k], margin), y) for k in NAMES}
    out = {}
    for h in (1, 3):
        ewma, _ = ewma_forecast(y, h, cut)
        ok = pairs(y, h, cut)
        if allow_gap:
            ok = (np.isfinite(ewma+y[:, h:]).all(2)
                  & (np.arange(ewma.shape[1]) >= cut-1))
        guesses = {'ewma':ewma, **{k:v[h][:, :-h, :2] for k,v in preds.items()}}
        mse = {k:person_mean(np.mean(((v-y[:, h:])/BOUNDS)**2, axis=2), ok)
               for k,v in guesses.items()}
        out[h] = dict(n=ok.any(1).sum(), pairs=ok.sum(), rmse_pct={k:100*np.sqrt(v.mean()) for k,v in mse.items()},
                      vs_ewma=interval((mse['recovery']-mse['ewma'])*1e4),
                      vs_matched=interval((mse['recovery']-mse['matched'])*1e4))
    return out


def bounds(y, selected):
    """Sharp bounds for paired loss on missing targets with known origins.

    The difference of squared errors is affine in the unknown target. Each
    component can therefore be minimized/maximized at support endpoints.
    """
    margin = marginals(y[:, :CUT])
    estimates = {k:predict(*build(selected[k], margin), y) for k in ('recovery','phase','matched')}
    out = {}
    for h in (1, 3):
        known = np.isfinite(y[:, :-h]).all(2) & (np.arange(y.shape[1]-h) >= CUT-1)
        actual = y[:, h:]/BOUNDS
        forecasts = {k:v[h][:, :-h, :2]/BOUNDS for k,v in estimates.items()}
        forecasts['ewma'] = ewma_forecast(y, h)[0]/BOUNDS
        a = forecasts.pop('recovery')
        rows = {}
        for k,b in forecasts.items():
            delta = lambda target: (a-target)**2-(b-target)**2
            limits = []
            for fn in (np.minimum, np.maximum):
                diff = np.where(np.isnan(actual), fn(delta(0), delta(1)), delta(actual))
                limits.append(person_mean(diff.mean(2), known).mean()*1e4)
            rows[k] = limits
        out[h] = dict(n=known.any(1).sum(), origins=known.sum(),
                      missing=(known & ~np.isfinite(actual).all(2)).sum(), vs=rows)
    return out


def selection_sensitivity(y):
    """Reselect on resampled participants. Margins held fixed throughout.

    Training responses from other people influence the fixed five pseudo-days.
    Compute validation and test loss for every candidate once, then resample
    whole paired rows of losses. No use of test loss for selection.
    """
    train = y[:, :CUT]
    valid = pairs(train, 1, 14)
    test = pairs(y, 1)
    inner = marginals(y[:, :14])
    outer = marginals(train)
    n = len(y)
    groups = {}
    for name, cfg, signals, shared in configs():
        if name not in ('recovery','direct','duration','phase','memoryless'):
            continue
        model = process(**cfg)
        for signal in signals:
            a = losses(model, sensor(model, inner, signal, shared), train)
            b = losses(model, sensor(model, outer, signal, shared), y)
            valid_rows = np.full(n,np.nan)
            test_rows = np.full(n,np.nan)
            valid_rows[valid.any(1)] = person_mean(a[:, 1:], valid)
            test_rows[test.any(1)] = person_mean(b[:, 1:], test)
            groups.setdefault(name, []).append((cfg, signal, valid_rows, test_rows))
    rng = np.random.default_rng(411)
    indices = rng.integers(n, size=(5000,n))
    sampled = {}
    out = {}
    for name, rows in groups.items():
        val = np.stack([r[2] for r in rows])
        held = np.stack([r[3] for r in rows])
        best = np.nanmean(val[:, indices], axis=2).argmin(0)
        sampled[name] = np.nanmean(held[best[:,None], indices], axis=1)
        out[name] = dict(winner_counts=np.bincount(best, minlength=len(rows)),
                         choices=[dict(**r[0], signal=r[1]) for r in rows])
    for name, scores in sampled.items():
        out[name]['nll_minus_recovery'] = np.quantile(scores-sampled['recovery'], [.025,.5,.975])
    out['duration_minus_memoryless'] = np.quantile(sampled['duration']-sampled['memoryless'], [.025,.5,.975])
    return out


def main():
    from empirical import load_data
    y = load_data()
    chosen = json.loads((RESULTS/'forecasts.json').read_text())['selection']
    result = dict(missing_origin=compare(y, CUT, chosen, 5., True),
                  weak_pool=compare(y, CUT, chosen, 1., False),
                  strong_pool=compare(y, CUT, chosen, 15., False),
                  missing_target_bounds=bounds(y, chosen), selection=selection_sensitivity(y))
    save('sensitivity', result)


if __name__ == '__main__':
    main()
