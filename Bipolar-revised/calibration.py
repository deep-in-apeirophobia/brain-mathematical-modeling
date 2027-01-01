"""What does each diary comparison look like when a known model produced the data?

A person's cut points come from 14 or 28 of their own days. That is shorter than
one 49-day cycle, so the cut points absorb part of any slow state and the filter
then has less left to explain. Slow models lose held-out likelihood for that
reason even when they are true. Comparing a difference with zero is therefore
misleading. Compare it with the same difference in simulated cohorts instead.

Each cohort has 43 simulated people with the real people's score margins and the
real pattern of missed days. Every step of the diary analysis is repeated on it:
cut points from simulated days 1-14 and 1-28, selection on days 15-28, scores on
days 29-42. Only cohort-level summaries are saved.

    ./run calibration.py [cohorts per truth, default 96]
"""
import json
import sys
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache

import numpy as np

from forecasts import RESULTS, CUT, SIGNAL, RHO, build, save, pairs, person_mean, interval
from dynamics import process
from observation import sensor, losses, marginals

# Differences reported for every cohort. Negative favours the first model named.
CONTRASTS = {'recovery_minus_no_memory': ('recovery', 'marginal'),
             'cycle_minus_no_memory': ('phase', 'marginal'),
             'cycle_minus_recovery': ('phase', 'recovery'),
             'direct_minus_circuit': ('direct', 'recovery'),
             'direct_same_tuning_minus_circuit': ('matched', 'recovery')}


def truths(selection):
    """Specs that generate cohorts. The cycle is tried at three links to the scores."""
    cycle = selection['phase']
    out = {'circuit': selection['recovery'], 'direct': selection['matched']}
    for signal in (.15, .4, .65):
        out[f'cycle_{signal}'] = {**cycle, 'signal': signal}
    return out


@lru_cache(maxsize=1)
def candidates():
    grid = [(rho, signal) for rho in RHO for signal in SIGNAL]
    cycle = process('phase')
    return {'recovery': [(key, process('recovery', key[0])) for key in grid],
            'direct': [(key, process('recovery', key[0], direct=True)) for key in grid],
            'phase': [((None, signal), cycle) for signal in SIGNAL],
            'marginal': [((.4, 0.), process('recovery', .4, direct=True))]}


def fit(y):
    """Select each family on days 15-28 and return held-out loss per person."""
    val, test = pairs(y[:, :CUT], 1, 14), pairs(y, 1, CUT)
    inner, outer = (marginals(y[:, :c]) for c in (14, CUT))

    def held(model, signal):
        return person_mean(losses(model, sensor(model, outer, signal), y)[:, 1:], test)

    chosen, loss = {}, {}
    for family, options in candidates().items():
        scores = [person_mean(losses(model, sensor(model, inner, signal), y[:, :CUT])[:, 1:], val).mean()
                  for (_, signal), model in options]
        key, model = options[int(np.argmin(scores))]
        chosen[family] = key
        loss[family] = held(model, key[1])
    # The no-circuit model at the circuit model's selected tuning.
    key = chosen['recovery']
    loss['matched'] = held(dict(candidates()['direct'])[key], key[1])
    return chosen, loss


@lru_cache(maxsize=1)
def diary_array():
    from empirical import load_data
    return load_data()


def cohort(args):
    name, spec, i = args
    y = diary_array()
    model, obs = build(spec, marginals(y[:, :CUT]))
    diary = obs.simulate(model.simulate(len(y), y.shape[1], 8112+i), 9218+i)
    diary[np.isnan(y)] = np.nan
    chosen, loss = fit(diary)
    row = {}
    for label, (a, b) in CONTRASTS.items():
        delta = interval(loss[a]-loss[b], seed=1524+i)
        row[label] = (delta['mean'], *delta['ci'])
    return name, row, chosen


def main(trials=96):
    saved = json.loads((RESULTS/'forecasts.json').read_text())
    specs = truths(saved['selection'])
    observed = {label: saved['scores']['1']['models'][a][
        'vs_marginal_nll' if b == 'marginal' else 'vs_recovery_nll']
        for label, (a, b) in CONTRASTS.items()}
    jobs = [(name, spec, i) for name, spec in specs.items() for i in range(trials)]
    rows = {name: [] for name in specs}
    picks = {name: [] for name in specs}
    with ProcessPoolExecutor(max_workers=10) as pool:
        for name, row, chosen in pool.map(cohort, jobs, chunksize=4):
            rows[name].append(row)
            picks[name].append(chosen)
    out = dict(trials=trials, observed={k: dict(mean=v['mean'], ci=v['ci']) for k, v in observed.items()}, truths={})
    for name, spec in specs.items():
        summary = {}
        for label in CONTRASTS:
            mean, lo, hi = np.array([r[label] for r in rows[name]]).T
            here = observed[label]['mean']
            summary[label] = dict(
                quantiles=np.quantile(mean, [.025, .25, .5, .75, .975]), values=np.sort(mean).round(4),
                interval_below_zero=int((hi < 0).sum()), interval_above_zero=int((lo > 0).sum()),
                share_at_or_below_observed=float((mean <= here).mean()))
        true_key = (spec['process'].get('speed'), spec['signal'])
        family = 'phase' if spec['process']['family'] == 'phase' else (
            'direct' if spec['process'].get('direct') else 'recovery')
        summary['true_tuning_selected'] = sum(tuple(p[family]) == true_key for p in picks[name])
        out['truths'][name] = dict(spec=spec, **summary)
        print(name, {k: np.round(v['quantiles'], 3).tolist() for k, v in summary.items() if isinstance(v, dict)},
              flush=True)
    save('calibration', out)


if __name__ == '__main__':
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 96)
