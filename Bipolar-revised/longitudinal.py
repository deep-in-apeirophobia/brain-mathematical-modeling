"""Simulated courses only. No individual trajectory is exported from the workbook."""
import json

import numpy as np

from forecasts import LEVELS, RESULTS, build, save, CUT
from observation import marginals, losses, Sensor

FAMILIES = ('phase', 'hybrid', 'recovery', 'duration', 'memoryless', 'matched')
N = 128
WEEKS = 12*52


def spells(high, recovery):
    """Incident spells with known onset, ending at first week of sustained quiet.

    Discard any spell whose start may predate the record. A recovery cannot be
    confirmed for starts after T-recovery. End the risk clock at that date.
    """
    starts = np.flatnonzero(high)
    if not len(starts):
        return [], False, 0
    gaps = np.flatnonzero(np.diff(starts) > recovery)
    first = np.r_[starts[0], starts[gaps+1]]
    last = np.r_[starts[gaps], starts[-1]]
    left = first[0] < recovery
    end = len(high)-recovery
    observed = []
    late = 0
    for a, b in zip(first[int(left):], last[int(left):]):
        if a >= end:
            late += 1
            continue
        observed.append((min(b+1, end)-a, b+1 <= end))
    return observed, bool(left), late


def kaplan_meier(runs):
    """Grouped, discrete product limit. Events precede censoring at ties."""
    if not runs:
        return [None]*3, []
    t, event = np.array(runs, int).T
    risk = np.cumsum(np.bincount(t)[::-1])[::-1]
    d = np.bincount(t, weights=event, minlength=len(risk))
    s = np.cumprod(1-d/risk)
    q = [next((i for i, v in enumerate(s) if v <= 1-p), None) for p in (.25, .5, .75)]
    return q, s[:53]


def weekly_stats(weekly, cut, quiet):
    high = weekly >= cut
    code = high[:, :, 0] + 2*high[:, :, 1]
    burden = np.bincount(code.ravel(), minlength=4)/code.size
    counted = []
    left = late = total = 0
    for person in code:
        rows, unknown, end = spells(person > 0, quiet)
        counted.extend(rows[:5])
        total += len(rows)
        left += unknown
        late += end
    q, curve = kaplan_meier(counted)
    return dict(cut=cut, quiet=quiet, burden=burden, left=left, late=late,
                all_incident=total, n=len(counted), right=sum(not b for _, b in counted),
                quartiles=q, survival=curve)


def compact_simulation(model, obs, n, days, seed):
    states = model.simulate(n, days, seed)
    # All simulated people share the same pooled margins. Sample in batches.
    rng = np.random.default_rng(seed+1)
    draws = []
    if len(obs.tables[0]) > 1:
        indices = np.random.default_rng(seed+2).integers(len(obs.tables[0]), size=n)
    else:
        indices = np.zeros(n,int)
    for ids in np.array_split(np.arange(n), max(1,n//8)):
        group = states[ids]
        tables = [t[indices[ids]] for t in obs.tables]
        draws.append(Sensor(tables).simulate(group, rng.integers(2**31)))
    return np.concatenate(draws), states


def long_course(model, obs):
    y, states = compact_simulation(model, obs, N, WEEKS*7, 2641)
    weekly = y.reshape(N, WEEKS, 7, 2).mean(2)
    summary = [weekly_stats(weekly, cut, quiet) for cut in LEVELS for quiet in (1, 4, 8)]
    rates = model.rates
    # For a no-circuit model these are the drives themselves, not circuit outputs.
    high = (rates >= .5).all(1)
    return dict(weekly=summary, latent_joint=model.mass@high,
                latent_corr=model.mass @ (model.z[:, 0]*model.z[:, 1]),
                example=dict(rates=rates[states[0, :182]].round(4),
                             measured=y[0, :182].astype(int)),
                acf=[np.corrcoef(y[:, :-lag, 1].ravel(), y[:, lag:, 1].ravel())[0, 1]
                     for lag in (1, 7, 14, 24, 49, 98)])


def recovery_experiment(models, n=96):
    """Known-parameter model discrimination, forcing a choice on every path."""
    out = {}
    days = 365
    names = list(models)
    for name, (m, obs) in models.items():
        y, _ = compact_simulation(m, obs, n, days, 5152)
        y[np.random.default_rng(5153).random((n, days)) < .11] = np.nan
        score = []
        for candidate, measurement in models.values():
            repeated = [np.broadcast_to(t, (n, *t.shape[1:])) for t in measurement.tables]
            score.append(losses(candidate, Sensor(repeated), y).cumsum(1))
        score = np.array(score)
        out[name] = {d:np.bincount(np.argmin(score[:, :, d-1], axis=0), minlength=len(names))
                     for d in (42, 365)}
    return dict(names=names, counts=out, n=n)


def main():
    from empirical import load_data
    # Pooled reference, with no person-specific intercept. All traces are synthetic.
    margins = marginals(load_data()[:, :CUT].reshape(1,-1,2))
    cfg = json.loads((RESULTS/'forecasts.json').read_text())['selection']
    models = {k:build(cfg[k], margins) for k in FAMILIES}
    records = {k:long_course(*m) for k,m in models.items()}
    individual = marginals(load_data()[:, :CUT])
    for name in FAMILIES:
        model, obs = build(cfg[name], individual)
        y, _ = compact_simulation(model, obs, N, WEEKS*7, 2641)
        weekly = y.reshape(N, WEEKS, 7, 2).mean(2)
        records[name]['heterogeneous'] = [
            weekly_stats(weekly, cut, quiet) for cut in LEVELS for quiet in (1, 4, 8)]
    save('courses', dict(n=N, weeks=WEEKS, records=records))
    save('discrimination', recovery_experiment(models))


if __name__ == '__main__':
    main()
