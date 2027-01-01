"""Ordered, bounded scores with common marginal calibration across mechanisms."""
from dataclasses import dataclass

import numpy as np
from scipy.special import ndtr

BOUNDS = np.array([42, 30])


def marginals(train, shrink=5.):
    """Smoothed person-level score probability vectors, in workbook units."""
    result = []
    for j, top in enumerate(BOUNDS):
        column = train[..., j]
        counts = (column[:, :, None] == np.arange(top+1)).sum(1)
        if counts.sum() != np.isfinite(column).sum():
            raise ValueError('unexpected score outside the integer support')
        pooled = counts.sum(0)
        counts = counts + shrink * pooled / max(1, pooled.sum()) + .1/(top+1)
        result.append(counts/counts.sum(1, keepdims=True))
    return result


@dataclass
class Sensor:
    # Each table is person x unique drive x shared shock x score.
    tables: list

    def likelihood(self, y):
        """Marginalize the same shared shock across both outputs. Missing = factor 1."""
        joint = 1.
        for table, score in zip(self.tables, y.T):
            idx = np.nan_to_num(score).astype(int)
            p = table[np.arange(len(y)), :, :, idx]
            joint = joint * np.where(np.isnan(score[:, None, None]), 1., p)
        return joint.mean(-1)

    def summaries(self, levels):
        """Per-state means and exceedance probabilities, including both high."""
        parts = [table.mean(2) @ np.arange(table.shape[-1]) for table in self.tables]
        for pair in levels:
            d, m = [table[..., cut:].sum(-1) for table, cut in zip(self.tables, pair)]
            parts.extend([d.mean(-1), m.mean(-1), (d*m).mean(-1)])
        return np.stack(parts, -1)

    def simulate(self, states, seed):
        rng = np.random.default_rng(seed)
        i = np.arange(len(states))[:, None]
        shared = rng.integers(self.tables[0].shape[2], size=states.shape)
        scores = []
        for table in self.tables:
            cdf = table.cumsum(-1)[i, states, shared]
            cdf[..., -1] = 1
            scores.append((rng.random(states.shape)[..., None] > cdf).sum(-1))
        return np.stack(scores, -1).astype(float)


def sensor(model, margins, signal, shared=0.):
    """Invert the stationary Gaussian mixture CDF to impose common score margins."""
    if not (0 <= signal and 0 <= shared and signal + shared < 1):
        raise ValueError('invalid variance split')
    shift = np.sqrt(shared) * np.array([-1., 1.] if shared else [0.])
    sigma = np.sqrt(1-signal-shared)
    tables = []
    for z, probs in zip(model.z.T, margins):
        mu = np.sqrt(signal)*z[:, None] + shift
        grid = np.linspace(mu.min()-8*sigma, mu.max()+8*sigma, 4097)
        cdf = ndtr((grid[:, None, None] - mu)/sigma).mean(2) @ model.mass
        cuts = np.interp(probs.cumsum(1)[:, :-1], cdf, grid)
        latent = (cuts[:, None, None, :] - mu[None, :, :, None])/sigma
        # Positive-tail intervals can be much smaller than machine epsilon
        # relative to 1. Subtract survival probabilities there instead.
        left = np.diff(ndtr(latent), axis=-1, prepend=0., append=1.)
        right = -np.diff(ndtr(-latent), axis=-1, prepend=1., append=0.)
        table = np.where(np.concatenate([latent > 0, np.ones_like(latent[..., :1], bool)], -1),
                         right, left)
        tables.append(table)
    return Sensor(tables)


def update(model, p, likelihood):
    """Bayes update in the full age/phase space. Return posterior and evidence."""
    post = p * likelihood[:, model.index].reshape(p.shape)
    evidence = post.sum((1, 2))
    if (evidence <= 0).any():
        raise FloatingPointError('zero predictive mass')
    return post / evidence[:, None, None], evidence


def predict(model, obs, y, horizons=(1, 3), levels=()):
    """Arrays indexed by origin. Future outcomes enter only the scoring expression."""
    n, t, _ = y.shape
    p = np.broadcast_to(model.pi, (n, *model.pi.shape))
    likelihoods = [obs.likelihood(row) for row in y.transpose(1, 0, 2)]
    summaries = obs.summaries(levels)
    out = {h: np.full((n, t, summaries.shape[-1]+1), np.nan) for h in horizons}
    for day in range(t):
        p, _ = update(model, p, likelihoods[day])
        for h in horizons:
            if day+h >= t:
                continue
            w = model.compress(model.advance(p, h))
            out[h][:, day, :-1] = np.einsum('ij,ijk->ik', w, summaries)
            out[h][:, day, -1] = -np.log((w * likelihoods[day+h]).sum(1))
        p = model.advance(p)
    return out


def losses(model, obs, y):
    """Prequential negative log probability for each day, including day 1."""
    p = np.broadcast_to(model.pi, (len(y), *model.pi.shape))
    logloss = []
    for row in y.transpose(1, 0, 2):
        p, evidence = update(model, p, obs.likelihood(row))
        logloss.append(-np.log(evidence))
        p = model.advance(p)
    return np.array(logloss).T
