"""Additional simple probability controls, designed after the primary analysis."""
import numpy as np
from scipy.special import ndtr, ndtri

from observation import marginals


def ordinal_kernel(p, rho, order=24):
    """Average a Gaussian AR transition over each origin score's quantile bin.

    Incoming latent normal is redrawn conditional on the observed score at
    every step. Gauss-Legendre on the quantile scale avoids infinite endpoints.
    """
    nodes, weights = np.polynomial.legendre.leggauss(order)
    hi = p.cumsum(1)
    cuts = ndtri(hi[:, :-1])
    z = ndtri(hi[..., None] - p[..., None]*(1-nodes)/2)
    a = (cuts[:, None, None, :]-rho*z[..., None])/np.sqrt(1-rho*rho)
    lower = np.diff(ndtr(a), axis=-1, prepend=0., append=1.)
    upper = -np.diff(ndtr(-a), axis=-1, prepend=1., append=0.)
    prob = np.where(np.concatenate([a>0, np.ones_like(a[..., :1],bool)],-1), upper, lower)
    return np.einsum('ijkl,k->ijl', prob, weights/2)


def ordinal(y, cut, levels):
    """Two independent first-order Markov chains on observed integer scores."""
    from forecasts import pairs, person_mean

    grid = [0., .2, .4, .6, .8, .9]
    train = y[:, :cut]
    ok = pairs(train, 1, 14)
    people = np.arange(len(y))[:, None]
    validation = []
    kernels = []
    for j,(inner,outer) in enumerate(zip(marginals(train[:, :14]), marginals(train))):
        idx = np.nan_to_num(train[..., j]).astype(int)
        row = []
        for rho in grid:
            K = ordinal_kernel(inner, rho)
            prob = K[people, idx[:, :-1], idx[:, 1:]]
            row.append(person_mean(-np.log(prob), ok).mean())
        validation.append(row)
        kernels.append(ordinal_kernel(outer, grid[np.argmin(row)]))
    out = {}
    ix = np.nan_to_num(y).astype(int)
    for h in (1, 3):
        q = [np.linalg.matrix_power(K, h)[people, ix[:, :-h, j]] for j,K in enumerate(kernels)]
        means = [v @ np.arange(v.shape[-1]) for v in q]
        for level in levels:
            d,m = [v[..., k:].sum(-1) for v,k in zip(q, level)]
            means.extend([d,m,d*m])
        means.append(-sum(np.log(np.take_along_axis(v, ix[:, h:, j:j+1], -1)[..., 0])
                          for j,v in enumerate(q)))
        pred = np.stack(means,-1)
        pred[~np.isfinite(y[:, :-h]).all(2)] = np.nan
        out[h] = np.pad(pred, ((0,0),(0,h),(0,0)), constant_values=np.nan)
    return out, dict(grid=grid, nll=validation, rho=[grid[np.argmin(row)] for row in validation])


def logistic_risk(y, cut, level):
    """Pooled L2-regularized logistic risk on current and smoothed D,M."""
    from sklearn.linear_model import LogisticRegression
    from alerts import tags
    from empirical import ewma
    high = tags(y, level)
    x = np.concatenate([y, ewma(y,.5)],2)
    train = x[:, :cut-1]
    observed = np.isfinite(y).all(2)
    test = x[:, cut-1:-1]
    rates = []
    for j in range(3):
        at_risk = observed[:, :cut-1] & observed[:, 1:cut] & ~high[:, :cut-1, j]
        inp = train[at_risk]
        mu,sd = inp.mean(0), np.maximum(inp.std(0),1e-8)
        f = LogisticRegression(alpha=1., max_iter=500)
        f.fit((inp-mu)/sd, high[:, 1:cut, j][at_risk])
        p = f.predict_proba(np.nan_to_num((test-mu)/sd).reshape(-1,4))[:, 1]
        rates.append(p.reshape(test.shape[:2]))
    return np.stack(rates,-1)
