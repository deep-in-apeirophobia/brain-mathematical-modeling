"""Statistics for maps whose neighbouring regions resemble each other.

A correlation between two smooth maps has fewer independent points than regions, so its textbook p-value is too
small (Alexander-Bloch et al. 2018; Markello & Misic 2021). Here the measured map is replaced by surrogates with the
same spatial autocorrelation, made by Moran spectral randomisation (Wagner & Dray 2015; used for brain maps by
Vos de Wael et al. 2020): the map is written in the eigenvectors of the doubly centred inverse-distance matrix
(Moran eigenvector maps) and the sign of every coefficient is flipped at random. Variance and Moran's I are kept
exactly. Distances are Euclidean between region centroids, which lets deep structures and cerebellum take part
(a surface spin test cannot include them).
"""

import numpy as np


def pearson(a, b):
    a, b = a - a.mean(), b - b.mean()
    d = np.sqrt((a * a).sum() * (b * b).sum())
    return float((a * b).sum() / d) if d > 0 else 0.0


def cosine(a, b):
    d = np.sqrt((a * a).sum() * (b * b).sum())
    return float((a * b).sum() / d) if d > 0 else 0.0


def moran_basis(centroid):
    """Eigenvectors of the doubly centred inverse-distance matrix, without the constant one. Also returns the weights."""
    d = np.linalg.norm(centroid[:, None] - centroid[None], axis=2)
    w = np.zeros_like(d)
    w[d > 0] = 1.0 / d[d > 0]
    n = len(w)
    H = np.eye(n) - 1.0 / n
    lam, V = np.linalg.eigh(H @ w @ H)
    keep = np.abs(lam) > 1e-9 * np.abs(lam).max()
    return V[:, keep], lam[keep], w


def morans_i(x, w):
    x = x - x.mean()
    return float(len(x) / w.sum() * (x @ w @ x) / (x @ x))


def surrogates(x, centroid, n=2000, seed=0):
    """n surrogate maps with the mean, variance and Moran's I of x. x must have no NaN; pass matching centroids."""
    V, _, _ = moran_basis(centroid)
    a = V.T @ (x - x.mean())
    flips = np.random.default_rng(seed).choice([-1.0, 1.0], size=(n, len(a)))
    return x.mean() + (flips * a) @ V.T


def spatial_p(pred, target, centroid, mask=None, n=2000, seed=0, stat=pearson):
    """One-sided p-value of stat(pred, target) against surrogates of the target. Surrogates are built on all
    regions where the target is finite and then restricted to mask, so the null sees the same regions as the score."""
    ok = np.isfinite(target)
    mask = ok if mask is None else (mask & ok)
    sur = surrogates(target[ok], centroid[ok], n, seed)
    sub = mask[ok]
    obs = stat(pred[mask], target[mask])
    null = np.array([stat(pred[mask], s[sub]) for s in sur])
    return obs, float((1 + (null >= obs).sum()) / (1 + n)), null


def residual(y, x):
    """y with a constant and x regressed out."""
    X = np.column_stack([np.ones(len(x)), x])
    return y - X @ np.linalg.lstsq(X, y, rcond=None)[0]
