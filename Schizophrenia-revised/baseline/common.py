"""Data access and statistics shared by the data-driven simulations (3 to 6)."""

from functools import lru_cache
from pathlib import Path

import numpy as np
import pandas as pd

DATA = Path(__file__).resolve().parent / "data"
CORTEX = 100
# Ten blocks used for all network-level results: the seven Yeo networks and three groups of deep structures.
BLOCKS = ["VIS", "SMN", "DAN", "SAL", "LIM", "FPN", "DMN", "STR", "MTL", "THA"]
BLOCK_LABEL = dict(VIS="Visual", SMN="Somatomotor", DAN="Dorsal attention", SAL="Salience", LIM="Limbic cortex",
                   FPN="Frontoparietal", DMN="Default mode", STR="Striatum/pallidum", MTL="Hippocampus/amygdala",
                   THA="Thalamus")
_MAP = dict(Vis="VIS", SomMot="SMN", DorsAttn="DAN", SalVentAttn="SAL", Limbic="LIM", Cont="FPN", Default="DMN",
            accumb="STR", caud="STR", put="STR", pal="STR", amyg="MTL", hippo="MTL", thal="THA")


@lru_cache
def connectome():
    c = np.load(DATA / "connectome.npz")
    sc = np.maximum(c["sc"], 0)          # ten entries of the published log-weighted matrix are slightly negative
    np.fill_diagonal(sc, 0)
    return dict(sc=sc, fc_hcp=c["fc_hcp"], names=c["names"].astype(str)[:114], nets=c["nets"].astype(str)[:114],
                centroid=c["centroid"][:114], block=np.array([_MAP[n] for n in c["nets"].astype(str)[:114]]))


@lru_cache
def cohort():
    """Included subjects and their series: (table, list of (frames x 114) arrays, list of frame indices)."""
    sub = pd.read_csv(DATA / "subjects.csv")
    ts = np.load(DATA / "cobre_ts.npz")["ts"].astype(float)
    keep = sub["include"].to_numpy() == 1
    sub = sub[keep].reset_index(drop=True)
    series, frames = [], []
    for x in ts[keep][:, :, :114]:
        ok = np.isfinite(x[:, 0])
        series.append(x[ok])
        frames.append(np.flatnonzero(ok))
    return sub, series, frames


def fisher(r):
    return np.arctanh(np.clip(r, -0.999, 0.999))


def subject_fc():
    return np.array([np.corrcoef(x.T) for x in cohort()[1]])


def patients():
    return (cohort()[0]["group"] == "Patient").to_numpy()


def design(sub=None):
    """Regressors: intercept, patient (0/1), then centred age, sex and motion."""
    sub = cohort()[0] if sub is None else sub
    cov = np.column_stack([sub["age"], sub["sex"] == "Male", sub["fd"]]).astype(float)
    cov = (cov - cov.mean(0)) / cov.std(0)
    return np.column_stack([np.ones(len(sub)), sub["group"] == "Patient", cov]).astype(float)


def group_effect(Y, X=None):
    """Patient minus control effect with covariates: (beta, t) for each column of Y."""
    X = design() if X is None else X
    Y = Y.reshape(len(Y), -1)
    B = np.linalg.lstsq(X, Y, rcond=None)[0]
    dof = len(X) - X.shape[1]
    s2 = ((Y - X @ B) ** 2).sum(0) / dof
    return B[1], B[1] / np.sqrt(s2 * np.linalg.inv(X.T @ X)[1, 1])


def permutation_p(Y, n=5000, seed=0):
    """Freedman-Lane permutation test of the group effect. Returns (beta, t, p uncorrected, p max-T corrected)."""
    X = design()
    Z = X[:, [0, 2, 3, 4]]
    Y = Y.reshape(len(Y), -1)
    H = Z @ np.linalg.pinv(Z)
    res, fit = Y - H @ Y, H @ Y
    b, t = group_effect(Y)
    rng = np.random.default_rng(seed)
    cnt, cntmax = np.zeros_like(t), np.zeros_like(t)
    for _ in range(n):
        tp = np.abs(group_effect(fit + res[rng.permutation(len(Y))])[1])
        cnt += tp >= np.abs(t)
        cntmax += tp.max() >= np.abs(t)
    return b, t, (cnt + 1) / (n + 1), (cntmax + 1) / (n + 1)


def fdr(p):
    p = np.asarray(p)
    o = np.argsort(p)
    q = np.minimum.accumulate((p[o] * len(p) / np.arange(1, len(p) + 1))[::-1])[::-1]
    out = np.empty_like(q)
    out[o] = np.minimum(q, 1)
    return out


def block_matrix(M, block=None):
    """Average a region matrix (or stack) over block pairs, leaving the diagonal out."""
    block = connectome()["block"] if block is None else block
    M = np.asarray(M)
    P = np.array([block == b for b in BLOCKS]).astype(float)
    off = 1 - np.eye(M.shape[-1])
    return (P @ (M * off) @ P.T) / (P @ off @ P.T)


def cohen_d(a, b):
    s = np.sqrt(((len(a) - 1) * a.var(ddof=1) + (len(b) - 1) * b.var(ddof=1)) / (len(a) + len(b) - 2))
    return (a.mean() - b.mean()) / s
