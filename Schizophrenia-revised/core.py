"""Shared machinery for the forecasting analyses: data access, frame windows, models, cross-validation, statistics.

Everything here is real-data analysis code; nothing in this file simulates a brain.

Notation. x_i(t) is the z-scored BOLD signal of region i at frame t (TR = 2 s in both cohorts). A forecast
h frames ahead uses only frames up to t. Scrubbed (high-motion) frames split a scan into runs of consecutive
frames, and a window never crosses a gap. Every model is fitted on some people and scored on other people.

    own history, AR(p):      x_i(t+h) = sum_{k<p} a_ik x_i(t-k)
    all regions, VAR(p):     x_i(t+h) = sum_{k<p} sum_j B_ijk x_j(t-k)                 (ridge penalty lam)
    pooled, SEP(p):          x_i(t+h) = sum_{k<p} a_ik s_i(t-k),  s_i(t) = sum_j K_ij x_j(t)   (K shrunk to identity)
    shared signal, SH(p,q):  x_i(t+h) = sum_{k<p} a_ik x_i(t-k) + sum_{k<p} sum_{m<q} c_imk z_m(t-k)
                             z_m(t) = sum_j V_jm x_j(t): the global mean (q = 1) or the first q principal
                             components of the training people's frames
    subset, SUB(p, M):       as VAR, but region i sees only itself and the regions j with M_ij true

Score: R2 = 1 - sum (x - forecast)^2 / sum x^2 over all regions and held-out frames of one person.
"""

from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.model_selection import StratifiedKFold

HERE = Path(__file__).resolve().parent
DATA = HERE / "data"
RESULTS = HERE / "results"
N_CORTEX = 100
BLOCKS = ["VIS", "SMN", "DAN", "SAL", "LIM", "FPN", "DMN", "STR", "MTL", "THA"]
_MAP = dict(Vis="VIS", SomMot="SMN", DorsAttn="DAN", SalVentAttn="SAL", Limbic="LIM", Cont="FPN", Default="DMN",
            accumb="STR", caud="STR", put="STR", pal="STR", amyg="MTL", hippo="MTL", thal="THA")


# ---------------------------------------------------------------- data

def atlas():
    """Region names, network block of each region, centroids (mm) and the HCP group structural connectome."""
    c = np.load(DATA / "connectome.npz")
    sc = np.maximum(c["sc"], 0)
    np.fill_diagonal(sc, 0)
    nets = c["nets"].astype(str)[:114]
    return dict(sc=sc, names=c["names"].astype(str)[:114], nets=nets, centroid=c["centroid"][:114],
                block=np.array([_MAP[n] for n in nets]), fc_hcp=c["fc_hcp"])


def _finish(sub, ts, name, regions):
    keep = sub["include"].to_numpy() == 1
    sub = sub[keep].reset_index(drop=True)
    series, frames = [], []
    for x in ts[keep]:
        x = x[:, regions].astype(float)
        ok = np.isfinite(x[:, 0])
        series.append(x[ok])
        frames.append(np.flatnonzero(ok))
    return dict(name=name, sub=sub, series=series, frames=frames, patient=(sub["group"] == "Patient").to_numpy(),
                regions=np.asarray(regions))


def load_cobre(regions=None):
    """COBRE: 42 patients and 55 controls, 114 regions (100 Schaefer parcels, then 14 deep structures)."""
    regions = np.arange(114) if regions is None else regions
    return _finish(pd.read_csv(DATA / "subjects.csv"), np.load(DATA / "cobre_ts.npz")["ts"], "COBRE", regions)


def load_ucla(regions=None):
    """UCLA CNP: the 100 Schaefer parcels sampled on the fsaverage5 surface (see data/README_ucla.md)."""
    regions = np.arange(N_CORTEX) if regions is None else regions
    return _finish(pd.read_csv(DATA / "ucla" / "ucla_subjects.csv"), np.load(DATA / "ucla" / "ucla_ts.npz")["ts"],
                   "UCLA", regions)


def global_signal_regressed(co):
    """Copy of a cohort with the mean over regions regressed out of every region, then z-scored again."""
    out = dict(co)
    out["series"] = []
    for x in co["series"]:
        g = x.mean(1, keepdims=True)
        g = g - g.mean()
        r = x - g * (x * g).sum(0) / (g * g).sum()
        out["series"].append((r - r.mean(0)) / r.std(0))
    out["name"] = co["name"] + " (global signal regressed)"
    return out


def runs_of(co):
    """Per person: list of runs of consecutive frames."""
    return [np.split(x, np.flatnonzero(np.diff(f) > 1) + 1) for x, f in zip(co["series"], co["frames"])]


def windows(runs, h=1, p=2):
    """Lagged predictors and targets for one person.

    Returns L of shape (T, p, N) with L[:, k] = x(t-k), and Y of shape (T, N) with Y = x(t+h). Only windows that
    lie inside one run are used, so nothing is interpolated across scrubbed frames.
    """
    Ls, Ys = [], []
    for r in runs:
        T = len(r) - h - (p - 1)
        if T <= 0:
            continue
        Ls.append(np.stack([r[p - 1 - k:p - 1 - k + T] for k in range(p)], 1))
        Ys.append(r[p - 1 + h:p - 1 + h + T])
    if not Ls:
        n = runs[0].shape[1]
        return np.zeros((0, p, n)), np.zeros((0, n))
    return np.concatenate(Ls), np.concatenate(Ys)


def cohort_windows(co, h=1, p=2, reverse=False):
    """Windows for every person. reverse=True runs time backwards inside each run (used by the lead-lag test)."""
    return [windows([r[::-1] for r in rs] if reverse else rs, h, p) for rs in runs_of(co)]


def lead_lag_matrix(W, people=None):
    """Antisymmetric part of the lag-1 covariance, pooled over people: A_ij = (C_ij - C_ji) / 2 with
    C_ij = mean of x_i(t+1) x_j(t). A_ij > 0 means region j tends to lead region i. W holds one-lag windows."""
    people = range(len(W)) if people is None else people
    L = np.concatenate([W[i][0][:, 0] for i in people])
    Y = np.concatenate([W[i][1] for i in people])
    C = Y.T @ L / len(L)
    return (C - C.T) / 2


# ---------------------------------------------------------------- models

def _stack(W):
    return np.concatenate([w[0] for w in W]), np.concatenate([w[1] for w in W])


def _enough(L, p):
    """A model with p lags must be given windows that hold at least p lags (otherwise it would silently use fewer)."""
    if L.shape[1] < p:
        raise ValueError(f"model needs {p} lags but the windows hold {L.shape[1]}")


class AR:
    """Own history with p lags. One coefficient vector per region, pooled over the training people."""

    def __init__(self, p=2):
        self.p = p

    def fit(self, W):
        L, Y = _stack(W)
        _enough(L, self.p)
        A = L[:, :self.p]
        G = np.einsum("tpn,tqn->npq", A, A)
        b = np.einsum("tpn,tn->np", A, Y)
        self.c = np.linalg.solve(G, b[:, :, None])[:, :, 0]
        return self

    def predict(self, L):
        return np.einsum("tpn,np->tn", L[:, :self.p], self.c)


class VAR:
    """All regions with p lags, ridge penalty lam * (number of training frames) on every coefficient."""

    def __init__(self, p=2, lam=0.05):
        self.p, self.lam = p, lam

    def _x(self, L):
        return L[:, :self.p].reshape(len(L), -1)

    def fit(self, W):
        L, Y = _stack(W)
        _enough(L, self.p)
        X = self._x(L)
        self.B = np.linalg.solve(X.T @ X + self.lam * len(X) * np.eye(X.shape[1]), X.T @ Y)
        return self

    def predict(self, L):
        return self._x(L) @ self.B


class Shared:
    """Own history (p lags) plus q shared signals (ps lags each, default p). q = 'gs' uses the mean over regions."""

    def __init__(self, p=2, q=1, ps=None):
        self.p, self.q, self.ps = p, q, p if ps is None else ps      # ps: lags of the shared signals

    def _z(self, L):
        return np.einsum("tpn,nm->tpm", L[:, :self.ps], self.V).reshape(len(L), -1)

    def fit(self, W):
        L, Y = _stack(W)
        _enough(L, max(self.p, self.ps))
        n = L.shape[2]
        if self.q == "gs":
            self.V = np.full((n, 1), 1 / n)
        else:
            X = L[:, 0]
            self.V = np.linalg.eigh(X.T @ X)[1][:, ::-1][:, :self.q]
        A, Z = L[:, :self.p], self._z(L)
        p, m = self.p, Z.shape[1]
        G = np.zeros((n, p + m, p + m))
        G[:, :p, :p] = np.einsum("tpn,tqn->npq", A, A)
        G[:, :p, p:] = np.einsum("tpn,tm->npm", A, Z)
        G[:, p:, :p] = G[:, :p, p:].transpose(0, 2, 1)
        G[:, p:, p:] = Z.T @ Z
        b = np.concatenate([np.einsum("tpn,tn->np", A, Y), (Z.T @ Y).T], 1)
        G += 1e-6 * len(L) * np.eye(p + m)          # numerical guard only; far below any fitted coefficient
        self.c = np.linalg.solve(G, b[:, :, None])[:, :, 0]
        return self

    def predict(self, L):
        own = np.einsum("tpn,np->tn", L[:, :self.p], self.c[:, :self.p])
        return own + self._z(L) @ self.c[:, self.p:].T


class Subset:
    """Region i is forecast from itself and the regions j with mask[i, j] true (p lags, ridge lam)."""

    def __init__(self, mask, p=2, lam=0.05):
        self.mask, self.p, self.lam = np.asarray(mask, bool) | np.eye(len(mask), dtype=bool), p, lam

    def fit(self, W):
        L, Y = _stack(W)
        _enough(L, self.p)
        T, n = len(L), L.shape[2]
        X = L[:, :self.p].reshape(T, -1)                      # columns ordered lag-major: (lag, region)
        XX, XY = X.T @ X, X.T @ Y
        self.B = np.zeros((X.shape[1], n))
        for i in range(n):
            idx = np.flatnonzero(np.tile(self.mask[i], self.p))
            G = XX[np.ix_(idx, idx)] + self.lam * T * np.eye(len(idx))
            self.B[idx, i] = np.linalg.solve(G, XY[idx, i])
        return self

    def predict(self, L):
        return L[:, :self.p].reshape(len(L), -1) @ self.B


class Separable:
    """Pool regions at the same instant, then apply the region's own dynamics. No lag-specific cross-region term.

        s_i(t) = sum_j K_ij x_j(t),     x_i(t+h) = sum_{k<p} a_ik s_i(t-k)

    K is shrunk towards the identity with ridge penalty lam * (training frames), so a large lam gives AR(p). The
    two sets of coefficients are fitted by alternating least squares, starting from AR(p) and K = I.

    What a tie with VAR(p) does and does not show. The model is a VAR whose coefficient for source j at lag k is
    a_ik K_ij: every source acts on region i with region i's own lag profile. A tie therefore shows that no
    source-specific lag profile is needed. It does NOT show that influence is absent: K multiplies past frames, so
    it can carry a delayed effect of j on i (a directed ring x_i(t+1) = .4 x_i(t) + .4 x_{i+1}(t) is fitted as well
    by this model as by VAR; see tests/test_core.py).
    """

    def __init__(self, p=2, lam=0.05, sweeps=4):
        self.p, self.lam, self.sweeps = p, lam, sweeps

    def fit(self, W):
        L, Y = _stack(W)
        _enough(L, self.p)
        T, p, n = len(L), self.p, L.shape[2]
        X = [L[:, k] for k in range(p)]
        G = [[X[k].T @ X[l] for l in range(p)] for k in range(p)]
        XY = [X[k].T @ Y for k in range(p)]
        a = AR(p).fit(W).c                                              # (regions, lags)
        K = np.eye(n)
        pen = self.lam * T
        for _ in range(self.sweeps):
            for i in range(n):                                          # K step: ridge towards e_i
                F = sum(a[i, k] * a[i, l] * G[k][l] for k in range(p) for l in range(p))
                b = sum(a[i, k] * XY[k][:, i] for k in range(p))
                b[i] += pen
                K[i] = np.linalg.solve(F + pen * np.eye(n), b)
            S = np.stack([x @ K.T for x in X], 1)                       # a step: AR(p) on the pooled signal
            a = np.linalg.solve(np.einsum("tpn,tqn->npq", S, S), np.einsum("tpn,tn->np", S, Y)[:, :, None])[:, :, 0]
        self.K, self.a = K, a
        return self

    def predict(self, L):
        S = np.einsum("tpn,in->tpi", L[:, :self.p], self.K)
        return np.einsum("tpn,np->tn", S, self.a)


class Tuned:
    """Pick one of several candidate models by cross-validation over the training people, then refit on all of them.

    Every tuned model family gets the same budget: six candidates, four inner folds.
    """

    def __init__(self, candidates, inner=4):
        self.candidates, self.inner = candidates, inner

    def fit(self, W):
        idx = np.arange(len(W))
        score = np.zeros(len(self.candidates))
        for f in range(self.inner):
            te = idx[f::self.inner]
            tr = np.setdiff1d(idx, te)
            for c, make in enumerate(self.candidates):
                m = make().fit([W[i] for i in tr])
                score[c] += np.mean([r2(W[i][1], m.predict(W[i][0])) for i in te if len(W[i][1])])
        if not np.isfinite(score).all():
            raise ValueError("an inner fold had no scorable people")
        self.choice = int(score.argmax())
        self.model = self.candidates[self.choice]().fit(W)
        return self

    def predict(self, L):
        return self.model.predict(L)


# ---------------------------------------------------------------- evaluation

def r2(Y, P):
    return 1 - ((Y - P) ** 2).sum() / (Y ** 2).sum()


def folds(patient, seed=0):
    """Five folds of people, stratified by diagnosis. Identical to the baseline's folds."""
    return list(StratifiedKFold(5, shuffle=True, random_state=seed).split(patient, patient))


MIN_WINDOWS = 20      # a person with fewer held-out windows than this is not scored (their R2 would be too noisy)


def cross_validate(W, patient, models, seed=0, by_region=False):
    """Held-out R2 per person for every model. models: name -> function returning an unfitted model.

    Returns (scores, choices): scores[name] is an array over people; choices[name] lists what a Tuned model picked
    in each fold. With by_region, scores[name] has shape (people, regions).
    """
    n = len(W)
    nreg = W[0][1].shape[1]
    scores = {k: np.full((n, nreg) if by_region else n, np.nan) for k in models}
    choices = {k: [] for k in models}
    for tr, te in folds(patient, seed):
        for name, make in models.items():
            m = make().fit([W[i] for i in tr])
            if hasattr(m, "choice"):
                choices[name].append(m.choice)
            for i in te:
                L, Y = W[i]
                if len(Y) < MIN_WINDOWS:
                    continue
                P = m.predict(L)
                scores[name][i] = 1 - ((Y - P) ** 2).sum(0) / (Y ** 2).sum(0) if by_region else r2(Y, P)
    return scores, choices


def boot_mean(x, n=10000, seed=2027):
    """Mean and 95% bootstrap interval over people."""
    x = np.asarray(x, float)
    x = x[np.isfinite(x)]
    rng = np.random.default_rng(seed)
    b = rng.choice(x, (n, len(x))).mean(1)
    return dict(mean=float(x.mean()), lo=float(np.quantile(b, .025)), hi=float(np.quantile(b, .975)), n=int(len(x)),
                wins=int((x > 0).sum()))


def design(sub, extra=()):
    """Regressors: intercept, patient, then z-scored age, sex, mean framewise displacement and kept frames."""
    cols = [sub["age"], sub["sex"].astype(str).str[0].str.upper() == "M", sub["fd"], sub["frames"], *extra]
    cov = np.column_stack(cols).astype(float)
    cov = cov[:, cov.std(0) > 0]                      # a covariate that is constant in this subset is dropped
    cov = (cov - cov.mean(0)) / cov.std(0)
    return np.column_stack([np.ones(len(sub)), sub["group"] == "Patient", cov]).astype(float)


def ols(y, X, col=1, n_perm=5000, seed=0):
    """Coefficient of one column with its t value and a Freedman-Lane permutation p value.

    People with a missing score are left out (a NaN would otherwise give a meaningless small p).
    """
    y = np.asarray(y, float)
    ok = np.isfinite(y) & np.isfinite(X).all(1)
    y, X = y[ok], X[ok]

    def tval(yy):
        b = np.linalg.lstsq(X, yy, rcond=None)[0]
        s2 = ((yy - X @ b) ** 2).sum() / (len(X) - X.shape[1])
        return b[col], b[col] / np.sqrt(s2 * np.linalg.inv(X.T @ X)[col, col])

    b, t = tval(y)
    Z = np.delete(X, col, 1)
    fit = Z @ np.linalg.lstsq(Z, y, rcond=None)[0]
    res = y - fit
    rng = np.random.default_rng(seed)
    cnt = sum(abs(tval(fit + res[rng.permutation(len(y))])[1]) >= abs(t) for _ in range(n_perm))
    return dict(beta=float(b), t=float(t), p=float((cnt + 1) / (n_perm + 1)), n=int(len(y)))


def cohen_d(a, b):
    s = np.sqrt(((len(a) - 1) * a.var(ddof=1) + (len(b) - 1) * b.var(ddof=1)) / (len(a) + len(b) - 2))
    return float((a.mean() - b.mean()) / s)
