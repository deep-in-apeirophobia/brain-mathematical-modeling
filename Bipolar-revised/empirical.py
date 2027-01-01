"""Time-respecting forecast baselines on the public digiBP daily ratings.

Data: cochran4/digiBP, longitudinal_analysis_data.xlsx (MIT licence), pinned to one
commit and verified by SHA-256. The workbook is cached outside the repository and
never modified. Only aggregate statistics are written to results/empirical.json.

Public API (see EMPIRICAL.md):
    load_data()            -> (43, 42, 2) float array, [..., 0] = d, [..., 1] = m, NaN = missing
    load_covariates()      -> (43, 42, 3) float array, restingHR, steps, sleep
    training_view(Y, 28)   -> copy of Y with every day after train_end set to NaN
    make_split(Y, 28, h)   -> Split (scaling, eligibility, train and test pair masks)
    run_forecaster(fn, Y, h)   -> native-unit forecasts from a function that only sees the past
    score_forecasts(pred, Y, h) -> per-participant and aggregate loss, same rules as the baselines
    baseline_losses(Y, h)  -> per-participant scaled MSE of every baseline (in memory only)
    paired_compare(a, b)   -> mean MSE gain, participant bootstrap interval, wins
    main()                 -> runs everything and writes results/empirical.json

Run:  uv run --no-project --with numpy --with openpyxl python Bipolar-revised/empirical.py
"""
from __future__ import annotations

import hashlib
import json
import math
import os
import sys
import urllib.request
from dataclasses import dataclass
from pathlib import Path

import numpy as np

COMMIT = "85701c564ae14d66f26920c22191b8545b7211ad"
FILENAME = "longitudinal_analysis_data.xlsx"
URL = f"https://raw.githubusercontent.com/cochran4/digiBP/{COMMIT}/{FILENAME}"
SHA256 = "de7bf32f8e40c686808049136cb40f74fda9c272cd42a0551e89b64a7b6629cb"
COLUMNS = ("user_name", "day", "restingHR", "steps", "sleep", "d", "m")
N_PEOPLE, N_DAYS = 43, 42
TRAIN_END = 28          # primary: fit on days 1-28, score origins from day 28 onward
HORIZONS = (1, 3)       # primary horizons, in calendar days
MIN_TRAIN = 7           # observed training values needed per variable
ALPHAS = (0.1, 0.2, 0.3, 0.5, 0.7)
LAMBDAS = (1.0, 3.0, 10.0, 30.0, 100.0, 300.0)
INNER_DAYS = 7          # last training week is the inner validation block
RESULTS = Path(__file__).resolve().parent / "results" / "empirical.json"


# ----------------------------------------------------------------------------- data

def cache_path(cache_dir=None) -> Path:
    """Where the workbook lives: $DIGIBP_CACHE or ~/.cache/digibp, then the commit SHA."""
    root = Path(cache_dir or os.environ.get("DIGIBP_CACHE") or Path.home() / ".cache" / "digibp")
    return root / COMMIT / FILENAME


def _verify(path: Path) -> None:
    got = hashlib.sha256(path.read_bytes()).hexdigest()
    if got != SHA256:
        raise ValueError(f"checksum mismatch for {path}: got {got}, expected {SHA256}")


def fetch(cache_dir=None, download=True) -> Path:
    """Return the verified cached workbook, downloading the pinned commit if needed."""
    path = cache_path(cache_dir)
    if not path.exists():
        if not download:
            raise FileNotFoundError(f"{path} is missing and download=False")
        path.parent.mkdir(parents=True, exist_ok=True)
        tmp = path.with_suffix(".part")
        with urllib.request.urlopen(URL, timeout=60) as r:
            tmp.write_bytes(r.read())
        try:
            _verify(tmp)
        except ValueError:
            tmp.unlink()
            raise
        tmp.replace(path)
        path.chmod(0o444)
    _verify(path)
    return path


def _table(cache_dir=None, download=True) -> np.ndarray:
    import openpyxl

    wb = openpyxl.load_workbook(fetch(cache_dir, download), read_only=True, data_only=True)
    rows = list(wb.worksheets[0].values)
    wb.close()
    if tuple(rows[0]) != COLUMNS:
        raise ValueError(f"unexpected header {rows[0]}")
    x = np.array(rows[1:], dtype=float)
    x = x[np.lexsort((x[:, 1], x[:, 0]))]
    if x.shape != (N_PEOPLE * N_DAYS, len(COLUMNS)):
        raise ValueError(f"unexpected shape {x.shape}")
    x = x.reshape(N_PEOPLE, N_DAYS, len(COLUMNS))
    if not (np.all(x[:, :, 1] == np.arange(1, N_DAYS + 1)) and np.all(x[:, :, 0] == x[:, :1, 0])):
        raise ValueError("participant-by-day grid is not complete")
    return x


def load_data(cache_dir=None, download=True) -> np.ndarray:
    """(43, 42, 2) native totals: [..., 0] depression d, [..., 1] mania m. NaN = not rated.

    Axis 0 is the participant in workbook order (user_name 1..43), axis 1 is study day 1..42.
    """
    return _table(cache_dir, download)[:, :, 5:7].copy()


def load_covariates(cache_dir=None, download=True) -> np.ndarray:
    """(43, 42, 3) wearable columns restingHR, steps, sleep (hours). NaN = missing."""
    return _table(cache_dir, download)[:, :, 2:5].copy()


def training_view(Y, train_end=TRAIN_END) -> np.ndarray:
    """Copy of Y with days after train_end blanked. Fit mechanistic parameters on this."""
    out = np.array(Y, dtype=float, copy=True)
    out[:, train_end:] = np.nan
    return out


# ---------------------------------------------------------------------------- split

@dataclass
class Split:
    h: int
    train_end: int
    mu: np.ndarray        # (P, 2) training mean, native units
    sd: np.ndarray        # (P, 2) training SD (ddof=0), native units
    keep: np.ndarray      # (P,) enough training data and variation; these people train
    train: np.ndarray     # (P, 42) mask over ORIGIN index o; the target is o + h
    test: np.ndarray      # (P, 42) mask over ORIGIN index o
    scored: np.ndarray    # (P,) keep and at least one test pair
    z: np.ndarray         # (P, 42, 2) scaled ratings (NaN for people not kept)


def _train_stats(V, train_end):
    tr = V[:, :train_end]
    n = np.isfinite(tr).sum(1)
    with np.errstate(invalid="ignore", divide="ignore"):
        mu = np.nansum(tr, 1) / n
        sd = np.sqrt(np.nansum((tr - mu[:, None]) ** 2, 1) / n)
    return mu, sd, n


def _shift(z, h):
    t = np.full_like(z, np.nan)
    t[:, : z.shape[1] - h] = z[:, h:]
    return t


def make_split(Y, train_end=TRAIN_END, h=1, min_train=MIN_TRAIN, origin_ok=None, extra_keep=None) -> Split:
    """Pairs (origin o, target o+h), both outputs observed at both ends.

    Training pairs have target day <= train_end. Test origins start on train_end. Scaling uses training days only.
    origin_ok (P, 42) replaces the default origin requirement (used for LOCF and covariates).
    """
    Y = np.asarray(Y, float)
    P, T, _ = Y.shape
    mu, sd, n = _train_stats(Y, train_end)
    keep = (n >= min_train).all(1) & (np.nan_to_num(sd) > 0).all(1)
    if extra_keep is not None:
        keep &= extra_keep
    with np.errstate(invalid="ignore", divide="ignore"):
        z = (Y - mu[:, None]) / sd[:, None]
    z[~keep] = np.nan
    obs = np.isfinite(z).all(2)
    ok_o = obs if origin_ok is None else (origin_ok & keep[:, None])
    ok_t = np.isfinite(_shift(z, h)).all(2)
    tday = np.arange(1, T + 1) + h
    train = ok_o & ok_t & (tday <= train_end)
    test = ok_o & ok_t & (tday - h >= train_end) & (tday <= T)
    return Split(h, train_end, mu, sd, keep, train, test, keep & test.any(1), z)


# ------------------------------------------------------------------------- features

def ewma(z, alpha):
    """Exponentially weighted mean of the observed values up to and including each day.

    Missing days carry the previous level forward. alpha=1 is last observation carried forward.
    """
    e = np.full_like(z, np.nan)
    cur = np.full(z[:, 0].shape, np.nan)
    for t in range(z.shape[1]):
        x = z[:, t]
        new = np.where(np.isnan(cur), x, alpha * x + (1 - alpha) * cur)
        cur = np.where(np.isfinite(x), new, cur)
        e[:, t] = cur
    return e


def features(z, cov=None, locf=False):
    """(P, 42, q) features available at each origin. Columns: last value (2), then an EWMA
    pair per alpha in ALPHAS, then any scaled covariates. Row o depends on days <= o only."""
    parts = [ewma(z, 1.0) if locf else z] + [ewma(z, a) for a in ALPHAS]
    if cov is not None:
        parts.append(cov)
    return np.concatenate(parts, 2)


def _age(z):
    """Days since the last jointly observed rating (0 when rated today, inf before the first)."""
    obs = np.isfinite(z).all(2)
    age = np.full(obs.shape, np.inf)
    cur = np.full(obs.shape[0], np.inf)
    for t in range(obs.shape[1]):
        cur = np.where(obs[:, t], 0.0, cur + 1)
        age[:, t] = cur
    return age


# ---------------------------------------------------------- sufficient statistics

def _stats(F, T, mask):
    Fm = np.where(mask[:, :, None], F, 0.0)
    Tm = np.where(mask[:, :, None], T, 0.0)
    return dict(XX=np.einsum("iop,ioq->ipq", Fm, Fm), XY=np.einsum("iop,iok->ipk", Fm, Tm),
                YY=np.einsum("iok,iok->ik", Tm, Tm), n=mask.sum(1))


def _sse(S, idx, B):
    """Squared error per person and output for coefficients B ((q,2) or (len(idx),q,2))."""
    B = np.broadcast_to(B, (len(idx),) + B.shape[-2:])
    XX, XY, YY = S["XX"][idx], S["XY"][idx], S["YY"][idx]
    return YY - 2 * np.einsum("ipk,ipk->ik", B, XY) + np.einsum("ipk,ipq,iqk->ik", B, XX, B)


def _solve(XX, XY, cols, k):
    return np.linalg.lstsq(XX[np.ix_(cols, cols)], XY[cols, k], rcond=None)[0]


class Problem:
    """One evaluation: a split, its features and per-person sufficient statistics."""

    def __init__(self, Y, train_end=TRAIN_END, h=1, cov=None, locf=False, max_age=7, min_train=MIN_TRAIN):
        Y = np.asarray(Y, float)
        self.Y, self.h, self.train_end, self.locf = Y, h, train_end, locf
        def design(cut):
            zc, extra, origin_ok = None, None, None
            base = make_split(Y, cut, h, min_train)
            if locf:
                origin_ok = _age(base.z) <= max_age
            if cov is not None:
                cmu, csd, cn = _train_stats(cov, cut)
                extra = (cn >= min_train).all(1) & (np.nan_to_num(csd) > 0).all(1)
                with np.errstate(invalid="ignore", divide="ignore"):
                    zc = (cov - cmu[:, None]) / csd[:, None]
                if origin_ok is None:
                    origin_ok = np.isfinite(base.z).all(2)
                origin_ok &= np.isfinite(zc).all(2)
            split = make_split(Y, cut, h, min_train, origin_ok, extra)
            return split, features(split.z, zc, locf), _shift(split.z, h)

        self.split, self.F, self.T = design(train_end)
        self.ncov = 0 if cov is None else cov.shape[2]
        self.q = self.F.shape[2]
        k = self.ids = np.flatnonzero(self.split.keep)
        self.S = {name: _stats(self.F[k], self.T[k], mask[k])
                  for name, mask in [('train', self.split.train), ('test', self.split.test)]}
        # Refit scaling and eligibility at the earlier cutoff as well.
        inner, f, target = design(train_end - INNER_DAYS)
        valid = inner.test & (np.arange(1, Y.shape[1]+1) + h <= train_end)
        self.S['itrain'] = _stats(f[k], target[k], inner.train[k])
        self.S['ival'] = _stats(f[k], target[k], valid[k])
        self.models = dict(MODELS)
        if self.ncov:
            c0 = 2 + 2 * len(ALPHAS)
            for j in range(1, self.ncov + 1):
                self.models[f"var+cov{j}"] = (_cov_model(list(range(c0, c0 + j))), None)

    # -- fitting ---------------------------------------------------------------
    def fit(self, name, pool=None, persons=None):
        """Coefficients ((q,2) or (len(persons),q,2)) fitted on the pool's training pairs.

        Hyperparameters are chosen inside the training block: fit on targets before the last
        training week, validate on that week, refit on all training pairs.
        """
        pool = np.arange(len(self.ids)) if pool is None else pool
        persons = pool if persons is None else persons
        fn, grid = self.models[name]
        hyper = None
        if grid:
            def inner(g):
                B = fn(self, self.S["itrain"], pool, pool, g)
                return _sse(self.S["ival"], pool, B).sum() / max(self.S["ival"]["n"][pool].sum(), 1)
            hyper = min(grid, key=inner)
        return fn(self, self.S["train"], pool, persons, hyper), hyper

    def losses(self, B, idx=None, per_output=False):
        """Test MSE per person in training-SD units, averaged over pairs (and outputs)."""
        idx = np.arange(len(self.ids)) if idx is None else idx
        n = self.S["test"]["n"][idx]
        with np.errstate(invalid="ignore", divide="ignore"):
            e = _sse(self.S["test"], idx, B) / n[:, None]
        return e if per_output else e.mean(1)

    def predict(self, B):
        """Native-unit forecasts (P, 42, 2) indexed by TARGET day index; NaN outside test pairs."""
        s, k = self.split, self.ids
        B = np.broadcast_to(B, (len(k),) + B.shape[-2:])
        zhat = np.einsum("iop,ipk->iok", np.nan_to_num(self.F[k]), B)
        out = np.full(self.Y.shape, np.nan)
        nat = s.mu[k, None] + s.sd[k, None] * zhat
        nat[~s.test[k]] = np.nan
        out[k, self.h:] = nat[:, : self.Y.shape[1] - self.h]
        return out


# --------------------------------------------------------------------------- models

def _zero(p):
    return np.zeros((p.q, 2))


def m_mean(p, S, pool, persons, g):
    return _zero(p)


def m_persist(p, S, pool, persons, g):
    B = _zero(p)
    B[0, 0] = B[1, 1] = 1.0
    return B


def m_opposite(p, S, pool, persons, g):
    """One axis with equal and opposite loadings (d - m), one autoregressive coefficient."""
    XX, XY = S["XX"][pool].sum(0)[:2, :2], S["XY"][pool].sum(0)[:2]
    a = np.array([1.0, -1.0]) / math.sqrt(2)
    B = _zero(p)
    B[:2] = (a @ XY @ a) / (a @ XX @ a) * np.outer(a, a)
    return B


def m_ar(p, S, pool, persons, g):
    """Each score from its own value at the origin; one shared coefficient per score."""
    XX, XY = S["XX"][pool].sum(0), S["XY"][pool].sum(0)
    B = _zero(p)
    for k in range(2):
        B[k, k] = XY[k, k] / XX[k, k]
    return B


def m_var(p, S, pool, persons, g):
    """Both scores at the origin predict both targets (2x2 shared coefficients)."""
    XX, XY = S["XX"][pool].sum(0), S["XY"][pool].sum(0)
    B = _zero(p)
    B[:2] = np.linalg.lstsq(XX[:2, :2], XY[:2], rcond=None)[0]
    return B


def m_rank1(p, S, pool, persons, g):
    """The 2x2 fit projected on the first singular direction of its fitted training values."""
    B = m_var(p, S, pool, persons, g)
    XX = S["XX"][pool].sum(0)[:2, :2]
    w, V = np.linalg.eigh(B[:2].T @ XX @ B[:2])
    a = V[:, -1]
    B[:2] = B[:2] @ np.outer(a, a)
    return B


def m_ar_person(p, S, pool, persons, lam):
    """Own-lag coefficient per person, shrunk toward the shared coefficient with weight lam."""
    phi = m_ar(p, S, pool, persons, None)
    B = np.zeros((len(persons), p.q, 2))
    for k in range(2):
        B[:, k, k] = (S["XY"][persons, k, k] + lam * phi[k, k]) / (S["XX"][persons, k, k] + lam)
    return B


def m_own_ewma(p, S, pool, persons, a):
    """Each score from its own last value and its own exponentially weighted history."""
    XX, XY = S["XX"][pool].sum(0), S["XY"][pool].sum(0)
    B = _zero(p)
    for k in range(2):
        cols = [k, 2 + 2 * a + k]
        B[cols, k] = _solve(XX, XY, cols, k)
    return B


def m_biv_ewma(p, S, pool, persons, a):
    """Both scores' last values and weighted histories predict both targets."""
    XX, XY = S["XX"][pool].sum(0), S["XY"][pool].sum(0)
    B = _zero(p)
    cols = [0, 1, 2 + 2 * a, 3 + 2 * a]
    for k in range(2):
        B[cols, k] = _solve(XX, XY, cols, k)
    return B


def _cov_model(ccols):
    def fn(p, S, pool, persons, g):
        XX, XY = S["XX"][pool].sum(0), S["XY"][pool].sum(0)
        B = _zero(p)
        cols = [0, 1] + ccols
        for k in range(2):
            B[cols, k] = _solve(XX, XY, cols, k)
        return B
    return fn


_A = tuple(range(len(ALPHAS)))
MODELS = {
    "mean": (m_mean, None),
    "persistence": (m_persist, None),
    "opposite_axis": (m_opposite, None),
    "rank_one": (m_rank1, None),
    "ar_separate": (m_ar, None),
    "var_bivariate": (m_var, None),
    "ar_person_shrunk": (m_ar_person, LAMBDAS),
    "own_history_ewma": (m_own_ewma, _A),
    "bivariate_ewma": (m_biv_ewma, _A),
}
LABELS = {
    "mean": "Return to personal training mean",
    "persistence": "Carry the origin scores forward",
    "opposite_axis": "One axis, equal and opposite loadings",
    "rank_one": "One fitted predictive dimension",
    "ar_separate": "Separate autoregressions (own last value)",
    "var_bivariate": "Both scores predict each other",
    "ar_person_shrunk": "Own last value, person-specific slope with shrinkage",
    "own_history_ewma": "Own last value plus own weighted history",
    "bivariate_ewma": "Both scores' last values and weighted histories",
}
COMPARISONS = [  # (reference, candidate): gain = MSE(reference) - MSE(candidate)
    ("mean", "ar_separate"), ("persistence", "ar_separate"), ("opposite_axis", "ar_separate"),
    ("rank_one", "ar_separate"), ("ar_separate", "var_bivariate"), ("ar_separate", "ar_person_shrunk"),
    ("ar_separate", "own_history_ewma"), ("rank_one", "own_history_ewma"),
    ("persistence", "own_history_ewma"), ("own_history_ewma", "bivariate_ewma"),
    ("mean", "persistence"), ("rank_one", "var_bivariate"), ("mean", "ar_person_shrunk"),
]


# ------------------------------------------------------------------------ inference

def _sign_p(wins, n):
    k = min(wins, n - wins)
    return min(1.0, 2 * sum(math.comb(n, i) for i in range(k + 1)) / 2 ** n)


def paired_compare(loss_ref, loss_new, n_boot=10000, seed=42):
    """Mean MSE gain of new over ref, with a participant bootstrap that keeps fits fixed."""
    d = np.asarray(loss_ref) - np.asarray(loss_new)
    rng = np.random.default_rng(seed)
    lo, hi = np.quantile(rng.choice(d, (n_boot, len(d))).mean(1), [0.025, 0.975])
    wins, ties = int((d > 0).sum()), int((d == 0).sum())
    return dict(mse_gain=float(d.mean()), ci95_fixed_fit=[float(lo), float(hi)], wins=wins, ties=ties,
                n=len(d), sign_test_p=_sign_p(wins, len(d) - ties))


def evaluate(p: Problem, names=None, comparisons=COMPARISONS, n_boot=2000, n_fixed=10000, seed=42, lopo=False,
             min_test=1):
    """Point estimates, refit participant bootstrap and paired comparisons. Aggregates only."""
    names = list(names or p.models)
    s = p.split
    sc = p.S["test"]["n"] >= min_test               # scored people, within the kept set
    scored = np.zeros(len(s.keep), bool)
    scored[p.ids[sc]] = True
    fits = {m: p.fit(m) for m in names}
    L = {m: p.losses(fits[m][0])[sc] for m in names}
    Lk = {m: p.losses(fits[m][0], per_output=True)[sc] for m in names}

    # Refit bootstrap: resample participants, reselect hyperparameters, refit, rescore.
    rng = np.random.default_rng(seed)
    nk = len(p.ids)
    boot = np.full((n_boot, len(names)), np.nan)
    for b in range(n_boot):
        idx = rng.integers(nk, size=nk)
        use = p.S["test"]["n"][idx] >= min_test
        if not use.any():
            continue
        for j, m in enumerate(names):
            boot[b, j] = p.losses(p.fit(m, idx)[0], idx)[use].mean()

    out = dict(h=p.h, train_end=p.train_end, target_days=[p.train_end + p.h, p.Y.shape[1]],
               n_train_people=int(nk), n_scored_people=int(sc.sum()),
               n_train_pairs=int(s.train.sum()), n_test_pairs=int(s.test[scored].sum()),
               min_test_pairs_per_person=min_test,
               test_pairs_per_person=_dist(s.test.sum(1)[scored]), models={}, comparisons={})
    Yt = np.full(p.Y.shape, np.nan)
    Yt[:, p.h:] = np.where(s.test[:, : p.Y.shape[1] - p.h, None], p.Y[:, p.h:], np.nan)
    base = L["mean"].mean() if "mean" in L else None
    for j, m in enumerate(names):
        B, hyper = fits[m]
        err = (p.predict(B) - Yt)[scored]
        with np.errstate(invalid="ignore"):
            nat = np.sqrt(np.nanmean(np.nanmean(err ** 2, 1), 0))
        fn, grid = p.models[m]
        hv = None if hyper is None else (ALPHAS[hyper] if grid is _A else hyper)
        r = dict(label=LABELS.get(m, m), rmse=float(np.sqrt(L[m].mean())), mse=float(L[m].mean()),
                 rmse_ci95_refit=[float(x) for x in np.sqrt(np.nanquantile(boot[:, j], [0.025, 0.975]))],
                 rmse_d=float(np.sqrt(Lk[m][:, 0].mean())), rmse_m=float(np.sqrt(Lk[m][:, 1].mean())),
                 rmse_pooled_pairs=float(np.sqrt(_sse(p.S["test"], np.flatnonzero(sc), B[sc] if B.ndim == 3 else B).sum()
                                                 / (2 * p.S["test"]["n"][sc].sum()))),
                 native_rmse_d=float(nat[0]), native_rmse_m=float(nat[1]),
                 native_mae_d=float(np.nanmean(np.abs(err[:, :, 0]))),
                 native_mae_m=float(np.nanmean(np.abs(err[:, :, 1]))), hyperparameter=hv)
        if base:
            r["skill_vs_mean"] = float(1 - L[m].mean() / base)
        if B.ndim == 2:
            nz = np.argwhere(B != 0)
            r["coefficients"] = {f"{_fname(p, a)}->{'dm'[k]}": round(float(B[a, k]), 4) for a, k in nz}
        out["models"][m] = r
    for ref, new in comparisons:
        if ref in L and new in L:
            c = paired_compare(L[ref], L[new], n_fixed, seed)
            d = boot[:, names.index(ref)] - boot[:, names.index(new)]
            c["ci95_refit"] = [float(x) for x in np.nanquantile(d, [0.025, 0.975])]
            c["refit_boot_p_gain_le_0"] = float(np.nanmean(d <= 0))
            out["comparisons"][f"{ref}__vs__{new}"] = c
    if lopo:  # shared coefficients fitted without the scored person
        every = np.arange(nk)
        out["leave_one_person_out"] = {}
        for m in names:
            l = np.array([p.losses(p.fit(m, every[every != i], np.array([i]))[0], np.array([i]))[0]
                          for i in every[sc]])
            out["leave_one_person_out"][m] = float(np.sqrt(l.mean()))
    return out


def _fname(p, a):
    base = ["d", "m"]
    if a < 2:
        return ("locf_" if p.locf else "last_") + base[a]
    if a < 2 + 2 * len(ALPHAS):
        return f"ewma{ALPHAS[(a - 2) // 2]}_{base[a % 2]}"
    return f"cov{a - 2 - 2 * len(ALPHAS) + 1}"


def _dist(x):
    x = np.asarray(x, float)
    x = x[np.isfinite(x)]
    if not len(x):
        return None
    q = np.quantile(x, [0, 0.25, 0.5, 0.75, 1])
    return dict(n=len(x), min=float(q[0]), q25=float(q[1]), median=float(q[2]), q75=float(q[3]),
                max=float(q[4]), mean=float(x.mean()))


# --------------------------------------------------------- API for external models

def run_forecaster(fn, Y, h=1, train_end=TRAIN_END):
    """Forecasts from fn(history, h) -> (d, m) in native units, for every scored test pair.

    history is a copy of one person's ratings from day 1 up to and including the origin day,
    shape (origin_day, 2) with NaN for unrated days. fn never receives later days, so a
    forecaster run through here cannot use future input. Returns (P, 42, 2) indexed by
    target day index (day - 1); NaN where no forecast is required.
    """
    Y = np.asarray(Y, float)
    s = make_split(Y, train_end, h)
    pred = np.full(Y.shape, np.nan)
    for i in np.flatnonzero(s.scored):
        for o in np.flatnonzero(s.test[i]):
            pred[i, o + h] = np.asarray(fn(Y[i, : o + 1].copy(), h), float)
    return pred


def score_forecasts(pred, Y, h=1, train_end=TRAIN_END):
    """Score native-unit forecasts with the rules used for the baselines.

    pred[i, t] is the forecast of Y[i, t] (day t+1) issued at origin day t+1-h. It must be
    finite for every scored test pair (origin day >= train_end, both scores rated at origin
    and target, person eligible). Errors are divided by the person's training SD, squared,
    averaged over both scores and the person's pairs, then equally across people.
    Returns rmse, per-person mse (aligned with `participants`) and native-unit errors.
    """
    Y, pred = np.asarray(Y, float), np.asarray(pred, float)
    s = make_split(Y, train_end, h)
    tmask = np.zeros(s.test.shape, bool)
    tmask[:, h:] = s.test[:, : Y.shape[1] - h]
    tmask &= s.scored[:, None]
    if not np.isfinite(pred[tmask]).all():
        raise ValueError("a forecast is missing for a scored test pair")
    err = np.where(tmask[:, :, None], pred - Y, np.nan)[s.scored]
    with np.errstate(invalid="ignore"):
        zmse = np.nanmean((err / s.sd[s.scored, None]) ** 2, 1)          # (people, 2)
        nat = np.sqrt(np.nanmean(np.nanmean(err ** 2, 1), 0))
    mse = zmse.mean(1)
    return dict(rmse=float(np.sqrt(mse.mean())), mse=float(mse.mean()), per_participant_mse=mse,
                participants=np.flatnonzero(s.scored), rmse_d=float(np.sqrt(zmse[:, 0].mean())),
                rmse_m=float(np.sqrt(zmse[:, 1].mean())), native_rmse_d=float(nat[0]),
                native_rmse_m=float(nat[1]), n_people=int(s.scored.sum()), n_pairs=int(tmask.sum()))


def baseline_forecasts(Y, h=1, train_end=TRAIN_END, names=None):
    """Native-unit forecasts (P, 42, 2 by target index) of each baseline, fitted on training pairs."""
    p = Problem(Y, train_end, h)
    return {m: p.predict(p.fit(m)[0]) for m in (names or MODELS)}


def baseline_losses(Y, h=1, train_end=TRAIN_END, names=None):
    """Per-participant scaled MSE of each baseline, aligned with score_forecasts()['participants']."""
    p = Problem(Y, train_end, h)
    sc = p.S["test"]["n"] > 0
    return {m: p.losses(p.fit(m)[0])[sc] for m in (names or MODELS)}


# ---------------------------------------------------------------------- description

def describe(Y, C):
    obs = np.isfinite(Y)
    joint = obs.all(2)
    r = []
    for zz in Y:
        zz = zz[np.isfinite(zz).all(1)]
        if len(zz) > 2 and zz.std(0).min() > 0:
            r.append(np.corrcoef(zz.T)[0, 1])
    r = np.array(r)
    gaps = []
    for row in joint:
        run = 0
        for v in list(row) + [True]:
            if not v:
                run += 1
            elif run:
                gaps.append(run)
                run = 0
    gaps = np.array(gaps)
    last = np.array([np.flatnonzero(row)[-1] + 1 if row.any() else 0 for row in joint])
    # Is a rating followed by a missed day different from one followed by a rated day?
    mu, sd, _ = _train_stats(Y, N_DAYS)
    with np.errstate(invalid="ignore", divide="ignore"):
        z = (Y - mu[:, None]) / sd[:, None]
    nxt_missing = joint[:, :-1] & ~joint[:, 1:]
    nxt_rated = joint[:, :-1] & joint[:, 1:]
    diff = []
    for i in range(len(Y)):
        if nxt_missing[i].any() and nxt_rated[i].any() and np.isfinite(z[i]).any():
            diff.append(z[i, :-1][nxt_missing[i]].mean(0) - z[i, :-1][nxt_rated[i]].mean(0))
    diff = np.array(diff)
    rng = np.random.default_rng(42)
    info = {}
    for k, nm in enumerate("dm"):
        dk = diff[np.isfinite(diff[:, k]), k]        # drops people with no variation in this score
        lo, hi = np.quantile(dk[rng.integers(len(dk), size=(10000, len(dk)))].mean(1), [0.025, 0.975])
        info[nm] = dict(n_people=len(dk), mean_within_person_sd_units=float(dk.mean()), ci95=[float(lo), float(hi)])
    names = ("restingHR", "steps", "sleep")
    return dict(
        people=int(Y.shape[0]), days=int(Y.shape[1]), possible_person_days=int(joint.size),
        observed_d=int(obs[:, :, 0].sum()), observed_m=int(obs[:, :, 1].sum()), observed_both=int(joint.sum()),
        d_and_m_always_missing_together=bool((obs[:, :, 0] == obs[:, :, 1]).all()),
        observed_fraction=float(joint.mean()),
        observed_fraction_by_week=[float(joint[:, w * 7:(w + 1) * 7].mean()) for w in range(6)],
        observed_fraction_days_1_28=float(joint[:, :28].mean()),
        observed_fraction_days_29_42=float(joint[:, 28:].mean()),
        rated_days_per_person=_dist(joint.sum(1)),
        people_with_all_days=int((joint.sum(1) == Y.shape[1]).sum()),
        people_with_under_7_rated_days_1_28=int((joint[:, :28].sum(1) < 7).sum()),
        people_with_no_rating_days_29_42=int((joint[:, 28:].sum(1) == 0).sum()),
        last_rated_day=_dist(last), people_last_rated_before_day_36=int((last < 36).sum()),
        gaps=dict(count=int(len(gaps)), length_1=int((gaps == 1).sum()), length_2=int((gaps == 2).sum()),
                  length_3_to_6=int(((gaps >= 3) & (gaps <= 6)).sum()), length_7_plus=int((gaps >= 7).sum()),
                  longest=int(gaps.max()) if len(gaps) else 0),
        native_scale=dict(d=dict(min=float(np.nanmin(Y[:, :, 0])), max=float(np.nanmax(Y[:, :, 0])),
                                 mean=float(np.nanmean(Y[:, :, 0])), median=float(np.nanmedian(Y[:, :, 0])),
                                 fraction_zero=float((Y[:, :, 0][obs[:, :, 0]] == 0).mean())),
                          m=dict(min=float(np.nanmin(Y[:, :, 1])), max=float(np.nanmax(Y[:, :, 1])),
                                 mean=float(np.nanmean(Y[:, :, 1])), median=float(np.nanmedian(Y[:, :, 1])),
                                 fraction_zero=float((Y[:, :, 1][obs[:, :, 1]] == 0).mean()))),
        within_person_training_sd=dict(d=_dist(_train_stats(Y, TRAIN_END)[1][:, 0]),
                                       m=_dist(_train_stats(Y, TRAIN_END)[1][:, 1])),
        within_person_d_m_correlation=dict(n=len(r), median=float(np.median(r)),
                                           q25=float(np.quantile(r, .25)), q75=float(np.quantile(r, .75)),
                                           positive=int((r > 0).sum())),
        rating_before_missed_day_minus_before_rated_day=info,
        covariates={nm: dict(observed=int(np.isfinite(C[:, :, j]).sum()),
                             observed_with_ratings=int((np.isfinite(C[:, :, j]) & joint).sum()))
                    for j, nm in enumerate(names)},
        medication_columns_in_workbook=False,
    )


def reproduce_review(Y, C):
    """The earlier review's table: train days 1-21, next-day targets on days 22-42."""
    p = Problem(Y, 21, 1)
    sc = p.S["test"]["n"] > 0
    order = ["mean", "persistence", "opposite_axis", "rank_one", "ar_separate", "var_bivariate"]
    L = {m: p.losses(p.fit(m)[0])[sc] for m in order}
    rng = np.random.default_rng(42)     # same stream and order as the review script
    comp = {}
    for ref, new in [("opposite_axis", "ar_separate"), ("ar_separate", "var_bivariate"), ("rank_one", "ar_separate")]:
        d = L[ref] - L[new]
        lo, hi = np.quantile(rng.choice(d, (10000, len(d))).mean(1), [.025, .975])
        comp[f"{ref}__vs__{new}"] = dict(mse_gain=float(d.mean()), ci95_fixed_fit=[float(lo), float(hi)],
                                         wins=int((d > 0).sum()), n=len(d))
    out = dict(train_end=21, h=1, n_scored_people=int(sc.sum()), n_test_pairs=int(p.split.test.sum()),
               rmse={m: float(np.sqrt(L[m].mean())) for m in order}, comparisons=comp,
               review_reported=dict(rmse=dict(mean=1.416, persistence=1.375, opposite_axis=1.345, rank_one=1.334,
                                              ar_separate=1.300, var_bivariate=1.296),
                                    n_scored_people=38, n_test_pairs=670, rank_one_vs_ar_gain=.091,
                                    rank_one_vs_ar_ci=[.034, .167], rank_one_vs_ar_wins=29,
                                    ar_vs_var_gain=.009, ar_vs_var_ci=[-.006, .025]))
    out["other_training_windows"] = {}
    for cut in (14, 28):
        q = Problem(Y, cut, 1)
        s2 = q.S["test"]["n"] > 0
        out["other_training_windows"][str(cut)] = {
            m: float(np.sqrt(q.losses(q.fit(m)[0])[s2].mean())) for m in ("persistence", "ar_separate", "rank_one")}
    w = Problem(Y, 21, 1, cov=C[:, :, [2, 1]])       # sleep, steps, as in the review
    s3 = w.S["test"]["n"] > 0
    a, b = w.losses(w.fit("var_bivariate")[0])[s3], w.losses(w.fit("var+cov2")[0])[s3]
    out["sleep_and_steps"] = dict(n_scored_people=int(s3.sum()), n_test_pairs=int(w.split.test.sum()),
                                  rmse_var=float(np.sqrt(a.mean())), rmse_var_plus=float(np.sqrt(b.mean())),
                                  review_reported=dict(n_scored_people=32, n_test_pairs=515, rmse_var=1.257,
                                                       rmse_var_plus=1.253, mse_gain=.011))
    out["sleep_and_steps"].update(paired_compare(a, b))
    return out


def main(n_boot=2000, out_path=RESULTS):
    Y, C = load_data(), load_covariates()
    res = dict(
        source=dict(repository="cochran4/digiBP", file=FILENAME, commit=COMMIT, sha256=SHA256, licence="MIT",
                    columns=list(COLUMNS)),
        protocol=dict(train_days=[1, TRAIN_END], first_origin=TRAIN_END, last_target=N_DAYS, horizons=list(HORIZONS),
                      min_observed_training_values=MIN_TRAIN, scaling="person training mean and SD (ddof=0)",
                      loss="squared error in training-SD units, mean over both scores and pairs per person, "
                           "then equal weight per person; RMSE is the square root",
                      refit_bootstrap_resamples=n_boot, fixed_fit_bootstrap_resamples=10000, seed=42,
                      ewma_alphas=list(ALPHAS), shrinkage_lambdas=list(LAMBDAS), inner_validation_days=INNER_DAYS),
        description=describe(Y, C), review_reproduction=reproduce_review(Y, C), primary={}, sensitivity={})
    for h in HORIZONS:
        res["primary"][f"h{h}"] = evaluate(Problem(Y, TRAIN_END, h), n_boot=n_boot, lopo=True)
    sens = res["sensitivity"]
    light = dict(n_boot=max(200, n_boot // 4))
    sens["horizons"] = {f"h{h}": evaluate(Problem(Y, TRAIN_END, h), **light) for h in (2, 5, 7)}
    sens["training_window"] = {f"train_end_{c}_h{h}": evaluate(Problem(Y, c, h), **light)
                               for c in (14, 21) for h in HORIZONS}
    sens["at_least_5_test_pairs"] = {f"h{h}": evaluate(Problem(Y, TRAIN_END, h), min_test=5, **light)
                                     for h in (1, 2, 3)}
    sens["locf_origin"] = {f"h{h}": evaluate(Problem(Y, TRAIN_END, h, locf=True), **light) for h in HORIZONS}
    sens["pair_counts_by_horizon"] = {
        f"h{h}": dict(train=int(make_split(Y, TRAIN_END, h).train.sum()), test=int(make_split(Y, TRAIN_END, h).test.sum()),
                      scored_people=int(make_split(Y, TRAIN_END, h).scored.sum())) for h in range(1, 8)}
    cov_sets = {"sleep": [2], "sleep_steps": [2, 1], "sleep_steps_restingHR": [2, 1, 0]}
    sens["covariates"] = {}
    for nm, cols in cov_sets.items():
        for h in HORIZONS:
            p = Problem(Y, TRAIN_END, h, cov=C[:, :, cols])
            top = f"var+cov{len(cols)}"
            sens["covariates"][f"{nm}_h{h}"] = evaluate(
                p, names=["mean", "persistence", "ar_separate", "var_bivariate", top],
                comparisons=[("var_bivariate", top), ("ar_separate", top)], **light)
    out_path = Path(out_path)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(res, indent=1, allow_nan=False) + "\n")
    return res


if __name__ == "__main__":
    r = main(int(sys.argv[1]) if len(sys.argv) > 1 else 2000)
    rep = r["review_reproduction"]
    print("review", rep["n_scored_people"], rep["n_test_pairs"], {k: round(v, 3) for k, v in rep["rmse"].items()})
    for h, e in r["primary"].items():
        print(h, e["n_scored_people"], "people", e["n_test_pairs"], "pairs")
        for m, v in e["models"].items():
            print(f"  {m:18s} {v['rmse']:.3f} [{v['rmse_ci95_refit'][0]:.3f}, {v['rmse_ci95_refit'][1]:.3f}]"
                  f"  d {v['native_rmse_d']:.2f} m {v['native_rmse_m']:.2f}  {v['hyperparameter']}")
