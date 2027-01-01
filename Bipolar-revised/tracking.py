"""Out-of-course tracking, +3 day forecasting and onset alerts on simulated Model B courses.

A synthetic control for bpd/simulations/sim6_tracking.py, which fitted a hidden Markov model (HMM) to one
course, named its states with that course's labels and scored it on the same course. Here every fitted
quantity (HMM, state names, regressions, alert thresholds) comes from training courses only and is scored on
courses it never saw. The original parameters, slow layer, BOLD model, noise and HMM settings are imported.
Only the inner loop of the fast circuit is restated, compiled with numba: same equations, step and random
stream, and the tests check it against the original run_fast.

Run from the repository root:
  uv run --no-project --with numpy --with scipy --with matplotlib --with scikit-learn --with numba \
      python Bipolar-revised/tracking.py --cache /some/temp/dir
"""

import os
import sys

for _v in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")
sys.dont_write_bytecode = True  # keep the original directory untouched

import argparse
import json
import time
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
from itertools import permutations
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ORIG = HERE.parent / "bpd" / "simulations"
sys.path.insert(0, str(ORIG))
import common  # noqa: E402
import model_b as mb  # noqa: E402
import sim6_tracking as s6  # noqa: E402

TRAIN_SEEDS = tuple(range(1000, 1024))
TEST_SEEDS = tuple(range(2000, 2040))
FOLDS = 4                 # course-grouped folds inside the training set, for alert thresholds only
STEPS = 60                # 3 days at dt = 0.05
RATING_NOISE = 0.5        # noise SD of the synthetic mood rating, in training mood SDs
BUDGET = 1.0              # false alerts per 30 at-risk days allowed on training folds
K = 3
DURATION_BINS = (3, 6, 9, 12, 18)   # days observed in the current state: 0, 3, 6, 9, 12-15, 18 or more
RI = mb.REGIONS.index
EDGE6 = [(RI(a), RI(b)) for a, b in s6.EDGES]
EDGE28 = list(zip(*np.triu_indices(len(mb.REGIONS), 1)))
KINDS = {"manic": 1, "depressed": 2}


# ------------------------------------------------------------------ simulated scans
def fisher(y, edges):
    """Fisher z correlations of y (time, sessions, regions): (sessions, edges)."""
    z = (y - y.mean(0)) / y.std(0)
    C = np.einsum("tbi,tbj->bij", z, z) / len(y)
    return np.stack([np.arctanh(np.clip(C[:, i, j], -0.999, 0.999)) for i, j in edges], axis=-1)


def scan_features(y):
    """Windowed six-edge FC (sessions, windows, 6) and whole-session FC for 6 and 28 edges."""
    starts = range(0, len(y) - s6.WIN + 1, s6.STEP)
    return {"win": np.stack([fisher(y[a:a + s6.WIN], EDGE6) for a in starts], axis=1),
            "fc6": fisher(y, EDGE6), "fc28": fisher(y, EDGE28)}


@lru_cache(maxsize=None)
def compiled_loop():
    import numba

    @numba.njit
    def loop(r, m, s, rng, n, every, h, k, q):
        """mb.run_fast without external input. Noise is drawn in the same (session, population) order."""
        B, out = len(m), np.empty((n // every, len(m), 10))
        (bA, bR, bV, bI, bS, bN, bG, bH, bT, bD, wreg, wAH, wVH, winh, wEI, wSA, wSI, wSV, wSD, wSS,
         kappa, gAI, vH, vT) = q
        I = np.empty(10)
        for i in range(n):
            for b in range(B):
                Amy, HR, HV, HI, VS, AI, SG, HIP, TH, VTA = r[b]
                lam = 1.0 + kappa * VTA
                I[0] = bA + 0.35 * AI + wSA * SG + 0.15 * vH * HIP - wreg * HR
                I[1] = bR + wAH * Amy + 0.3 * AI + 0.3 * vT * TH + 0.15 * vH * HIP - winh * HI
                I[2] = bV + vT * wVH * lam * VS + 0.3 * AI + 0.3 * vT * TH + 0.1 * Amy - winh * HI
                I[3] = bI + wEI * (HR + HV) + wSI * SG
                I[4] = bS + lam * (0.25 * HV + 0.25 * vH * HIP) + 0.15 * AI - wSV * SG
                I[5] = bN + gAI * (0.3 * Amy + 0.25 * VS)
                I[6] = bG + 0.8 * s[b] + 0.35 * Amy + 0.25 * vH * HIP + wSS * SG
                I[7] = bH + 0.15 * Amy
                I[8] = bT + 0.25 * (HR + HV)
                I[9] = bD + m[b] + 0.5 * np.sqrt(max(vH * HIP * vT * TH, 0.0)) - wSD * SG
                for j in range(10):
                    f = 1.0 / (1.0 + np.exp(-4.0 * (I[j] - 0.5)))
                    r[b, j] += h * (f - r[b, j]) + k * rng.standard_normal()
            if (i + 1) % every == 0:
                out[(i + 1) // every - 1] = r
        return out
    return loop


def run_fast(p, m, s, seconds, sigma, seed, dt=0.002, record_dt=0.1):
    names = ("b_Amy b_HR b_HV b_HI b_VS b_AI b_SG b_HIP b_TH b_VTA w_reg w_AH w_VH w_inh w_EI w_SA w_SI w_SV w_SD "
             "w_SS kappa g_AI v_H v_T").split()
    return compiled_loop()(mb.fixed_point(p, m, s), np.asarray(m, float), np.asarray(s, float),
                           np.random.default_rng(seed), int(round(seconds / dt)), int(round(record_dt / dt)),
                           dt / mb.TAU_R, sigma * np.sqrt(dt / mb.TAU_R), tuple(float(getattr(p, k)) for k in names))


def scan(m, s, rate_seed, noise_seed):
    rates = run_fast(mb.BD, m, s, s6.SECONDS, common.SCAN_SIGMA, rate_seed)
    y = mb.bold(rates, tr=s6.TR)[int(30 / s6.TR):]
    rng = np.random.default_rng(noise_seed)
    return y + s6.NOISE * y.std(0, keepdims=True) * rng.standard_normal(y.shape)


def one_course(seed):
    c = mb.simulate_course(mb.BD, seed=seed, land=common.landscape(mb.BD))
    idx = np.arange(0, len(c["t"]), STEPS)
    out = {k: c[k][idx] for k in ("m", "a", "s", "xi", "mood", "state")}
    out.update(scan_features(scan(out["m"], out["s"], 100_000 + seed, 200_000 + seed)))
    # entries into each pole in (t, t + 3], including those over before the next visit
    st = c["state"]
    entry = np.zeros((len(idx), K), bool)
    for j, i in enumerate(idx):
        seg = st[i:i + STEPS + 1]
        for k in (1, 2):
            entry[j, k] = np.any((seg[1:] == k) & (seg[:-1] != k))
    out["entry"] = entry
    return out


def cached(name, cache, fn, *args):
    """fn(*args), a dict, stored under cache/name.npz. Delete the cache after changing any simulation or HMM setting."""
    path = Path(cache) / f"{name}.npz" if cache else None
    if path and path.exists():
        with np.load(path) as z:
            return {k: v[()] for k, v in z.items()}
    out = fn(*args)
    if path:
        np.savez(path, **out)
    return out


def reference_fit():
    """Repeat the original analysis on its own course: same scans, windows, HMM code and seeds."""
    c = common.reference_course()
    days = np.arange(0.0, c["t"][-1], s6.EVERY)
    idx = np.searchsorted(c["t"], days)
    label = c["state"][idx]
    win = scan_features(scan(c["m"][idx], c["s"][idx], 600, 601))["win"]
    mu, cov, A, paths = s6.fit_hmm(list(win))
    paths = np.array(paths)
    perm = name_states(paths, label)
    share = state_share(paths, perm)
    saved = json.loads((ORIG / "results" / "sim6_tracking.json").read_text())
    pred = share.argmax(1)
    # the original does not return pi; its value only weighs the first window of each scan
    return {"mu": mu, "cov": cov, "A": A, "pi": np.full(K, 1 / K), "perm": perm,
            "accuracy": float(np.mean(pred == label)), "saved_accuracy": saved["accuracy"],
            "sessions_matching_saved_prediction": float(np.mean(pred == np.array(saved["pred"]))),
            "max_abs_share_difference": float(np.max(np.abs(share - np.array(saved["share"]))))}


# ------------------------------------------------------------------ HMM, batched over equal-length scans
def forward_backward(logb, logA, logpi):
    """logb (scans, windows, states). Same recursions as the original, over all scans at once."""
    S, T, k = logb.shape
    la, lb = np.empty((S, T, k)), np.zeros((S, T, k))
    la[:, 0] = logpi + logb[:, 0]
    for t in range(1, T):
        la[:, t] = logb[:, t] + np.logaddexp.reduce(la[:, t - 1, :, None] + logA, axis=1)
    for t in range(T - 2, -1, -1):
        lb[:, t] = np.logaddexp.reduce(logA + (logb[:, t + 1] + lb[:, t + 1])[:, None, :], axis=2)
    ll = np.logaddexp.reduce(la[:, -1], axis=1)
    gamma = np.exp(la + lb - ll[:, None, None])
    xi = np.exp(la[:, :-1, :, None] + logA + (logb[:, 1:] + lb[:, 1:])[:, :, None, :]
                - ll[:, None, None, None]).sum((0, 1))
    return gamma, xi, ll


def fit_hmm(win, iters=100, restarts=10, seed=0):
    """Same estimator, initialisation, stopping rule and restarts as the original fit_hmm."""
    S, T, d = win.shape
    X = win.reshape(-1, d)
    rng = np.random.default_rng(seed)
    best = None
    for _ in range(restarts):
        mu = X[rng.choice(len(X), K, replace=False)]
        cov = np.array([np.cov(X.T) + 1e-3 * np.eye(d)] * K)
        A = np.full((K, K), 0.1 / (K - 1))
        np.fill_diagonal(A, 0.9)
        pi = np.full(K, 1 / K)
        prev = -np.inf
        for _ in range(iters):
            gam, xi, ll = forward_backward(s6.log_gauss(X, mu, cov).reshape(S, T, K), np.log(A), np.log(pi))
            total = ll.sum()
            g = gam.reshape(-1, K)
            w = g.sum(0)
            mu = (g.T @ X) / w[:, None]
            cov = np.array([((X - mu[j]).T * g[:, j]) @ (X - mu[j]) / w[j] + 1e-4 * np.eye(d) for j in range(K)])
            A = xi / xi.sum(1, keepdims=True)
            pi = gam[:, 0].sum(0) + 1e-6
            pi /= pi.sum()
            if total - prev < 1e-4 * abs(total):
                break
            prev = total
        if best is None or total > best[0]:
            best = (total, mu, cov, A, pi)
    return dict(zip(("loglik", "mu", "cov", "A", "pi"), best))


def decode(hmm, win):
    S, T, d = win.shape
    logb = s6.log_gauss(win.reshape(-1, d), hmm["mu"], hmm["cov"]).reshape(S, T, K)
    return forward_backward(logb, np.log(hmm["A"]), np.log(hmm["pi"]))[0].argmax(2)


def name_states(paths, label):
    """HMM state -> clinical label, by window-level agreement. Call with training labels only."""
    lab = np.repeat(np.asarray(label)[:, None], paths.shape[1], axis=1)
    return np.array(max(permutations(range(K)), key=lambda q: np.mean(np.array(q)[paths] == lab)))


def state_share(paths, perm):
    return np.stack([(np.asarray(perm)[paths] == k).mean(1) for k in range(K)], axis=1)


# ------------------------------------------------------------------ predictors
def history(label):
    """Features of the label record up to and including each visit: state, days in state, last other pole.

    Columns 0-10 are linear in log duration. Columns 11-64 are one indicator per (state, last other pole,
    duration bin), so the risk of a switch may rise and fall with time in a state.
    """
    n = len(label)
    bins = len(DURATION_BINS) + 1
    out = np.zeros((n, 11 + K * K * bins))
    since, pole = 0, 0
    for t in range(n):
        if t and label[t] != label[t - 1]:
            since = t
            if label[t - 1] > 0:
                pole = label[t - 1]
        dur = np.log1p(s6.EVERY * (t - since))
        out[t, label[t]] = 1
        out[t, 3 + label[t]] = dur
        if label[t] == 0 and pole:
            out[t, 5 + pole] = 1       # 6, 7: euthymic after mania / after depression
            out[t, 7 + pole] = dur     # 8, 9: the same, times duration
        other = pole if pole != label[t] else 0
        out[t, 10] = label[t] > 0 and other > 0
        out[t, 11 + (label[t] * K + other) * bins + np.digitize(s6.EVERY * (t - since), DURATION_BINS)] = 1
    return out


def lag(x):
    """Value at the previous visit; the first visit repeats itself and is never scored."""
    return np.concatenate([x[:1], x[:-1]])


def table(courses, hmm, perm, mood_scale):
    """Row-per-visit arrays. Everything except next_* and entry is known at visit t."""
    rows = []
    for g, (seed, c) in enumerate(courses):
        y, n = c["state"], len(c["state"])
        share = state_share(decode(hmm, c["win"]), perm)
        rng = np.random.default_rng(300_000 + seed)
        rating = c["mood"] + RATING_NOISE * mood_scale * rng.standard_normal(n)
        h = history(y)
        nxt = np.append(y[1:], -1)
        within = np.full((n, K), np.nan)
        for t in range(n - 4):
            within[t] = [np.any(y[t + 1:t + 5] == k) for k in range(K)]
        rows.append({"g": np.full(n, g), "t": np.arange(n), "y": y, "next": nxt, "prev": lag(y),
                     "fc6": c["fc6"], "fc28": c["fc28"], "fc6_prev": lag(c["fc6"]), "share": share,
                     "rating": np.stack([rating, lag(rating)], 1), "hist": h, "hist_prev": lag(h),
                     "slow": np.stack([c[k] for k in ("m", "a", "s", "xi")], 1),
                     "entry": c["entry"], "within12": within})
    return {k: np.concatenate([r[k] for r in rows]) for k in rows[0]}


SETS_NOW = {"history": ["hist_prev"], "fc6": ["fc6"], "fc28": ["fc28"], "hmm": ["share"],
            "history+fc6": ["hist_prev", "fc6"], "history+fc28": ["hist_prev", "fc28"],
            "history+hmm": ["hist_prev", "share"]}
SETS_NEXT = {"history": ["hist"], "fc6": ["fc6"], "fc28": ["fc28"], "fc6_two_visits": ["fc6", "fc6_prev"],
             "hmm": ["share"], "noisy_rating": ["rating"], "history+fc6": ["hist", "fc6"],
             "history+fc28": ["hist", "fc28"],
             "history+fc6_two_visits": ["hist", "fc6", "fc6_prev"], "history+hmm": ["hist", "share"],
             "history+noisy_rating": ["hist", "rating"],
             "history+noisy_rating+fc6": ["hist", "rating", "fc6"]}


def design(d, cols, rows):
    return np.concatenate([d[c][rows] for c in cols], axis=1)


def fit_predict(Xtr, ytr, Xte):
    """Standardised multinomial logistic regression (default L2 penalty, C = 1); probabilities for all three states."""
    from sklearn.linear_model import LogisticRegression
    mu, sd = Xtr.mean(0), Xtr.std(0)
    sd = np.where(sd > 1e-9, sd, 1.0)
    f = LogisticRegression(max_iter=2000).fit((Xtr - mu) / sd, ytr)
    P = np.zeros((len(Xte), K))
    P[:, f.classes_] = f.predict_proba((Xte - mu) / sd)
    return P


def transition_oracle(slow, particles=400, seed=77, p=mb.BD):
    """P(state at t + 3 d | exact m, a, s, xi) by simulating the true model forward. Not attainable in practice."""
    land = common.landscape(mb.BD)
    rng = np.random.default_rng(seed)
    m, a, s, xi = (np.repeat(slow[:, i, None], particles, axis=1) for i in range(4))
    dt = 0.05
    kx = np.sqrt(2.0 / p.tau_xi) * p.sigma_xi * np.sqrt(dt)
    for _ in range(STEPS):
        dm = (-m + p.g * (land.vta_at(m, s) - land.vta0) - a + xi) / p.tau_m
        da = (p.k_a * m - a) / p.tau_a
        ds = (1.0 / (1.0 + np.exp(-(p.w_s * s - p.theta_s - p.w_ms * m + p.stress))) - s) / p.tau_s
        xi = xi - xi / p.tau_xi * dt + kx * rng.standard_normal(m.shape)
        m, a, s = m + dt * dm, a + dt * da, np.clip(s + dt * ds, 0.0, 1.0)
    st = mb.classify(m, s)
    return np.stack([((st == k).sum(1) + 0.5) / (particles + 1.5) for k in range(K)], axis=1)


# ------------------------------------------------------------------ scores
def class_scores(y, pred, P=None):
    rec = [np.mean(pred[y == k] == k) for k in range(K) if np.any(y == k)]
    out = {"accuracy": float(np.mean(pred == y)), "balanced_accuracy": float(np.mean(rec))}
    if P is not None:
        out["log_loss"] = float(-np.mean(np.log(np.clip(P[np.arange(len(y)), y], 1e-6, 1))))
        out["brier"] = float(np.mean(((P - np.eye(K)[y]) ** 2).sum(1)))
    return out


def alert_scores(event, alert):
    """Each row is one at-risk visit, i.e. three person-days of follow-up."""
    event, alert = np.asarray(event, bool), np.asarray(alert, bool)
    tp, fp = int(np.sum(event & alert)), int(np.sum(~event & alert))
    n, e = len(event), int(event.sum())
    return {"at_risk_visits": n, "onsets": e, "alerts": tp + fp, "true_alerts": tp, "false_alerts": fp,
            "precision": tp / (tp + fp) if tp + fp else None, "recall": tp / e if e else None,
            "false_positive_rate": fp / (n - e) if n > e else None,
            "false_alerts_per_30_at_risk_days": 30 * fp / (s6.EVERY * n) if n else None}


def auroc_ap(event, p):
    """Area under the ROC curve and average precision, ties grouped. Equal to scikit-learn, but quicker to bootstrap."""
    order = np.argsort(-p)
    e, q = event[order].astype(float), p[order]
    last = np.append(q[1:] != q[:-1], True)
    tp, n = np.cumsum(e)[last], np.flatnonzero(last) + 1.0
    fp, P = n - tp, tp[-1]
    tpr, fpr = np.r_[0, tp / P], np.r_[0, fp / fp[-1]]
    return float(np.sum(np.diff(fpr) * (tpr[1:] + tpr[:-1]) / 2)), float(np.sum(np.diff(tpr) * tp / n))


def rank_scores(event, p, base):
    b = float(np.mean((p - event) ** 2))
    b0 = float(np.mean((base - event) ** 2))
    roc, ap = auroc_ap(event, p)
    return {"auroc": roc, "average_precision": ap, "brier": b, "brier_skill": 1 - b / b0}


def pick_thresholds(event, p):
    """Max-F1 threshold, and the lowest threshold within the false-alert budget, on training folds."""
    order = np.argsort(-p, kind="stable")
    e, q = np.asarray(event, bool)[order], p[order]
    last = np.append(q[1:] != q[:-1], True)   # only cut between distinct values
    tp, fp = np.cumsum(e)[last], np.cumsum(~e)[last]
    cut = q[last]
    f1 = 2 * tp / (tp + fp + e.sum())
    ok = np.flatnonzero(30 * fp / (s6.EVERY * len(e)) <= BUDGET)
    return {"max_f1": float(cut[f1.argmax()]), "budget": float(cut[ok[-1]]) if len(ok) else np.inf}


def bootstrap(groups, fn, reps=500, seed=5):
    """95% percentile intervals from resampling whole courses. fn(rows) -> dict of floats (or None)."""
    rng = np.random.default_rng(seed)
    by = [np.flatnonzero(groups == g) for g in np.unique(groups)]
    draws = []
    for _ in range(reps):
        draws.append(fn(np.concatenate([by[i] for i in rng.integers(len(by), size=len(by))])))
    out = {}
    for k in draws[0]:
        v = [d[k] for d in draws if d[k] is not None]
        out[k] = [float(x) for x in np.percentile(v, [2.5, 97.5])] if v else None
    return out


# ------------------------------------------------------------------ analyses
def track(tr, te, target, sets, rows_tr, rows_te, extra):
    """Three-class prediction of `target` at the chosen rows, scored on test courses."""
    ytr, y, g = tr[target][rows_tr], te[target][rows_te], te["g"][rows_te]
    base = np.bincount(ytr, minlength=K) / len(ytr)
    preds = {"majority": (np.full(len(y), base.argmax()), np.tile(base, (len(y), 1)))}
    preds.update({k: (v[rows_te], None) for k, v in extra["hard"].items()})
    for name, cols in sets.items():
        P = fit_predict(design(tr, cols, rows_tr), ytr, design(te, cols, rows_te))
        preds[name] = (P.argmax(1), P)
    for k, P in extra.get("prob", {}).items():
        preds[k] = (P[rows_te].argmax(1), P[rows_te])
    out = {}
    for name, (h, P) in preds.items():
        f = lambda i: class_scores(y[i], h[i], None if P is None else P[i])
        out[name] = {**f(np.arange(len(y))), "ci95": bootstrap(g, f),
                     "confusion_rows_true": [[int(np.sum((y == i) & (h == j))) for j in range(K)] for i in range(K)]}
    diffs = {}
    for name in preds:
        if name.startswith("history+"):
            (h1, P1), (h0, P0) = preds[name], preds["history"]
            def f(i):
                a, b = class_scores(y[i], h1[i], P1[i]), class_scores(y[i], h0[i], P0[i])
                return {k: a[k] - b[k] for k in a}
            diffs[f"{name} minus history"] = {"estimate": f(np.arange(len(y))), "ci95": bootstrap(g, f)}
    return {"visits": len(y), "label_counts": np.bincount(y, minlength=K).tolist(), "models": out,
            "paired_differences": diffs}


def onset(tr, te, oof_tables, rows_tr, rows_te, oracle, frozen_share):
    """Onset at the next visit among visits whose true current state is euthymic."""
    ytr, g = tr["next"][rows_tr], te["g"][rows_te]
    sets = {"duration": ["dur"], **SETS_NEXT}
    prob = {k: fit_predict(design(tr, c, rows_tr), ytr, design(te, c, rows_te)) for k, c in sets.items()}
    prob["oracle_slow_state"] = oracle[rows_te]
    # out-of-fold training probabilities, with the HMM and its state names refitted inside each fold
    oof = {k: [] for k in sets}
    oof_y = []
    for a, b in oof_tables:
        ra, rb = at_risk(a), at_risk(b)
        oof_y.append(b["next"][rb])
        for k, c in sets.items():
            oof[k].append(fit_predict(design(a, c, ra), a["next"][ra], design(b, c, rb)))
    oof_y = np.concatenate(oof_y)
    oof = {k: np.concatenate(v) for k, v in oof.items()}

    score = {"any": lambda P: P[:, 1] + P[:, 2], "manic": lambda P: P[:, 1], "depressed": lambda P: P[:, 2]}
    hit = {"any": lambda y: y > 0, "manic": lambda y: y == 1, "depressed": lambda y: y == 2}
    out = {}
    for kind in score:
        ev, ev_tr = hit[kind](te["next"][rows_te]), hit[kind](ytr)
        base = float(ev_tr.mean())
        res = {"at_risk_visits": len(ev), "onsets": int(ev.sum()), "base_rate_test": float(ev.mean()),
               "base_rate_train": base, "models": {}, "alert_half_of_windows": {}}
        for name, P in prob.items():
            p = score[kind](P)
            f = lambda i: rank_scores(ev[i], p[i], base)
            r = {**f(np.arange(len(ev))), "ci95": bootstrap(g, f)}
            if name in oof:
                th = pick_thresholds(hit[kind](oof_y), score[kind](oof[name]))
                for rule, c in th.items():
                    q = lambda i: {k: v for k, v in alert_scores(ev[i], p[i] >= c).items()
                                   if k in ("precision", "recall", "false_alerts_per_30_at_risk_days")}
                    r[rule] = {"threshold": c, **alert_scores(ev, p >= c), "ci95": bootstrap(g, q)}
            res["models"][name] = r
        for name in ("history+fc6", "history+fc6_two_visits", "history+fc28", "history+hmm", "history+noisy_rating"):
            p1, p0 = score[kind](prob[name]), score[kind](prob["history"])
            def f(i):
                a, b = rank_scores(ev[i], p1[i], base), rank_scores(ev[i], p0[i], base)
                return {k: a[k] - b[k] for k in a}
            res.setdefault("paired_differences", {})[f"{name} minus history"] = {
                "estimate": f(np.arange(len(ev))), "ci95": bootstrap(g, f)}
        # the alert used in the earlier review: at least half the windows in the matching HMM state
        col = {"any": [1, 2], "manic": [1], "depressed": [2]}[kind]
        for name, sh in (("hmm_trained_here", te["share"]), ("hmm_original_course", frozen_share)):
            al = (sh[rows_te][:, col] >= 0.5).any(1)
            q = lambda i: {k: v for k, v in alert_scores(ev[i], al[i]).items()
                           if k in ("precision", "recall", "false_alerts_per_30_at_risk_days")}
            r = {**alert_scores(ev, al), "ci95": bootstrap(g, q)}
            w = te["within12"][rows_te][:, col]
            full = ~np.isnan(w[:, 0])
            soon = np.nanmax(np.where(np.isnan(w), 0, w), axis=1)[full] > 0
            r["within_12_days"] = {"alerts": int(al[full].sum()),
                                   "precision": float(soon[al[full]].mean()) if al[full].any() else None,
                                   "rate_over_all_at_risk_visits": float(soon.mean())}
            if kind == "depressed":
                after = (te["hist"][rows_te][:, 7] == 1) & (te["hist"][rows_te][:, 3] <= np.log1p(6.0) + 1e-9)
                fa = al & ~ev
                r["false_alerts_within_6_days_of_leaving_depression"] = float(after[fa].mean()) if fa.any() else None
                r["at_risk_visits_within_6_days_of_leaving_depression"] = float(after.mean())
            res["alert_half_of_windows"][name] = r
        ent = te["entry"][rows_te][:, col].any(1)
        res["between_visits"] = {"visits_followed_by_any_entry_within_3_days": int(ent.sum()),
                                 "of_which_not_in_that_state_at_next_visit": int(np.sum(ent & ~ev))}
        out[kind] = res
    return out


def at_risk(d):
    return np.flatnonzero((d["t"] >= 1) & (d["next"] >= 0) & (d["y"] == 0))


def with_duration(d):
    d["dur"] = d["hist"][:, 3:4]
    return d


def run(cache=None, workers=6):
    t0 = time.time()
    with ProcessPoolExecutor(workers) as ex:
        ref_job = ex.submit(cached, "reference", cache, reference_fit)
        seeds = TRAIN_SEEDS + TEST_SEEDS
        data = dict(zip(seeds, ex.map(cached, [f"course_{s}" for s in seeds], [cache] * len(seeds),
                                    [one_course] * len(seeds), seeds)))
        print(f"scans ready {time.time() - t0:.0f} s", flush=True)
        train, test = [(s, data[s]) for s in TRAIN_SEEDS], [(s, data[s]) for s in TEST_SEEDS]
        folds = [([c for i, c in enumerate(train) if i % FOLDS != f], [c for i, c in enumerate(train) if i % FOLDS == f])
                 for f in range(FOLDS)]
        jobs = [ex.submit(cached, name, cache, fit_hmm, np.concatenate([c["win"] for _, c in part]))
                for name, part in [("hmm_all", train)] + [(f"hmm_fold{f}", a) for f, (a, _) in enumerate(folds)]]
        fits = [j.result() for j in jobs]
        ref = ref_job.result()
    print(f"HMMs ready {time.time() - t0:.0f} s", flush=True)

    def prepared(hmm, fit_on, *parts):
        label = np.concatenate([c["state"] for _, c in fit_on])
        perm = name_states(decode(hmm, np.concatenate([c["win"] for _, c in fit_on])), label)
        scale = float(np.concatenate([c["mood"] for _, c in fit_on]).std())
        return perm, [with_duration(table(p, hmm, perm, scale)) for p in parts]

    perm, (tr, te) = prepared(fits[0], train, train, test)
    oof_tables = [prepared(h, a, a, b)[1] for h, (a, b) in zip(fits[1:], folds)]
    frozen = np.concatenate([state_share(decode(ref, c["win"]), ref["perm"]) for _, c in test])
    oracle = transition_oracle(te["slow"])

    now = lambda d: np.flatnonzero(d["t"] >= 1)
    nxt = lambda d: np.flatnonzero((d["t"] >= 1) & (d["next"] >= 0))
    hmm_hard = {"hmm_majority": te["share"].argmax(1), "hmm_original_course": frozen.argmax(1)}
    current = track(tr, te, "y", SETS_NOW, now(tr), now(te), {"hard": {"previous_label": te["prev"], **hmm_hard}})
    future = track(tr, te, "next", SETS_NEXT, nxt(tr), nxt(te),
                   {"hard": {"current_label": te["y"], **hmm_hard}, "prob": {"oracle_slow_state": oracle}})
    print(f"tracking scored {time.time() - t0:.0f} s", flush=True)
    onsets = onset(tr, te, oof_tables, at_risk(tr), at_risk(te), oracle, frozen)

    per_course = lambda pred, y, rows: [float(np.mean((pred == y)[rows][te["g"][rows] == g])) for g in range(len(test))]
    edges = [f"{a}-{b}" for a, b in s6.EDGES]
    return {
        "design": {"train_course_seeds": list(TRAIN_SEEDS), "test_course_seeds": list(TEST_SEEDS),
                   "days_per_course": 730, "visits_per_course": int(len(train[0][1]["state"])),
                   "days_between_visits": s6.EVERY, "scan_seconds_kept": s6.SECONDS - 30, "tr": s6.TR,
                   "windows_per_visit": int(train[0][1]["win"].shape[1]), "bold_noise": s6.NOISE,
                   "rating_noise_in_training_mood_sd": RATING_NOISE, "training_folds_for_thresholds": FOLDS,
                   "false_alert_budget_per_30_at_risk_days": BUDGET,
                   "same_parameters_in_every_course": True, "surrogate_used": False, "fast_circuit": "original equations and random stream, compiled",
                   "bootstrap": "500 resamples of whole test courses, fitted models held fixed"},
        "hmm": {"rerun": True, "training_scans": int(len(tr["y"])), "loglik": float(fits[0]["loglik"]),
                "state_names_from": "training labels only",
                "centroids": {mb.STATE_NAMES[perm[j]]: dict(zip(edges, fits[0]["mu"][j].tolist())) for j in range(K)},
                "original_reproduction": {k: ref[k] for k in ("accuracy", "saved_accuracy", "max_abs_share_difference",
                                                              "sessions_matching_saved_prediction")}},
        "current_state": current, "state_in_3_days": future, "onset_in_3_days_from_euthymia": onsets,
        "per_test_course_accuracy": {
            "hmm_majority_now": per_course(hmm_hard["hmm_majority"], te["y"], now(te)),
            "previous_label_now": per_course(te["prev"], te["y"], now(te))},
        "runtime_seconds": round(time.time() - t0, 1)}


def rounded(x):
    if isinstance(x, dict):
        return {k: rounded(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [rounded(v) for v in x]
    if isinstance(x, (float, np.floating)):
        return float(f"{x:.5g}") if np.isfinite(x) else None
    return int(x) if isinstance(x, np.integer) else x


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--cache", help="directory for simulated scan features and HMM fits, reused if present")
    ap.add_argument("--workers", type=int, default=6)
    ap.add_argument("--out", default=str(HERE / "results" / "tracking.json"))
    a = ap.parse_args()
    res = rounded(run(a.cache, a.workers))
    Path(a.out).write_text(json.dumps(res, indent=1, allow_nan=False) + "\n")
    print("wrote", a.out, res["runtime_seconds"], "s")
