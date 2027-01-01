"""Tests of core.py on synthetic data. No cohort file is read. Run: ./py -m pytest tests/test_core.py -q"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import core  # noqa: E402


def rng(seed=0):
    return np.random.default_rng(seed)


def simulate(r, step, n, T=150, burn=100):
    """x(t) = step(x(t-1), x(t-2)) + white noise."""
    e = r.standard_normal((T + burn, n))
    x = np.zeros_like(e)
    for t in range(2, T + burn):
        x[t] = step(x[t - 1], x[t - 2]) + e[t]
    return x[burn:]


def people(make, n_people=30, p=2, h=1):
    return [core.windows([make(i)], h, p) for i in range(n_people)]


def half(n):
    return np.arange(n) % 2 == 0


# ---------------------------------------------------------------- windows and runs

@pytest.mark.parametrize("h", [1, 2, 3, 5])
@pytest.mark.parametrize("p", [1, 2, 3, 6])
def test_windows_exact_values_and_gaps(h, p):
    # The value is 10 * original frame number + region, so every entry names the frame it came from.
    frames = np.concatenate([np.arange(0, 12), np.arange(13, 14), np.arange(20, 27), np.arange(40, 70)])
    x = frames[:, None] * 10.0 + np.arange(4)
    co = dict(series=[x], frames=[frames])
    runs = core.runs_of(co)[0]
    assert [len(r) for r in runs] == [12, 1, 7, 30]
    L, Y = core.cohort_windows(co, h, p)[0]
    kept = set(frames)
    t_ok = [t for t in frames if all(s in kept for s in range(t - p + 1, t + h + 1))]
    assert L.shape == (len(t_ok), p, 4) and Y.shape == (len(t_ok), 4)
    for row, t in enumerate(t_ok):
        np.testing.assert_array_equal(Y[row], (t + h) * 10 + np.arange(4))
        for k in range(p):
            np.testing.assert_array_equal(L[row, k], (t - k) * 10 + np.arange(4))


def test_windows_run_length_boundary_and_empty():
    r = np.arange(12.0).reshape(4, 3)
    L, Y = core.windows([r], h=1, p=3)               # needs exactly 4 frames
    assert len(L) == 1
    np.testing.assert_array_equal(Y[0], r[3])
    L, Y = core.windows([r], h=2, p=3)
    assert L.shape == (0, 3, 3) and Y.shape == (0, 3)


def test_finish_drops_nan_frames_and_excluded_people():
    ts = np.arange(2 * 6 * 3, dtype=float).reshape(2, 6, 3)
    ts[1, [0, 3]] = np.nan
    sub = pd.DataFrame(dict(include=[0, 1], group=["Control", "Patient"]))
    co = core._finish(sub, ts, "toy", [0, 2])
    assert len(co["series"]) == 1 and co["patient"].tolist() == [True]
    np.testing.assert_array_equal(co["frames"][0], [1, 2, 4, 5])
    np.testing.assert_array_equal(co["series"][0], ts[1][[1, 2, 4, 5]][:, [0, 2]])
    assert [len(r) for r in core.runs_of(co)[0]] == [2, 2]


# ---------------------------------------------------------------- models

def test_ar_recovers_coefficients():
    a1, a2 = np.array([.2, .5, .8, -.4]), np.array([.1, -.3, .1, .2])
    r = rng(1)
    W = people(lambda i: simulate(r, lambda x, y: a1 * x + a2 * y, 4, T=400))
    c = core.AR(2).fit(W).c
    np.testing.assert_allclose(c, np.stack([a1, a2], 1), atol=.04)
    L, _ = W[0]
    np.testing.assert_allclose(core.AR(2).fit(W).predict(L), L[:, 0] * c[:, 0] + L[:, 1] * c[:, 1])


def test_var_recovers_matrix_orientation_and_matches_ridge_formula():
    B = np.array([[.5, .4, 0], [0, .5, 0], [0, -.3, .4]])      # B[i, j]: effect of j on i
    r = rng(2)
    W = people(lambda i: simulate(r, lambda x, y: B @ x, 3, T=300), p=1)
    m = core.VAR(1, 1e-9).fit(W)
    np.testing.assert_allclose(m.B.T, B, atol=.05)
    X, Y = W[0][0][:, 0], W[0][1]
    lam = .3
    want = np.linalg.inv(X.T @ X / len(X) + lam * np.eye(3)) @ (X.T @ Y / len(X))
    np.testing.assert_allclose(core.VAR(1, lam).fit(W[:1]).B, want)


def test_var_beats_ar_only_when_regions_are_coupled():
    n, pat = 8, half(30)
    M = dict(ar=lambda: core.AR(2), var=lambda: core.VAR(2, .01))
    ring = .4 * np.eye(n) + .4 * np.roll(np.eye(n), 1, 1)
    r = rng(3)
    s, _ = core.cross_validate(people(lambda i: simulate(r, lambda x, y: ring @ x, n)), pat, M)
    assert core.boot_mean(s["var"] - s["ar"], 500)["lo"] > .05
    s, _ = core.cross_validate(people(lambda i: simulate(r, lambda x, y: .5 * x, n)), pat, M)
    gain = (s["var"] - s["ar"]).mean()
    assert -.02 < gain < 0


def test_correlated_innovations_alone_give_var_no_gain():
    # Region-specific own dynamics, strong same-time correlation, no lagged coupling.
    n, a, r = 8, np.linspace(.3, .8, 8), rng(4)

    def make(i):
        e = r.standard_normal((250, n)) + r.standard_normal((250, 1))
        x = np.zeros_like(e)
        for t in range(1, 250):
            x[t] = a * x[t - 1] + e[t]
        x = x[100:]
        return (x - x.mean(0)) / x.std(0)

    s, _ = core.cross_validate(people(make), half(30), dict(ar=lambda: core.AR(2), var=lambda: core.VAR(2, .01)))
    assert (s["var"] - s["ar"]).mean() < 0


def shared_data(k, n=20, n_people=30, seed=5):
    """Own dynamics plus k slow shared signals plus white noise."""
    r = rng(seed)
    V = np.ones((1, n)) if k == 1 else np.linalg.qr(r.standard_normal((n, k)))[0].T * np.sqrt(n)

    def make(i):
        own = simulate(r, lambda x, y: .3 * x, n)
        z = simulate(r, lambda x, y: .9 * x, k)
        return own + z @ V + .5 * r.standard_normal(own.shape)

    return people(make, n_people)


@pytest.mark.parametrize("q,k", [("gs", 1), (1, 1), (3, 3)])
def test_shared_ties_var_on_low_rank_shared_signal(q, k):
    M = dict(ar=lambda: core.AR(2), var=lambda: core.VAR(2, .01), sh=lambda: core.Shared(2, q))
    s, _ = core.cross_validate(shared_data(k), half(30), M)
    assert (s["sh"] - s["ar"]).mean() > .015
    assert abs((s["sh"] - s["var"]).mean()) < .2 * (s["sh"] - s["ar"]).mean()


def test_shared_components_come_from_training_frames_only():
    W = shared_data(3, n_people=12)
    m = core.Shared(2, 3).fit(W[:8])
    X = np.concatenate([w[0][:, 0] for w in W[:8]])
    top = np.linalg.svd(X, full_matrices=False)[2][:3].T
    np.testing.assert_allclose(m.V @ m.V.T, top @ top.T, atol=1e-8)
    before = m.V.copy()
    m.predict(W[9][0] * 100)
    np.testing.assert_array_equal(m.V, before)


def test_shared_solves_least_squares():
    W = shared_data(3, n=6, n_people=4)
    L, Y = core._stack(W)
    m = core.Shared(2, 2).fit(W)
    i = 4
    D = np.column_stack([L[:, 0, i], L[:, 1, i], L[:, 0] @ m.V, L[:, 1] @ m.V])
    want = D @ np.linalg.lstsq(D, Y[:, i], rcond=None)[0]
    np.testing.assert_allclose(m.predict(L)[:, i], want, atol=1e-4)


def test_shared_with_separate_lag_counts_solves_least_squares():
    r = rng(13)
    W = people(lambda i: simulate(r, lambda x, y: .5 * x, 5), 4, p=6)
    L, Y = core._stack(W)
    m = core.Shared(6, 2, ps=2).fit(W)
    D = np.column_stack([L[:, :, 3], L[:, 0] @ m.V, L[:, 1] @ m.V])
    np.testing.assert_allclose(m.predict(L)[:, 3], D @ np.linalg.lstsq(D, Y[:, 3], rcond=None)[0], atol=1e-4)


def test_separable_limits():
    W = shared_data(1, n=6, n_people=6)
    L, Y = core._stack(W)
    np.testing.assert_allclose(core.Separable(2, 1e7).fit(W).predict(L), core.AR(2).fit(W).predict(L), atol=1e-4)
    # With one lag and no penalty it is an unrestricted VAR(1).
    np.testing.assert_allclose(core.Separable(1, 1e-9).fit(W).predict(L), core.VAR(1, 0).fit(W).predict(L), atol=1e-5)


def test_separable_also_fits_a_purely_directed_delayed_system():
    """A tie with VAR is therefore NOT evidence against directed, delayed influence."""
    n, r = 8, rng(14)
    ring = .4 * np.eye(n) + .4 * np.roll(np.eye(n), 1, 1)
    W = people(lambda i: simulate(r, lambda x, y: ring @ x, n))
    M = dict(ar=lambda: core.AR(2), var=lambda: core.VAR(2, .01), sep=lambda: core.Separable(2, .01))
    s, _ = core.cross_validate(W, half(30), M)
    assert (s["var"] - s["ar"]).mean() > .05
    assert abs((s["sep"] - s["var"]).mean()) < .005


def test_subset_full_is_var_and_identity_is_ridge_ar():
    W = shared_data(1, n=6, n_people=6)
    L, Y = core._stack(W)
    full = core.Subset(np.ones((6, 6)), 2, .05).fit(W)
    np.testing.assert_allclose(full.predict(L), core.VAR(2, .05).fit(W).predict(L))
    own = core.Subset(np.zeros((6, 6)), 2, .05).fit(W)           # the diagonal is always added
    for i in range(6):
        A = L[:, :, i]
        b = np.linalg.solve(A.T @ A + .05 * len(A) * np.eye(2), A.T @ Y[:, i])
        np.testing.assert_allclose(own.predict(L)[:, i], A @ b)
    np.testing.assert_allclose(core.Subset(np.eye(6), 2, 0).fit(W).predict(L), core.AR(2).fit(W).predict(L))


def test_subset_mask_is_target_by_source():
    W = shared_data(1, n=5, n_people=5)
    mask = np.zeros((5, 5), bool)
    mask[1, 3] = True                                              # region 1 sees region 3, not the reverse
    B = core.Subset(mask, 2).fit(W).B
    assert set(np.flatnonzero(B[:, 1])) == {1, 3, 6, 8}
    assert set(np.flatnonzero(B[:, 3])) == {3, 8}


# ---------------------------------------------------------------- tuning and cross-validation

class Spy:
    """Predicts a constant and records which people were used for fitting and for prediction."""

    def __init__(self, log, value=0.):
        self.log, self.value = log, value

    def fit(self, W):
        self.seen = {int(w[0][0, 0, 0]) for w in W}
        self.log.append(("fit", self.seen))
        return self

    def predict(self, L):
        self.log.append(("predict", self.seen, int(L[0, 0, 0])))
        return np.full((len(L), 2), self.value)


def tagged(n_people, T=20):
    r = rng(6)
    return [(np.full((T, 1, 2), float(i)), 1 + .1 * r.standard_normal((T, 2))) for i in range(n_people)]


def test_tuned_picks_the_better_candidate():
    n = 6
    ring = .4 * np.eye(n) + .4 * np.roll(np.eye(n), 1, 1)
    r = rng(7)
    W = people(lambda i: simulate(r, lambda x, y: ring @ x, n), 16)
    bad, good = (lambda: core.VAR(2, 50.)), (lambda: core.VAR(2, .001))
    assert core.Tuned([bad, good]).fit(W).choice == 1
    m = core.Tuned([good, bad]).fit(W)
    assert m.choice == 0
    np.testing.assert_allclose(m.predict(W[0][0]), good().fit(W).predict(W[0][0]))


def test_nobody_is_scored_by_a_model_that_saw_them_including_inner_folds():
    n, pat, log = 23, half(23), []
    W = tagged(n)
    M = dict(tuned=lambda: core.Tuned([lambda: Spy(log, 0.), lambda: Spy(log, 1.)]))
    scores, choices = core.cross_validate(W, pat, M)
    assert choices["tuned"] == [1] * 5 and np.isfinite(scores["tuned"]).all()
    for e in log:
        if e[0] == "predict":
            assert e[2] not in e[1]
    # Within each outer fold: 8 inner fits, then the refit. No inner fit or inner score touches the test people.
    pos = 0
    for tr, te in core.folds(pat):
        block, fits = [], 0
        while pos < len(log) and not (log[pos][0] == "fit" and fits == 9):
            fits += log[pos][0] == "fit"
            block.append(log[pos])
            pos += 1
        used = set().union(*(e[1] for e in block))
        assert used == set(tr)
        assert [e[2] for e in block[-len(te):]] == list(te)
        assert not {e[2] for e in block[:-len(te)] if e[0] == "predict"} & set(te)
    assert pos == len(log)


class Memoriser:
    """Returns the stored target whenever a predictor window was seen in training, otherwise zero."""

    def fit(self, W):
        self.d = {l.tobytes(): y for L, Y in W for l, y in zip(L, Y)}
        return self

    def predict(self, L):
        return np.array([self.d.get(l.tobytes(), np.zeros(L.shape[2])) for l in L])


def test_memorising_model_scores_zero():
    r = rng(8)
    W = [(r.standard_normal((30, 2, 3)), r.standard_normal((30, 3))) for _ in range(20)]
    assert core.r2(W[0][1], Memoriser().fit(W).predict(W[0][0])) == 1
    s, _ = core.cross_validate(W, half(20), dict(m=Memoriser))
    np.testing.assert_array_equal(s["m"], 0)


def test_cross_validate_by_region_and_empty_person():
    W = shared_data(1, n=5, n_people=15)
    W[4] = (np.zeros((0, 2, 5)), np.zeros((0, 5)))
    M = dict(ar=lambda: core.AR(2))
    a, _ = core.cross_validate(W, half(15), M)
    b, _ = core.cross_validate(W, half(15), M, by_region=True)
    assert b["ar"].shape == (15, 5)
    assert np.isnan(a["ar"][4]) and np.isfinite(np.delete(a["ar"], 4)).all()
    w = np.array([(y ** 2).sum(0) if len(y) else np.ones(5) for _, y in W])
    np.testing.assert_allclose((b["ar"] * w).sum(1) / w.sum(1), a["ar"])


def test_folds_partition_people_and_balance_groups():
    pat = np.arange(97) < 42
    te = [t for _, t in core.folds(pat)]
    assert sorted(np.concatenate(te)) == list(range(97))
    assert all(8 <= pat[t].sum() <= 9 for t in te)
    assert all(not set(a) & set(b) for a, b in core.folds(pat))


# ---------------------------------------------------------------- scores and statistics

def test_r2():
    Y = np.array([[1., 2.], [3., 4.]])
    assert core.r2(Y, Y) == 1 and core.r2(Y, 0 * Y) == 0
    assert core.r2(Y, Y - 1) == pytest.approx(1 - 4 / 30)
    assert core.r2(Y, -Y) == pytest.approx(-3)


def test_boot_mean():
    r = rng(9)
    b = core.boot_mean(np.array([1., -1., 3., np.nan]), 100)
    assert b["mean"] == 1 and b["n"] == 3 and b["wins"] == 2
    cover = np.mean([(lambda b: b["lo"] <= .3 <= b["hi"])(core.boot_mean(.3 + r.standard_normal(97), 500, seed=i))
                     for i in range(600)])
    assert .92 < cover < .975


def covariates(r, n=60):
    return np.column_stack([np.ones(n), np.arange(n) % 2, r.standard_normal((n, 2))])


def test_ols_matches_closed_form_and_known_group_t():
    r = rng(10)
    X = covariates(r)
    y = X @ [1, .5, 2, -1] + r.standard_normal(60)
    o = core.ols(y, X, n_perm=50)
    # Frisch-Waugh: partial out the other columns, then simple regression
    Z = X[:, [0, 2, 3]]
    Q = np.eye(60) - Z @ np.linalg.pinv(Z)
    x, v = Q @ X[:, 1], Q @ y
    b = x @ v / (x @ x)
    assert o["beta"] == pytest.approx(b)
    assert o["t"] == pytest.approx(b / np.sqrt(((v - b * x) ** 2).sum() / 56 / (x @ x)))
    from scipy.stats import ttest_ind
    o = core.ols(y, X[:, :2], n_perm=50)
    assert o["t"] == pytest.approx(ttest_ind(y[1::2], y[::2]).statistic)


def test_ols_permutation_p_is_uniform_under_the_null_and_small_under_an_effect():
    r = rng(11)
    X = covariates(r)
    p = np.array([core.ols(3 * X[:, 2] + r.standard_normal(60), X, n_perm=39, seed=i)["p"] for i in range(500)])
    assert .025 < (p <= .05).mean() < .08
    assert abs(p.mean() - .51) < .045                       # p lies on 1/40 ... 40/40, so its null mean is 0.5125
    assert core.ols(2 * X[:, 1] + r.standard_normal(60), X, n_perm=199)["p"] == pytest.approx(1 / 200)


def test_global_signal_regressed():
    r = rng(12)
    co = dict(name="toy", series=[r.standard_normal((80, 6)) + 2 * r.standard_normal((80, 1)) for _ in range(3)])
    before = [x.copy() for x in co["series"]]
    out = core.global_signal_regressed(co)
    for x, y, b in zip(co["series"], out["series"], before):
        np.testing.assert_array_equal(x, b)
        g = x.mean(1)
        assert max(abs(np.corrcoef(g, y[:, i])[0, 1]) for i in range(6)) < 1e-10
        np.testing.assert_allclose(y.std(0), 1)
        np.testing.assert_allclose(y.mean(0), 0, atol=1e-12)


def test_design_columns():
    sub = pd.DataFrame(dict(age=[20, 30, 40, 50], sex=["Male", "F", "female", "m"], fd=[.1, .2, .2, .4],
                            frames=[150, 100, 120, 90], group=["Patient", "Control", "Patient", "Control"]))
    extra = np.array([1., 2., 3., 9.])
    X = core.design(sub, [extra])
    assert X.shape == (4, 7)
    np.testing.assert_array_equal(X[:, 0], 1)
    np.testing.assert_array_equal(X[:, 1], [1, 0, 1, 0])
    np.testing.assert_allclose(X[:, 3], [1, -1, -1, 1])
    np.testing.assert_allclose(X[:, 2:].mean(0), 0, atol=1e-12)
    np.testing.assert_allclose(X[:, 2:].std(0), 1)
    for c, v in zip(range(2, 7), [sub["age"], [1, 0, 0, 1], sub["fd"], sub["frames"], extra]):
        assert np.corrcoef(X[:, c], np.asarray(v, float))[0, 1] == pytest.approx(1)


def test_cohen_d():
    a, b = np.array([1., 2., 3.]), np.array([3., 4., 5.])
    assert core.cohen_d(a, b) == pytest.approx(-2)
