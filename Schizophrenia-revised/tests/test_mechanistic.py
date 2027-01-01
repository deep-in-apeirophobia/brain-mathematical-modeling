"""Fast checks of mechanistic.py and wholebrain.py. Synthetic data only; the atlas file is the only real input.

Run from Schizophrenia-revised/:  ./py -m pytest tests/test_mechanistic.py -q
"""

import sys
from pathlib import Path

import numpy as np
from scipy.linalg import expm, solve_continuous_lyapunov, solve_discrete_lyapunov

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import core  # noqa: E402
import mechanistic as me  # noqa: E402
import wholebrain as wb  # noqa: E402


def toy_cohort(n_regions, people=10, frames=60, seed=0):
    """Random walk-like series with a gap in the middle, so that windows have to respect runs."""
    rng = np.random.default_rng(seed)
    series, fr = [], []
    for _ in range(people):
        e = rng.standard_normal((frames, n_regions))
        x = np.zeros_like(e)
        for t in range(1, frames):
            x[t] = 0.5 * x[t - 1] + 0.2 * x[t - 1].mean() + e[t]
        x = (x - x.mean(0)) / x.std(0)
        keep = np.r_[0:25, 30:frames]
        series.append(x[keep])
        fr.append(keep)
    return dict(name="toy", series=series, frames=fr, patient=np.arange(people) % 2 == 0,
                regions=np.arange(n_regions))


def test_lagged_cov_matches_lyapunov():
    rng = np.random.default_rng(0)
    A = rng.standard_normal((6, 6))
    A -= (np.linalg.eigvals(A).real.max() + 1) * np.eye(6)
    Q = rng.standard_normal((6, 6))
    Q = Q @ Q.T
    w = np.concatenate([[0], np.geomspace(1e-4, 1e5, 40000)])
    C0, C1 = wb.lagged_cov(A, Q, [0, 0.7], w, np.ones(len(w)))
    S = solve_continuous_lyapunov(A, -Q)
    assert np.abs(C0 - S).max() < 1e-4 * np.abs(S).max()
    assert np.abs(C1 - expm(0.7 * A) @ S).max() < 1e-4 * np.abs(S).max()      # C(tau) = e^{A tau} C(0)


def test_model_zero_frequency_limit_and_noise_cov():
    """With a flat filter that only passes very slow frequencies, lag-0 covariance is proportional to the
    baseline's zero-frequency covariance Model.cov()."""
    m = wb.Model(0.75, 1.0, -0.4, kappa=0.5)
    A = m.linear()
    w = np.linspace(0, 0.02, 41)                   # far below the slowest model rate (several per second)
    C0 = wb.lagged_cov(A, m.noise_cov(), [0.0], w, np.ones(len(w)), rows=np.arange(m.N))[0]
    Z = m.cov()
    assert np.corrcoef(C0.ravel(), Z.ravel())[0, 1] > 0.9999
    assert np.allclose(C0 / C0[0, 0], Z / Z[0, 0], rtol=2e-3, atol=2e-3 * np.abs(Z / Z[0, 0]).max())


def test_hrf_gain_is_the_transform_of_the_double_gamma():
    from scipy.stats import gamma
    t = np.arange(0, 80, 0.01)
    h = gamma.pdf(t, 6) - gamma.pdf(t, 16) / 6
    for f in (0.0, 0.03, 0.1, 0.2):
        num = np.abs(np.sum(h * np.exp(-2j * np.pi * f * t)) * 0.01) ** 2
        assert abs(num - wb.hrf_gain2(2 * np.pi * f)) < 1e-4
    assert wb.highpass_gain2(0.0) < 1e-6 and abs(wb.highpass_gain2(2 * np.pi * 0.01) - 0.5) < 1e-9


def test_conditional_mean_recovers_known_var2():
    rng = np.random.default_rng(1)
    n = 5
    B1, B2 = 0.4 * rng.standard_normal((n, n)) / np.sqrt(n), 0.2 * rng.standard_normal((n, n)) / np.sqrt(n)
    F = np.block([[B1, B2], [np.eye(n), np.zeros((n, n))]])
    assert np.abs(np.linalg.eigvals(F)).max() < 1
    Sig = rng.standard_normal((n, n))
    Sig = Sig @ Sig.T + np.eye(n)
    P = solve_discrete_lyapunov(F, np.block([[Sig, np.zeros((n, n))], [np.zeros((n, n)), np.zeros((n, n))]]))
    C0, C1 = P[:n, :n], P[:n, n:]                       # E[x(t) x(t)'], E[x(t) x(t-1)']
    C2 = B1 @ C1 + B2 @ C0                              # E[x(t+1) x(t-1)']
    B = me.conditional_mean(C0, C1, C2)
    assert np.allclose(B[:n].T, B1, atol=1e-8) and np.allclose(B[n:].T, B2, atol=1e-8)
    assert abs(me.model_r2(B, (C0, C1, C2)) - (1 - np.trace(Sig) / np.trace(C0))) < 1e-8


def test_empirical_moments_orientation():
    """empirical() returns C_k[i, j] = E[x_i(t+k) x_j(t)], the convention conditional_mean expects: on a long
    simulated VAR(1) the conditional-mean coefficients must come back as the generating matrix."""
    rng = np.random.default_rng(2)
    n, T = 4, 60000
    A = 0.5 * rng.standard_normal((n, n)) / np.sqrt(n)
    x = np.zeros((T, n))
    for t in range(1, T):
        x[t] = A @ x[t - 1] + rng.standard_normal(n)
    mom = me.moments([core.windows([x], 1, 2)])
    B = me.conditional_mean(*me.empirical(*[mom[0][k] for k in (0, 1, 3)]))
    assert np.abs(B[:n].T - A).max() < 0.03 and np.abs(B[n:]).max() < 0.03


def test_permuted_connectome_null():
    c = me.connectomes(np.arange(114))
    rng = np.random.default_rng(0)
    for W in c.values():
        p = rng.permutation(114)
        Wp = W[np.ix_(p, p)]
        assert Wp[3, 7] == W[p[3], p[7]]
        assert np.allclose(np.sort(Wp.ravel()), np.sort(W.ravel())) and np.allclose(Wp, Wp.T)
        assert np.all(np.diag(Wp) == 0) and not np.allclose(Wp, W)
        assert np.allclose(np.sort(me.permuted(W, rng).sum(1)), np.sort(W.sum(1)))     # strengths move with labels


def test_mask_nulls_keep_degree_and_distance():
    reg = np.arange(114)
    mask, D = me.connectomes(reg)["raw"] > 0, me.distances(reg)
    rng = np.random.default_rng(0)
    R, M = me.random_mask(mask, rng), me.distance_mask(mask, D, rng)
    for Z in (R, M):
        assert np.array_equal(Z.sum(1), mask.sum(1)) and not Z.diagonal().any() and not np.array_equal(Z, mask)
    real, rand, matched = D[mask].mean(), D[R].mean(), D[M].mean()
    assert abs(matched - real) < 0.15 * abs(rand - real)        # distance is matched, the random mask is not
    S = me.distance_rank_surrogate(me.connectomes(reg)["norm"], D)
    assert np.allclose(np.sort(S, 1), np.sort(me.connectomes(reg)["norm"], 1))


def test_fast_cv_equals_core_cross_validate():
    for n in (114, 100):
        co = toy_cohort(n)
        W = core.cohort_windows(co, 1, 2)
        c = me.connectomes(co["regions"])
        mask = c["raw"] > 0
        ref, _ = core.cross_validate(W, co["patient"], {
            "var": lambda: core.VAR(2, 0.05), "sub": lambda: core.Subset(mask, 2, 0.05),
            "b1": lambda: me.Coupled(c["norm"], False), "b2": lambda: me.Coupled(c["norm"], True)})
        mom = me.moments(W)
        fs = me.fold_sums(mom, co["patient"])
        fast = dict(
            var=me.fast_cv(fs, mom, lambda XX, XY, T: np.linalg.solve(XX + 0.05 * T * np.eye(len(XX)), XY)),
            sub=me.fast_cv(fs, mom, lambda XX, XY, T: me.subset_B(XX, XY, T, mask)),
            b1=me.fast_cv(fs, mom, lambda XX, XY, T: me.coupled_B(XX, XY, c["norm"], False)),
            b2=me.fast_cv(fs, mom, lambda XX, XY, T: me.coupled_B(XX, XY, c["norm"], True)))
        for k in ref:
            assert np.allclose(ref[k], fast[k], atol=1e-8), k


def test_global_gain_is_least_squares():
    """b1 from the Frisch-Waugh elimination equals a brute-force least squares over all 2N + 2 coefficients."""
    co = toy_cohort(12, people=4)
    rng = np.random.default_rng(3)
    Wc = np.abs(rng.standard_normal((12, 12)))
    np.fill_diagonal(Wc, 0)
    L, Y = core._stack(core.cohort_windows(co, 1, 2))
    T, n = len(Y), 12
    X = np.zeros((T * n, 2 * n + 2))
    for i in range(n):
        r = slice(i * T, (i + 1) * T)
        X[r, 2 * i], X[r, 2 * i + 1] = L[:, 0, i], L[:, 1, i]
        X[r, -2], X[r, -1] = L[:, 0] @ Wc[i], L[:, 1] @ Wc[i]
    beta = np.linalg.lstsq(X, Y.T.ravel(), rcond=None)[0]
    B = me.Coupled(Wc).fit(core.cohort_windows(co, 1, 2)).B
    assert np.allclose(B[0, 0], beta[0]) and np.allclose(B[n + 1, 1], beta[3])
    assert np.allclose(B[1, 0], beta[-2] * Wc[0, 1]) and np.allclose(B[n + 2, 0], beta[-1] * Wc[0, 2])


def test_cortex_only_sub_block_and_model_moments():
    x = np.array(me.STARTS[0])
    full, nv, slow = me.dmf_moments(x, np.arange(114))
    ctx, _, _ = me.dmf_moments(x, np.arange(100))
    assert slow < 0 and ctx[0].shape == (100, 100)
    for a, b in zip(full, ctx):
        assert np.allclose(a[:100, :100], b)
    assert np.allclose(np.diag(full[0]), 1) and np.allclose(full[0], full[0].T)
    assert np.all(np.diag(full[1]) > np.diag(full[2])) and np.all(np.diag(full[1]) < 1)
    assert me.dmf_loss(x, full, np.arange(114)) < 1e-12                    # a model fits its own moments exactly
    # more measurement noise lowers every correlation and the forecastability of AR and of VAR
    noisy = me.dmf_moments(x, np.arange(114), nv, "Measurement noise eta", 2.0)[0]
    off = ~np.eye(114, dtype=bool)
    assert np.all(np.abs(noisy[0][off]) < np.abs(full[0][off]))
    f = me.forecastability(full, noisy, 0.4)
    assert f["ar_p"] < f["ar_c"] and f["var_p"] < f["var_c"]
    same = me.forecastability(full, full, 0.4)
    assert abs(same["ar_p"] - same["ar_c"]) < 1e-12 and same["var_c"] > same["ar_c"]


def test_block_vec():
    block = core.atlas()["block"]
    M = np.arange(114 * 114, dtype=float).reshape(114, 114)
    M = (M + M.T) / 2
    present, names = me.block_pairs(block)
    v = me.block_vec(M, block)
    i, j = np.flatnonzero(block == "SMN"), np.flatnonzero(block == "THA")
    assert np.isclose(v[names.index("SMN-THA")], M[np.ix_(i, j)].mean())
    assert len(me.block_pairs(block[:100])[0]) == 7 and me.block_vec(M[:100, :100], block[:100]).shape == (28,)
