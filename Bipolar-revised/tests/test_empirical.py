"""Tests for empirical.py.

Run from the repository root:
    uv run --no-project --with numpy --with openpyxl --with pytest python -m pytest Bipolar-revised/tests/test_empirical.py -q

Tests marked `data` read the cached digiBP workbook (downloading the pinned commit once).
They are skipped when it cannot be fetched.
"""
import json
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import empirical as E  # noqa: E402


def synthetic(P=30, T=42, phi=(0.6, 0.3), seed=0, missing=0.12):
    rng = np.random.default_rng(seed)
    z = np.zeros((P, T, 2))
    z[:, 0] = rng.normal(size=(P, 2))
    for t in range(1, T):
        z[:, t] = np.array(phi) * z[:, t - 1] + rng.normal(size=(P, 2)) * np.sqrt(1 - np.array(phi) ** 2)
    Y = 10 + rng.uniform(1, 4, (P, 1, 2)) * z
    gone = rng.random((P, T)) < missing
    Y[gone] = np.nan
    return Y


@pytest.fixture(scope="module")
def real():
    try:
        return E.load_data(), E.load_covariates()
    except Exception as e:  # no network and no cache
        pytest.skip(f"digiBP workbook unavailable: {e}")


# ------------------------------------------------------------------ data handling

def test_checksum_mismatch_is_rejected(tmp_path):
    p = E.cache_path(tmp_path)
    p.parent.mkdir(parents=True)
    p.write_bytes(b"not the workbook")
    with pytest.raises(ValueError, match="checksum"):
        E.fetch(tmp_path, download=False)


def test_missing_cache_without_download(tmp_path):
    with pytest.raises(FileNotFoundError):
        E.fetch(tmp_path, download=False)


def test_cache_is_outside_the_repository():
    repo = Path(E.__file__).resolve().parents[1]
    assert repo not in E.cache_path().resolve().parents
    assert E.COMMIT in str(E.cache_path())


def test_load_data(real):
    Y, C = real
    assert Y.shape == (43, 42, 2) and C.shape == (43, 42, 3)
    assert np.isfinite(Y).all(2).sum() == 1614
    assert (np.isfinite(Y[:, :, 0]) == np.isfinite(Y[:, :, 1])).all()
    assert np.nanmin(Y) == 0 and np.nanmax(Y[:, :, 0]) == 42 and np.nanmax(Y[:, :, 1]) == 30
    assert np.isnan(E.training_view(Y)[:, 28:]).all()
    assert np.array_equal(E.training_view(Y)[:, :28], Y[:, :28], equal_nan=True)


# ------------------------------------------------------------------------- split

@pytest.mark.parametrize("h", [1, 3])
def test_split_rules(h):
    Y = synthetic()
    s = E.make_split(Y, 28, h)
    obs = np.isfinite(Y).all(2)
    for i, o in np.argwhere(s.test):
        target_day = o + 1 + h
        assert 28 + h <= target_day <= 42 and obs[i, o] and obs[i, o + h] and s.keep[i]
    for i, o in np.argwhere(s.train):
        assert o + 1 + h <= 28 and obs[i, o] and obs[i, o + h]
    # every admissible pair is used, starting from the last training day
    want = sum(obs[i, t - h] and obs[i, t] for i in np.flatnonzero(s.keep) for t in range(27 + h, 42))
    assert s.test.sum() == want
    assert s.test[:, 27].any() and not s.test[:, :27].any()
    assert not (s.train & s.test).any()


def test_scaling_uses_training_days_only():
    Y = synthetic()
    Y2 = Y.copy()
    Y2[:, 28:] += 100
    a, b = E.make_split(Y, 28, 1), E.make_split(Y2, 28, 1)
    assert np.allclose(a.mu, b.mu) and np.allclose(a.sd, b.sd)


def test_eligibility_needs_seven_values_and_variation():
    Y = synthetic()
    Y[0, 6:28] = np.nan       # six training values at most
    Y[1, :28, 1] = 3.0        # no variation in m
    s = E.make_split(Y, 28, 1)
    assert not s.keep[0] and not s.keep[1] and s.keep[2:].any()


# --------------------------------------------------------------------- no leakage

@pytest.mark.parametrize("locf", [False, True])
def test_features_do_not_see_the_future(locf):
    Y = synthetic(seed=1)
    z = E.make_split(Y, 28, 1).z
    F = E.features(z, locf=locf)
    rng = np.random.default_rng(2)
    for o in (5, 27, 30, 40):
        z2 = z.copy()
        z2[:, o + 1:] = rng.normal(size=z2[:, o + 1:].shape)
        assert np.array_equal(E.features(z2, locf=locf)[:, : o + 1], F[:, : o + 1], equal_nan=True)


@pytest.mark.parametrize("h", [1, 3])
def test_fits_ignore_test_period_and_forecasts_ignore_later_days(h):
    Y = synthetic(seed=3)
    p = E.Problem(Y, 28, h)
    Y2 = Y.copy()
    Y2[:, 28:] = np.where(np.isfinite(Y[:, 28:]), Y[:, 28:] * 2 + 1, np.nan)
    p2 = E.Problem(Y2, 28, h)
    for m in E.MODELS:
        B, hyper = p.fit(m)
        B2, hyper2 = p2.fit(m)
        assert np.allclose(B, B2) and hyper == hyper2, m
    # changing everything after one origin leaves that origin's forecast unchanged
    o = 33
    Y3 = Y.copy()
    Y3[:, o + 1:] = np.where(np.isfinite(Y[:, o + 1:]), 0.0, np.nan)
    p3 = E.Problem(Y3, 28, h)
    for m in E.MODELS:
        a, b = p.predict(p.fit(m)[0])[:, o + h], p3.predict(p3.fit(m)[0])[:, o + h]
        assert np.allclose(a, b, equal_nan=True), m


def test_run_forecaster_only_passes_the_past():
    Y = synthetic(seed=4)
    seen = []

    def fn(hist, h):
        seen.append(hist.shape[0])
        assert np.isfinite(hist[-1]).all()
        return hist[-1]

    pred = E.run_forecaster(fn, Y, 3)
    s = E.make_split(Y, 28, 3)
    assert len(seen) == s.test[s.scored].sum() and min(seen) >= 28 and max(seen) <= 39
    assert np.isfinite(pred[:, :28]).sum() == 0


# ------------------------------------------------------------------------ scoring

@pytest.mark.parametrize("h", [1, 3])
def test_api_scores_match_the_baselines(h):
    Y = synthetic(seed=5)
    p = E.Problem(Y, 28, h)
    sc = p.S["test"]["n"] > 0
    base = E.baseline_losses(Y, h)
    preds = E.baseline_forecasts(Y, h)
    for m in E.MODELS:                      # explicit forecasts agree with the closed-form loss
        r = E.score_forecasts(preds[m], Y, h)
        assert np.allclose(r["per_participant_mse"], base[m]), m
        assert np.allclose(base[m], p.losses(p.fit(m)[0])[sc])
    r = E.score_forecasts(E.run_forecaster(lambda hist, h: hist[-1], Y, h), Y, h)
    assert np.allclose(r["per_participant_mse"], base["persistence"])
    assert r["n_pairs"] == p.split.test.sum() and r["n_people"] == sc.sum()


def test_missing_forecast_is_an_error():
    Y = synthetic(seed=6)
    pred = E.baseline_forecasts(Y, 1, names=["persistence"])["persistence"]
    i, t = np.argwhere(np.isfinite(pred).all(2))[0]
    pred[i, t] = np.nan
    with pytest.raises(ValueError):
        E.score_forecasts(pred, Y, 1)


def test_recovers_autoregression_and_ranks_models():
    Y = synthetic(P=400, phi=(0.6, 0.3), seed=7, missing=0.05)
    p = E.Problem(Y, 28, 1)
    B, _ = p.fit("ar_separate")
    # Centering on a 28-day personal mean biases the slope down by about (1 + phi) / 28
    # plus a scaling effect, so the check is one-sided around the generating values.
    assert 0.42 < B[0, 0] < 0.62 and 0.15 < B[1, 1] < 0.32 and B[0, 0] > B[1, 1] + 0.15
    L = {m: p.losses(p.fit(m)[0]).mean() for m in E.MODELS}
    assert L["ar_separate"] < L["mean"] and L["ar_separate"] < L["persistence"]
    assert L["ar_separate"] < L["opposite_axis"] and L["ar_separate"] < L["rank_one"]


def test_rank_one_is_rank_one_and_opposite_axis_is_antisymmetric():
    p = E.Problem(synthetic(seed=8), 28, 1)
    assert np.linalg.matrix_rank(p.fit("rank_one")[0][:2]) == 1
    B = p.fit("opposite_axis")[0][:2]
    assert np.allclose(B, B.T) and np.allclose(B[0, 0], -B[0, 1])


def test_paired_compare():
    a, b = np.array([2.0, 2.0, 2.0, 2.0]), np.array([1.0, 1.0, 1.0, 3.0])
    c = E.paired_compare(a, b, 500)
    assert c["wins"] == 3 and c["n"] == 4 and abs(c["mse_gain"] - 0.5) < 1e-12
    assert c["ci95_fixed_fit"][0] <= 0.5 <= c["ci95_fixed_fit"][1]


def test_locf_adds_pairs():
    Y = synthetic(seed=9, missing=0.25)
    assert E.Problem(Y, 28, 1, locf=True).split.test.sum() > E.Problem(Y, 28, 1).split.test.sum()


# ------------------------------------------------------------------- real results

def test_reproduces_review(real):
    Y, C = real
    r = E.reproduce_review(Y, C)
    assert (r["n_scored_people"], r["n_test_pairs"]) == (38, 670)
    for m, v in r["review_reported"]["rmse"].items():
        assert round(r["rmse"][m], 3) == v, m
    c = r["comparisons"]["rank_one__vs__ar_separate"]
    assert c["wins"] == 29 and round(c["mse_gain"], 3) == 0.091
    assert [round(x, 3) for x in c["ci95_fixed_fit"]] == [0.034, 0.167]
    c = r["comparisons"]["ar_separate__vs__var_bivariate"]
    assert round(c["mse_gain"], 3) == 0.009 and [round(x, 3) for x in c["ci95_fixed_fit"]] == [-0.006, 0.025]
    w = r["other_training_windows"]
    assert round(w["14"]["persistence"], 3) == 1.755 and round(w["14"]["ar_separate"], 3) == 1.943
    assert round(w["28"]["persistence"], 3) == 1.129 and round(w["28"]["ar_separate"], 3) == 1.037
    s = r["sleep_and_steps"]
    assert (s["n_scored_people"], s["n_test_pairs"]) == (32, 515)
    assert round(s["rmse_var"], 3) == 1.257 and round(s["rmse_var_plus"], 3) == 1.253


def test_primary_protocol_on_real_data(real):
    Y, _ = real
    for h in (1, 3):
        s = E.make_split(Y, 28, h)
        obs = np.isfinite(Y).all(2)
        for i, o in np.argwhere(s.test):
            assert o + 1 + h >= 29 and obs[i, o] and obs[i, o + h]
        base = E.baseline_losses(Y, h)
        r = E.score_forecasts(E.baseline_forecasts(Y, h, names=["var_bivariate"])["var_bivariate"], Y, h)
        assert np.allclose(r["per_participant_mse"], base["var_bivariate"])


def test_results_file_is_aggregate_only():
    if not E.RESULTS.exists():
        pytest.skip("results not generated yet")
    res = json.loads(E.RESULTS.read_text())
    assert res["source"]["commit"] == E.COMMIT and res["source"]["sha256"] == E.SHA256

    def walk(x, path=""):
        if isinstance(x, dict):
            assert "per_participant_mse" not in x and "participants" not in x, path
            for k, v in x.items():
                walk(v, f"{path}/{k}")
        elif isinstance(x, list):
            assert len(x) <= 7, path          # no per-person or per-day record arrays
            for v in x:
                walk(v, path)
    walk(res)
    rep = res["review_reproduction"]
    assert round(rep["rmse"]["ar_separate"], 3) == 1.3
    assert set(res["primary"]) == {"h1", "h3"}
