"""uv run --no-project --with pytest --with numpy --with scipy --with matplotlib --with scikit-learn --with numba \
       python -m pytest -p no:cacheprovider Bipolar-revised/tests/test_tracking.py"""

import json
import sys
from pathlib import Path

import numpy as np
import pytest

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import tracking as tk  # noqa: E402

RESULT = tk.HERE / "results" / "tracking.json"


def test_courses_are_disjoint_and_exclude_the_reference():
    assert not set(tk.TRAIN_SEEDS) & set(tk.TEST_SEEDS)
    assert tk.common.REF_SEED not in tk.TRAIN_SEEDS + tk.TEST_SEEDS


def test_batched_hmm_matches_original():
    rng = np.random.default_rng(0)
    centre = rng.integers(0, 3, (12, 1, 1)) * 2.0
    win = centre + rng.standard_normal((12, 9, 2))
    mu, cov, A, paths = tk.s6.fit_hmm(list(win), restarts=3)
    h = tk.fit_hmm(win, restarts=3)
    np.testing.assert_allclose(h["mu"], mu, atol=1e-8)
    np.testing.assert_allclose(h["cov"], cov, atol=1e-8)
    np.testing.assert_allclose(h["A"], A, atol=1e-8)
    assert np.array_equal(tk.decode(h, win), np.array(paths))


def test_compiled_circuit_matches_original():
    m, s = np.array([-0.4, 0.0, 0.7]), np.array([0.9, 0.2, 0.0])
    a = tk.mb.run_fast(tk.mb.BD, m, s, 6.0, sigma=0.05, seed=9)
    np.testing.assert_allclose(tk.run_fast(tk.mb.BD, m, s, 6.0, 0.05, 9), a, atol=1e-10)


def test_window_features_match_original_formula():
    y = np.random.default_rng(1).standard_normal((60, 3, 8))
    f = tk.scan_features(y)
    C = np.corrcoef(y[10:40, 2].T)
    i, j = tk.EDGE6[3]
    assert f["win"][2, 1, 3] == pytest.approx(np.arctanh(C[i, j]))
    assert f["fc28"].shape == (3, 28)


def test_history_is_causal_and_counts_days():
    y = np.array([2, 2, 0, 0, 0, 1, 1, 0, 2])
    h = tk.history(y)
    for t in range(1, len(y)):
        changed = y.copy()
        changed[t:] = (changed[t:] + 1) % 3
        np.testing.assert_array_equal(tk.history(changed)[:t], h[:t])
    assert h[4, 3] == pytest.approx(np.log1p(6))   # third euthymic visit
    assert h[4, 7] == 1 and h[4, 6] == 0            # came from depression
    assert h[7, 6] == 1 and h[7, 7] == 0            # came from mania
    assert np.all(h[:, 11:].sum(1) == 1)
    assert h[4, 11 + 2 * 6 + 2] == 1                # euthymic, after depression, 6 days


def test_predictors_do_not_see_the_next_visit():
    rng = np.random.default_rng(2)
    n = 12
    c = {"state": rng.integers(0, 3, n), "win": rng.standard_normal((n, 5, 6)), "fc6": rng.standard_normal((n, 6)),
         "fc28": rng.standard_normal((n, 28)), "mood": rng.standard_normal(n), "entry": np.zeros((n, 3), bool),
         **{k: rng.standard_normal(n) for k in ("m", "a", "s", "xi")}}
    hmm = tk.fit_hmm(c["win"], restarts=1, iters=3)
    cols = {c for s in (tk.SETS_NOW, tk.SETS_NEXT) for v in s.values() for c in v}
    a = tk.table([(1, c)], hmm, [0, 1, 2], 1.0)
    t = 6
    d = {k: v.copy() for k, v in c.items()}
    for k in d:
        d[k][t + 1:] = d[k][t + 1:][::-1]
    d["state"][t + 1:] = (c["state"][t + 1:] + 1) % 3
    b = tk.table([(1, d)], hmm, [0, 1, 2], 1.0)
    for k in cols:
        np.testing.assert_array_equal(a[k][:t + 1], b[k][:t + 1], err_msg=k)
    # tracking the current visit may not use the current label either
    d["state"][t] = (c["state"][t] + 1) % 3
    b = tk.table([(1, d)], hmm, [0, 1, 2], 1.0)
    for k in {c for v in tk.SETS_NOW.values() for c in v}:
        np.testing.assert_array_equal(a[k][:t + 1], b[k][:t + 1], err_msg=k)


def test_alert_scores_by_hand():
    r = tk.alert_scores([1, 1, 0, 0, 0], [1, 0, 1, 1, 0])
    assert (r["true_alerts"], r["false_alerts"]) == (1, 2)
    assert r["precision"] == pytest.approx(1 / 3) and r["recall"] == 0.5
    assert r["false_alerts_per_30_at_risk_days"] == pytest.approx(4)
    assert tk.alert_scores([1, 0], [0, 0])["precision"] is None


def test_rank_scores_match_scikit_learn():
    from sklearn.metrics import average_precision_score, roc_auc_score
    rng = np.random.default_rng(3)
    e, p = rng.random(300) < 0.2, rng.integers(0, 20, 300) / 20
    assert tk.auroc_ap(e, p) == pytest.approx((roc_auc_score(e, p), average_precision_score(e, p)))


def test_budget_threshold_respects_budget_with_ties():
    e = np.zeros(100, bool)
    e[:5] = True
    p = np.r_[np.full(5, 0.9), np.full(8, 0.5), np.full(87, 0.1)]
    c = tk.pick_thresholds(e, p)
    assert c["budget"] == 0.5 and c["max_f1"] == 0.9
    assert tk.alert_scores(e, p >= c["budget"])["false_alerts_per_30_at_risk_days"] <= tk.BUDGET


def test_oracle_step_matches_original_course():
    p = tk.mb.with_params(tk.mb.BD, sigma_xi=0.0)   # same landscape, no life events
    land = tk.common.landscape(tk.mb.BD)
    c = tk.mb.simulate_course(p, days=120, land=land, x0=(0.3, 0.1, 0.2), burn=0)
    idx = np.arange(0, len(c["t"]) - tk.STEPS, tk.STEPS)
    slow = np.stack([c[k][idx] for k in ("m", "a", "s", "xi")], 1)
    P = tk.transition_oracle(slow, particles=1, p=p)
    assert np.array_equal(P.argmax(1), c["state"][idx + tk.STEPS])


@pytest.mark.skipif(not RESULT.exists(), reason="run tracking.py first")
def test_saved_results_are_consistent():
    r = json.loads(RESULT.read_text())
    assert r["design"]["test_course_seeds"] == list(tk.TEST_SEEDS)
    assert r["hmm"]["original_reproduction"]["accuracy"] == pytest.approx(
        r["hmm"]["original_reproduction"]["saved_accuracy"], abs=1e-4)
    o = r["onset_in_3_days_from_euthymia"]
    assert o["any"]["onsets"] == o["manic"]["onsets"] + o["depressed"]["onsets"]
    for block in o.values():
        for a in block["alert_half_of_windows"].values():
            assert a["true_alerts"] + a["false_alerts"] == a["alerts"] and a["true_alerts"] <= a["onsets"]
