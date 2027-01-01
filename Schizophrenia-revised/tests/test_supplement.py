"""Tests of the helpers in supplement.py on synthetic data. No cohort file is read. Run: ./py -m pytest tests/test_supplement.py -q"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import supplement as S  # noqa: E402


def test_lag1_median_uses_only_adjacent_kept_frames():
    rng = np.random.default_rng(0)
    e = rng.standard_normal((4000, 5))
    x = e.copy()
    for t in range(1, len(x)):
        x[t] = 0.6 * x[t - 1] + e[t]
    x = (x - x.mean(0)) / x.std(0)
    assert abs(S.lag1_median(x, np.arange(len(x))) - 0.6) < 0.05
    # keep every second frame: no pair is adjacent in time once the gaps are respected, so pairs across a gap
    # must not be used. Keep runs of two frames separated by gaps instead and the estimate must stay near .6.
    keep = (np.arange(len(x)) % 4) < 2
    y = x[keep]
    y = (y - y.mean(0)) / y.std(0)
    assert abs(S.lag1_median(y, np.flatnonzero(keep)) - 0.6) < 0.08
    assert abs(S.lag1_median(e / e.std(0), np.arange(len(e)))) < 0.05


def test_h3_drop_needs_both_lower_bounds_above_margin():
    assert S.h3_drop(0.0165, 0.0100) is True
    assert S.h3_drop(0.0038, 0.0092) is False
    assert S.h3_drop(0.0092, 0.0038) is False
    assert S.h3_drop(0.005, 0.02) is False


def test_medication_flags():
    med = pd.DataFrame(dict(participant_id=["a", "b", "c", "d", "e"],
                            med_name1=["Zyprexa/ Olanzapine", np.nan, "ECT", "Prozac/ Fluoxetine", " "],
                            med_name2=[np.nan, np.nan, np.nan, "Saphris", np.nan],
                            med_dos1=["10", np.nan, np.nan, "20", np.nan]))
    named, anti, seen = S.medication_flags(med)
    assert named.tolist() == [True, False, False, True, False]
    assert anti.tolist() == [True, False, False, True, False]
    assert seen == ["asenapine", "olanzapine"]


def test_group_tests_recovers_a_planted_difference():
    rng = np.random.default_rng(1)
    n = 80
    sub = pd.DataFrame(dict(age=rng.uniform(20, 50, n), sex=rng.choice(["Male", "Female"], n), fd=rng.uniform(.05, .3, n),
                            frames=rng.integers(80, 150, n), group=np.where(np.arange(n) % 2 == 0, "Patient", "Control")))
    co = dict(sub=sub, patient=(sub["group"] == "Patient").to_numpy(), strata=np.where(np.arange(n) % 4 < 2, "A", "B"))
    y = rng.standard_normal(n) * 0.1 - 0.5 * co["patient"]
    orig = S.K.ols
    S.K.ols = lambda y, X, col=1, n_perm=200, seed=0: orig(y, X, col, n_perm, seed)      # fewer permutations: fast
    try:
        r = S.group_tests(y, co, rng.standard_normal(n))
    finally:
        S.K.ols = orig
    for k in ("unadjusted", "adjusted", "adjusted_plus_gs", "low_motion_half", "scanner_A", "scanner_B"):
        assert abs(r[k]["beta"] + 0.5) < 0.1 and r[k]["p"] < 0.05, k
    assert r["adjusted"]["n_patient"] == 40 and r["adjusted"]["n_control"] == 40
    assert r["scanner_A"]["n_patient"] + r["scanner_B"]["n_patient"] == 40
