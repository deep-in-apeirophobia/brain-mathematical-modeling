import json
import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import circuit as c  # noqa: E402

ORIGINAL = c.ORIGINAL / "results"


def test_original_fast_circuit_matches_saved_results():
    assert max(c.reproduce_circuit()["max_abs_difference"].values()) < 1e-8


def test_original_autonomous_course_matches_saved_reference():
    saved = json.loads((ORIGINAL / "sim2_course.json").read_text())["stats"]
    course = c.mb.simulate_course(c.mb.BD, seed=4)
    assert c.mb.course_stats(course) == pytest.approx(saved)
    assert not np.any((course["m"] > 0.35) & (course["s"] > 0.5))


def test_revision_changes_only_the_three_brakes():
    changed = {k for k in c.mb.BD.__dataclass_fields__ if getattr(c.params(), k) != getattr(c.mb.BD, k)}
    assert changed == set(c.BRAKES)
    assert c.params(1.0) == c.mb.BD


@pytest.mark.parametrize("shape", [(2,), (5, 2), (3, 4, 2), (0, 2)])
def test_shape_and_range(shape):
    x = np.random.default_rng(0).uniform(size=shape)
    before = x.copy()
    y = c.readout(x)
    assert y.shape == shape and np.all((y >= 0) & (y <= 1))
    assert np.array_equal(x, before)


def test_batch_equals_single_calls():
    x = np.random.default_rng(1).uniform(size=(50, 2))
    assert np.array_equal(c.readout(x), np.array([c.readout(v) for v in x]))


def test_bad_input():
    for bad in (0.5, [0.1, 0.2, 0.3], [np.nan, 0.0], [0.0, np.inf]):
        with pytest.raises(ValueError):
            c.readout(bad)
    assert np.array_equal(c.readout([-1.0, 2.0]), c.readout([0.0, 1.0]))


def test_corners():
    rest, dep, act, mix = c.readout(list(c.CORNERS.values()))
    assert np.allclose(rest, 0, atol=1e-9)
    assert dep[0] > 0.95 and dep[1] == 0
    assert act[1] > 0.99 and act[0] < 0.05
    assert mix[0] > 0.95 and mix[1] > 0.75


def test_original_circuit_cannot_express_the_mix():
    d, m = c.corner_symptoms(c.params(1.0))
    assert d[1, 1] > 0.95 and m[1, 1] < 0.05


def test_depression_alone_still_suppresses_reward_activity():
    rest, dep = c.equilibrium([[0, 0], [1, 0]])
    assert np.all(dep[c.REWARD] < 0.9 * rest[c.REWARD])


def test_monotone_and_graded():
    s = c.default_readout().table
    assert np.all(np.diff(s[..., 0], axis=0) > 0) and np.all(np.diff(s[..., 1], axis=1) > 0)
    assert np.abs(np.diff(s, axis=0)).max() < 0.02 and np.abs(np.diff(s, axis=1)).max() < 0.02


def test_interpolation_matches_direct_solution():
    x = np.random.default_rng(2).uniform(size=(500, 2))
    assert np.abs(c.readout(x) - c.default_readout().symptoms(c.equilibrium(x))).max() < 1e-3


def test_equilibrium_is_unique_and_stable():
    q = c.equilibrium_checks()
    assert q["max_spread_between_starts"] < 1e-7
    assert q["leading_eigenvalue_per_tau"][1] < 0
    assert q["heterogeneous_tau"]["unstable"] == 0


def test_simulated_dynamics_reach_the_readout():
    x = np.array(list(c.CORNERS.values()))
    r = c.simulate(x, 2.0, r0=c.equilibrium(x[::-1]))
    assert np.abs(c.default_readout().symptoms(r[-1]) - c.readout(x)).max() < 1e-4


def test_saved_calibration_selects_the_brake():
    levels = json.loads((c.HERE / "results" / "circuit.json").read_text())["calibration"]["levels"]
    ok = [q["brake"] for q in levels if q["M_mixed_perturbed_p5_p50_p95"][0] >= 0.5]
    assert max(ok) == c.BRAKE
