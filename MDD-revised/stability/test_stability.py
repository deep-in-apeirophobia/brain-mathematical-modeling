"""Run: uv run --no-project --with numpy,scipy,pytest python -B -m pytest -q -p no:cacheprovider"""
import csv
import json
from pathlib import Path

import numpy as np
import pytest

import wc_stability as m

OUT = Path(__file__).parent / "results"
RES = json.loads((OUT / "stability.json").read_text())
ROWS = list(csv.DictReader((OUT / "equilibria_lambda_050.csv").open()))
STABLE = [r for r in ROWS if r["stable"] == "1"]
SEG = {s["id"]: s for s in RES["stable_segments"]}


def state(r):
    return m.newton(np.array([float(r[f"{v}_{k}"]) for v in "EI" for k in m.REGIONS]), 0.5)


@pytest.mark.parametrize("lam", [0, 0.137, 0.5, 1])
def test_parameters_are_affine_in_lambda(lam):
    p, q = m.params(lam), m.wc.mdd(lam)
    for k, v in q.items():
        if k not in ("g_DA",):  # only scales the reward stimulus, absent here
            assert np.allclose(p[k], v, atol=1e-14), k


def test_rhs_matches_original_simulator_step():
    rng = np.random.default_rng(0)
    y = rng.uniform(0.05, 0.45, (20, 16))
    for lam in (0, 0.5, 1):
        p = m.wc.mdd(lam)
        _, E, I = m.wc.simulate(p, m.wc.Protocol(p["dt"]), n=20, noise=False, record_every=1, init=(y[:, :8], y[:, 8:]))
        assert np.allclose((np.hstack([E[0], I[0]]) - y) / p["dt"], m.rhs(y, lam), atol=1e-9)


def test_jacobian_and_lambda_derivative_by_central_differences():
    rng = np.random.default_rng(1)
    for lam in (0.2, 0.8):
        y = rng.uniform(0, 0.5, 16)
        fd = np.column_stack([(m.rhs(y + 1e-6 * d, lam) - m.rhs(y - 1e-6 * d, lam)) / 2e-6 for d in np.eye(16)])
        assert np.abs(fd - m.jac(y, lam)).max() < 1e-5
        assert np.abs((m.rhs(y, lam + 1e-6) - m.rhs(y, lam - 1e-6)) / 2e-6 - m.dlam(y, lam)).max() < 1e-5


def test_review_claims_at_half():
    """High (.480, .429, .413, .406), max Re -30.53; rest max Re -50.41 (mood-models.html)."""
    joint = min(STABLE, key=lambda r: abs(float(r["max_real"]) + 30.53))
    rest = next(r for r in STABLE if r["core_label"] == "rest")
    y = state(joint)
    assert np.allclose(y[[m.IDX[r] for r in ("ACC", "AMY", "AI", "mPFC")]], (.480, .429, .413, .406), atol=5e-4)
    assert m.spectrum(y, .5)[0].real == pytest.approx(-30.53, abs=0.005)
    assert m.spectrum(state(rest), .5)[0].real == pytest.approx(-50.41, abs=0.005)


def test_all_equilibria_at_half():
    ys = [state(r) for r in ROWS]
    assert max(np.abs(m.rhs(y, .5)).max() for y in ys) < 1e-10
    assert len(m.unique(ys)) == len(ys) == 319
    assert sum(m.spectrum(y, .5)[0].real < 0 for y in ys) == len(STABLE) == 10
    assert {r["limbic"] for r in STABLE} == {"neither", "ACC-only", "AMY-only", "joint"}


def test_exhaustive_search_agrees_at_half():
    roots, _, undecided = m.exhaustive(0.5)
    assert undecided == 0 and len(roots) == len(ROWS)
    assert all(min(np.abs(y - z).max() for z in roots) < 1e-7 for y in map(state, ROWS))


def test_every_enumerated_root_lies_on_a_curve():
    assert all(e["multistart"] == e["exhaustive"] == e["union"] == e["on_curves"] and e["undecided"] == 0
               for e in RES["enumeration"])


def test_no_curve_missed_between_grid_points():
    assert all(g["not_on_any_curve"] == 0 for g in json.loads((OUT / "gap_check.json").read_text()))


@pytest.mark.parametrize("sid", list(SEG))
def test_segment_ends(sid):
    """Stability really changes at the reported lambda, checked without the continuation code."""
    for side, sgn in (("lower_end", 1), ("upper_end", -1)):
        e = SEG[sid][side]
        if e["type"] == "edge of [0,1]":
            continue
        E = np.array([e["E"][r] for r in m.REGIONS])
        y = np.concatenate([E, m.i_star(E, m.params(e["lam"])["V"] @ E, m.params(e["lam"]))])
        h = 1e-5
        a = m.newton(y, e["lam"] + sgn * h)
        if e["type"] == "hopf":
            b = m.newton(y, e["lam"] - sgn * h)
            assert np.abs(a - y).max() < 1e-3 and np.abs(b - y).max() < 1e-3
            wa, wb = m.spectrum(a, e["lam"] + sgn * h), m.spectrum(b, e["lam"] - sgn * h)
            assert wa[0].real < 0 < wb[0].real and abs(wb[0].imag) > 10 and (wb.real > 0).sum() == 2
        else:  # fold: two equilibria on one side that merge like sqrt(distance), none nearby beyond
            assert e["zero_eigenvalue"] < 1e-6 and abs(e["transversality"]) > 0.1 and abs(e["quadratic"]) > 1
            lam = e["lam"] + sgn * 1e-4
            r = [z for z in m.multistart(lam) if np.abs(z - y).max() < 0.03]
            assert len(r) == 2 and sorted((m.spectrum(z, lam).real > 0).sum() for z in r) == [0, 1]
            assert not [z for z in m.multistart(e["lam"] - sgn * 1e-4) if np.abs(z - y).max() < 0.03]


def test_lyapunov_formula_against_planar_normal_form():
    """Guckenheimer-Holmes planar formula with quadratic and cubic terms; l1 = 2a/omega."""
    w = 3.0
    fxx, fxy, fyy, gxx, gxy, gyy, fxxx, gyyy = .7, -.4, .9, .3, .8, -.5, -1.1, .6

    def jac(z, lam):
        x, y = z
        return np.array([[fxx * x + fxy * y + fxxx * x * x / 2, -w + fxy * x + fyy * y],
                         [w + gxx * x + gxy * y, gxy * x + gyy * y + gyyy * y * y / 2]])
    a = (fxxx + gyyy) / 16 + (fxy * (fxx + fyy) - gxy * (gxx + gyy) - fxx * gxx + fyy * gyy) / (16 * w)
    l1, om = m.lyapunov1(np.zeros(2), 0, jac=jac)
    assert om == pytest.approx(w) and l1 == pytest.approx(2 * a / w, rel=1e-5)


@pytest.mark.parametrize("label", ["AMY", "ACC", "ACC+AMY+AI+mPFC"])
def test_hopf_is_subcritical_in_direct_integration(label):
    """Just inside the stable range a tiny kick decays while a moderate one leaves for good."""
    s = next(s for s in SEG.values() if s["core_label"] == label)
    lam = s["lower_end"]["lam"] + 0.002
    E = np.array([s["lower_end"]["E"][r] for r in m.REGIONS])
    y = m.newton(np.concatenate([E, m.i_star(E, m.params(lam)["V"] @ E, m.params(lam))]), lam)
    w, Q = np.linalg.eig(m.jac(y, lam))
    q = Q[:, np.argmax(w.real)].real
    amp = np.array([1e-4, 0.1])
    z, _ = m.flow(np.clip(y + amp[:, None] * q / np.abs(q).max(), 0, 1), lam, 12.0)
    assert w.real.max() < 0
    assert np.abs(z[0] - y).max() < 1e-4 and np.abs(z[1] - y).max() > 0.1


def test_perturbations_at_half_return():
    for e in RES["lambda_050"]["stable"]:
        t = e["perturbation_test"]
        assert all(v < 1e-4 for k, v in t.items() if "max_distance" in k) and t["euler_spectral_radius"] < 1


def test_oscillation_coexists_at_half():
    o = json.loads((OUT / "oscillation_S14.json").read_text())
    z, p = m.flow(np.array(o["state_lambda_050"]), 0.5, 3.0)
    assert p > 0.3
    on = [r["lam"] for r in o["sweep"] if r["oscillating"]]
    assert min(on) < 0.3 and max(on) > 0.68
