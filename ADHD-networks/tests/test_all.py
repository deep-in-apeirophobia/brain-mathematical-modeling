"""Tests with known answers. Run: python tests/test_all.py   (or pytest tests/). No real data is needed."""
import os
import sys
import tempfile
from dataclasses import replace
from pathlib import Path

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
sys.path.insert(0, str(Path(__file__).resolve().parent))

import numpy as np

import hemo
import model as M
import network as net
import nulls

R = net.regions()
P = M.Params(G=5.0, lam=0.8, kappa=4.0, A=2.5, w_sub=3.0, w_cb=1.0)


def drive(names_or_idx):
    s = np.zeros(net.N)
    s[names_or_idx] = 1.0
    return s


# ---- wiring -------------------------------------------------------------------------------------------------------
def test_regions_and_signs():
    s = net.structure()
    assert len(R["names"]) == 128 and (R["kind"] == "cortex").sum() == 100
    stri, pal, thal, ctx = (net.index(kind=k) for k in ("striatum", "pallidum", "thalamus", "cortex"))
    assert (s["ee_cs"][np.ix_(stri, ctx)] > 0).any()                 # cortex excites striatum
    exc = s["ee_ctx"] + s["ee_thal"] + s["ee_cs"] + s["ee_other"]
    assert not exc[np.ix_(ctx, stri)].any() and not exc[np.ix_(ctx, pal)].any()      # no striatum/pallidum -> cortex
    assert (s["inh"][np.ix_(pal, stri)] > 0).any() and (s["inh"][np.ix_(thal, pal)] > 0).any()
    assert np.isclose(s["inh"].sum(), s["inh"][np.ix_(pal, stri)].sum() + s["inh"][np.ix_(thal, pal)].sum())
    dmn = net.index(kind="cortex", net="Default")
    assert s["D"][dmn].sum() > 0 and s["D"][np.setdiff1d(np.arange(128), dmn)].sum() == 0
    for v in s.values():
        assert (v >= 0).all()


def test_cerebellum_is_crossed():
    s = net.structure()
    i = R["names"].index("Lcereb_SomMot")
    src = np.where(s["cb"][i] > 0)[0]
    assert set(R["hemi"][src]) == {"R"} and set(R["net"][src]) == {"SomMot"}


# ---- dynamics -----------------------------------------------------------------------------------------------------
def test_rest_is_a_fixed_point_and_stable():
    nw = M.Network(P)
    dE, dI = nw.deriv(nw.rest_E, nw.rest_I, 0)
    assert np.abs(dE).max() < 1e-9 and np.abs(dI).max() < 1e-9
    m, ok = nw.steady_map(np.zeros(net.N))
    assert ok and np.abs(m).max() < 1e-9
    x0, n, h = np.concatenate([nw.rest_E, nw.rest_I]), net.N, 1e-6
    f = lambda x: np.concatenate(nw.deriv(x[:n], x[n:], 0))
    J = np.column_stack([(f(x0 + h * np.eye(2 * n)[i]) - f(x0)) / h for i in range(2 * n)])
    assert np.linalg.eigvals(J).real.max() < 0


def test_direct_pathway_disinhibits_thalamus():
    """Cortex drives striatum, striatum silences pallidum, thalamus is released."""
    s = drive(net.index(kind="cortex", net="SomMot")[:6])
    lone = replace(P, G=0.0, w_cb=0.0, lam=0.0, kappa=0.0)           # only the loop through the deep structures
    m = M.Network(lone).steady_map(s)[0][0]
    put, pal, thal = (R["names"].index(x) for x in ("Lput", "Lpal", "Lthal"))
    assert m[put] > 0 and m[pal] < 0
    s_no = net.structure()
    cut = M.Network(lone)
    cut.Cinh = cut.Cinh * 0                                           # remove the two inhibitory projections
    cut.bE, cut.bI = cut._bias()
    assert m[thal] > cut.steady_map(s)[0][0][thal]


def test_gain_is_a_slope_and_shifts_the_resting_state():
    """Gain steepens the input-output curve around its midpoint: strongly driven regions respond more, and because
    the biases are not re-tuned the resting state moves too (regions below the midpoint become quieter)."""
    s = drive(net.index(kind="cortex", net="Cont")[:6])
    base = M.Network(P).steady_map(s)[0][0]
    same = M.Network(replace(P, g=1.0, g_str=1.0), ref=P).steady_map(s)[0][0]
    assert np.allclose(base, same, atol=1e-5)
    hi = M.Network(replace(P, g=1.2), ref=P)
    assert hi.steady_map(s)[0][0][s > 0].mean() > base[s > 0].mean()
    rest_hi = hi.fixed_point(np.zeros((1, net.N)))[0][0]
    ctx = net.index(kind="cortex")
    assert rest_hi[ctx].mean() < M.Network(P).rest_E[ctx].mean()
    stri = net.index(kind="striatum")
    d = M.Network(replace(P, g_str=1.3), ref=P).steady_map(s)[0][0]
    assert not np.allclose(d[stri], base[stri], atol=1e-6)            # the striatal gain parameter does something


def test_default_network_suppression():
    s = drive(net.index(kind="cortex", net="DorsAttn")[:8])
    dmn = net.index(kind="cortex", net="Default")
    with_k = M.Network(replace(P, kappa=20.0)).steady_map(s)[0][0][dmn].mean()
    without = M.Network(P, ablate=("no_dmn_suppression",)).steady_map(s)[0][0][dmn].mean()
    assert with_k < without and with_k < 0


def test_ablations_remove_what_they_say():
    a = M.Network(P, ablate=("excitatory_only",))
    assert not a.lam.any() and not a.D.any()
    b = M.Network(P, ablate=("no_subcortex",))
    assert not b.Cinh.any() and not b.Cexc[100:].any() and not b.Cexc[:, 100:].any()


# ---- haemodynamics and regression ---------------------------------------------------------------------------------
def test_balloon_response_shape():
    z = np.zeros((400, 1))
    z[10:20] = 1.0                                                    # one second of activity
    y = hemo.balloon(z, dt=0.1)[:, 0]
    t_peak = (np.argmax(y) - 10) * 0.1
    assert 2.5 < t_peak < 7.0, t_peak
    assert y.min() < 0 and abs(y[-1]) < 0.05 * y.max()                # undershoot, then back to baseline
    assert np.allclose(hemo.balloon(np.zeros((50, 3))), 0)


def test_glm_recovers_known_betas():
    rng = np.random.default_rng(0)
    on = np.arange(10, 280, 24.0)
    X, names = hemo.design({"a": (on, np.full(len(on), 6.0)), "b": (on + 12, np.full(len(on), 3.0))}, 150, 2.0)
    true = np.array([[1.5, -0.5], [0.3, 2.0]])
    y = X[:, :2] @ true + 5 + 0.01 * rng.standard_normal((150, 2))
    b = hemo.glm(y, X)
    assert np.allclose(b[:2], true, atol=0.02)


def test_full_pipeline_agrees_with_steady_state():
    s = np.zeros(net.N)
    s[net.index(kind="cortex", net="Vis")[:5]] = [1, .8, .6, .5, .4]
    s[net.index(kind="cortex", net="DorsAttn")[:3]] = [.7, .6, .5]
    nw = M.Network(P)
    on = np.arange(8, 200, 20.0)
    full = hemo.simulate_task_map(nw, s, on, np.full(len(on), 8.0), 110, 2.0)
    steady = nw.steady_map(s)[0][0]
    assert nulls.pearson(full, steady) > 0.97


# ---- spatial null -------------------------------------------------------------------------------------------------
def _smooth(rng, c, length=40.0):
    d = np.linalg.norm(c[:, None] - c[None], axis=2)
    return np.exp(-d / length) @ rng.standard_normal(len(c))


def test_surrogates_keep_autocorrelation():
    c = R["centroid"]
    x = _smooth(np.random.default_rng(1), c)
    V, lam, w = nulls.moran_basis(c)
    sur = nulls.surrogates(x, c, 50, 0)
    assert np.allclose(sur.mean(1), x.mean()) and np.allclose(sur.var(1), x.var())
    assert np.allclose([nulls.morans_i(s, w) for s in sur], nulls.morans_i(x, w), atol=1e-8)
    assert np.abs([nulls.pearson(s, x) for s in sur]).max() < 0.999


def test_null_controls_false_positives_on_smooth_maps():
    """Two unrelated smooth maps: the spatial null should reject about 5% of the time; the textbook test far more."""
    from scipy import stats
    c, rng = R["centroid"], np.random.default_rng(2)
    hits, naive = 0, 0
    for k in range(120):
        a, b = _smooth(rng, c), _smooth(rng, c)
        r, p, _ = nulls.spatial_p(a, b, c, n=199, seed=k)
        hits += p < 0.05
        naive += stats.pearsonr(a, b)[1] < 0.05 and r > 0
    assert hits / 120 < 0.12, hits
    assert naive > hits


# ---- the whole scoring pipeline on a known answer -------------------------------------------------------------------
def test_pipeline_on_synthetic_participants():
    import synthetic
    path = synthetic.make(str(Path(tempfile.mkdtemp()) / "syn.npz"), n=60, noise=0.05)
    os.environ["ADHDNET_BETAS"] = path
    import cnp
    cnp.betas.cache_clear()
    import predict
    out, preds, g = predict.run_split(0, quick=True, with_ablations=False, workers=1, full_stats=False)
    for t in g:                                                      # no participant on both sides
        ids, _ = cnp.maps(t)
        assert len(set(g[t]["test_ids"]) & cnp.split(np.unique(ids), 0)) == 0
        m = predict.score_mask(g[t]["test"], g[t]["seed"])
        assert not (m & (g[t]["seed"] > 0)).any() and not m[net.NS:].any()      # driven regions are never scored
    assert out["mean_r"]["simulator"] > 0.5, out["mean_r"]           # the generating model is recognised
    assert out["mean_r"]["simulator"] > out["mean_r"]["distance"]
    assert out["mean_r"]["ceiling"] > 0.8
    del os.environ["ADHDNET_BETAS"]
    cnp.betas.cache_clear()


def test_welch_skips_sparse_parcels_before_variance():
    import warnings
    import cnp
    a = np.array([[1., 1., np.nan], [2., np.nan, np.nan], [3., np.nan, np.nan]])
    b = np.array([[2., 4., 1.], [3., 5., 2.], [4., 6., 3.]])
    with warnings.catch_warnings():
        warnings.simplefilter("error", RuntimeWarning)
        t = cnp.welch(a, b, min_n=2)
        assert np.isclose(t[0], -np.sqrt(1.5)) and np.isnan(t[1:]).all()
        assert np.isnan(cnp.welch(a, b)).all()


def test_adhd_held_out_picks_the_planted_change():
    """If the measured difference equals the model's map for one step, that step is chosen and scores 1."""
    import adhd
    rng = np.random.default_rng(0)
    tasks = ["a", "b", "c", "d"]
    shape = {t: rng.standard_normal(net.N) for t in tasks}
    other = {t: rng.standard_normal(net.N) for t in tasks}
    diffs = {"p": [{t: k * shape[t] for t in tasks} for k in adhd.STEPS],
             "q": [{t: k * other[t] for t in tasks} for k in adhd.STEPS]}
    measured = {t: 0.2 * shape[t] + 0.01 * rng.standard_normal(net.N) for t in tasks}
    res = adhd.held_out(diffs, measured)
    for t in tasks:
        assert res["p"][t][0] > 0 and res["p"][t][2] > 0.99
        assert abs(res["q"][t][2]) < 0.4
    flipped = adhd.held_out(diffs, {t: -v for t, v in measured.items()})
    assert all(flipped["p"][t][0] < 0 for t in tasks)


if __name__ == "__main__":
    import time
    fails = 0
    for name, fn in list(globals().items()):
        if name.startswith("test_") and callable(fn):
            t = time.time()
            try:
                fn()
                print(f"ok    {name}  ({time.time() - t:.1f} s)")
            except Exception as e:                                   # noqa: BLE001
                fails += 1
                print(f"FAIL  {name}: {type(e).__name__}: {e}")
    sys.exit(1 if fails else 0)
