"""Fast checks of thalamus.py on synthetic numbers only (no cohort data is read)."""

import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import thalamus as th  # noqa: E402


def test_gaussian_occupancy_closed_form_and_simulation():
    c = th.C_THR
    assert abs(th.gauss_occupancy(0.0) - 2 * stats.norm.sf(c) ** 2) < 1e-9
    assert th.gauss_occupancy(-0.8) > th.gauss_occupancy(0.0) > th.gauss_occupancy(0.8)
    rng = np.random.default_rng(0)
    for rho in (0.0, -0.5, 0.6):
        z = rng.multivariate_normal([0, 0], [[1, rho], [rho, 1]], 400000)
        up, dn = th.opposition(z[:, 0], z[:, 1])
        assert abs((up | dn).mean() - th.gauss_occupancy(rho)) < 3e-3


def test_surrogates_keep_correlation_and_spectra():
    rng = np.random.default_rng(1)
    for n in (120, 133):                                   # even and odd length
        T = np.convolve(rng.standard_normal(n + 4), np.ones(5) / 5, "valid")
        S = -0.5 * T + 0.3 * rng.standard_normal(n)
        T, S = th.zscore(T), th.zscore(S)
        Ts, Ss = th.phase_surrogates(T, S, 50, rng)
        r = np.corrcoef(T, S)[0, 1]
        rs = np.array([np.corrcoef(a, b)[0, 1] for a, b in zip(Ts, Ss)])
        assert np.allclose(rs, r, atol=1e-10)
        assert np.allclose(Ts.std(1), 1, atol=1e-10) and np.allclose(Ss.mean(1), 0, atol=1e-10)
        assert np.allclose(np.abs(np.fft.rfft(Ts, axis=1)), np.abs(np.fft.rfft(T)), atol=1e-8)
        assert not np.allclose(Ts[0], T)


def test_centring_does_what_it_says():
    rng = np.random.default_rng(2)
    g = rng.standard_normal((200, 1))
    x = rng.standard_normal((200, 12)) + 2 * g             # strong shared signal
    thal, smn = np.array([10, 11]), np.array([0, 1, 2])
    T, S = th.contrast_signals(x, thal, smn, "raw")
    z = th.zscore(x)
    assert np.allclose(T, th.zscore(z[:, thal].mean(1))) and np.allclose(S, th.zscore(z[:, smn].mean(1)))
    assert abs(T.mean()) < 1e-12 and abs(T.std() - 1) < 1e-12
    Tc, Sc = th.contrast_signals(x, thal, smn, "centred")
    zc = z - z.mean(1, keepdims=True)
    assert np.allclose(zc.mean(1), 0)
    assert np.allclose(Tc, th.zscore(zc[:, thal].mean(1)))
    # the shared signal makes raw T and S correlate positively; centring removes that and pushes it negative
    assert np.corrcoef(T, S)[0, 1] > 0.5 > 0 > np.corrcoef(Tc, Sc)[0, 1]
    blocks = np.array(["A"] * 3 + ["B"] * 4 + ["C"] * 3 + ["D"] * 2)
    Tn, Sn = th.contrast_signals(x, thal, smn, "netcentred", blocks)
    y = np.column_stack([z[:, blocks == b].mean(1) for b in "ABCD"])
    y -= y.mean(1, keepdims=True)
    assert np.allclose(Tn, th.zscore(y[:, 3])) and np.allclose(Sn, th.zscore(y[:, 0]))


def test_dwell_respects_run_boundaries():
    ind = np.array([1, 1, 0, 1, 1, 1], bool)
    assert th.dwell(ind, np.array([1, 0, 0, 0, 0, 0], bool)) == 5 / 2
    assert th.dwell(ind, np.array([1, 0, 0, 0, 1, 0], bool)) == 5 / 3      # a gap splits the last episode
    assert np.isnan(th.dwell(np.zeros(6, bool), np.array([1, 0, 0, 0, 0, 0], bool)))
    both = th.dwell(np.stack([ind, ~ind]), np.array([1, 0, 0, 0, 0, 0], bool))
    assert np.allclose(both, [2.5, 1.0])


def test_run_on_a_synthetic_cohort(tmp_path):
    rng = np.random.default_rng(3)
    n, frames = 24, 100
    series, fr = [], []
    for i in range(n):
        keep = np.sort(rng.choice(frames, 80, replace=False))
        series.append(th.zscore(rng.standard_normal((80, 9))))
        fr.append(keep)
    sub = pd.DataFrame(dict(age=rng.integers(20, 60, n), sex=rng.choice(["M", "F"], n), fd=rng.random(n),
                            frames=80 + rng.integers(0, 5, n), group=["Patient", "Control"] * (n // 2)))
    co = dict(name="synthetic", sub=sub, series=series, frames=fr, patient=(sub["group"] == "Patient").to_numpy())
    res = th.run(co, [7, 8], [0, 1, 2], "synthetic", strata=np.repeat(["a", "b"], n // 2), n_surr=40, n_perm=30,
                 out_dir=tmp_path, figures=False)
    assert (tmp_path / "results" / "synthetic.json").exists()
    raw = res["versions"]["raw"]
    assert set(res["versions"]) == {"raw", "centred"}
    occ = raw["measures"]["occ"]["group"]
    assert abs(occ["mean_control"] - th.gauss_occupancy(0)) < 0.05          # independent noise: near the closed form
    assert abs(raw["excess_vs_zero"]["occ_excess_surr"]["all"]["mean"]) < 0.03
    assert set(raw["measures"]["occ"]["within_stratum"]) == {"a", "b"}
    assert "group_stratum_covariate" in raw["measures"]["occ"]
    text = (tmp_path / "results" / "synthetic.json").read_text()
    assert "NaN" not in text
