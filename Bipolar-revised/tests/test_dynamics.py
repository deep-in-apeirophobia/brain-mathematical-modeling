import numpy as np
import pytest

from dynamics import process, recovery, spells, stationary
from observation import sensor, marginals, losses, predict, BOUNDS
from forecasts import pairs, baselines, LEVELS
from alerts import alarm_counts, tags
from longitudinal import spells as episodes, kaplan_meier


def data():
    rng = np.random.default_rng(16)
    y = rng.integers(0, BOUNDS+1, size=(5,42,2)).astype(float)
    y[0, 3:6] = np.nan
    y[1, 21, 0] = np.nan
    return y


def test_recovery_conditional_mean():
    a, d = recovery(.9)
    np.testing.assert_allclose(a@d-.5, .9*(d-.5), atol=1e-14)
    np.testing.assert_allclose(stationary(a), np.array([1,6,15,20,15,6,1])/64)


def test_duration_tail_and_memoryless():
    a, _ = spells(6, .6)
    assert a[0,14] > a[1,14] > a[13,14]
    assert a[13,13] == pytest.approx(1-a[13,14])
    b, _ = spells(6, 1)
    np.testing.assert_allclose(b[:14,14], 1-np.exp(-1/12))


@pytest.mark.parametrize('cfg', [('recovery', .72), ('spells', 6, .6), ('phase',), ('hybrid', .97)])
def test_invariant_observation_margins_and_transition(cfg):
    model = process(*cfg, direct=True)
    np.testing.assert_allclose(model.advance(model.pi), model.pi, atol=1e-12)
    np.testing.assert_allclose(model.compress(model.pi[None])[0], model.mass)
    margins = marginals(data()[:, :28])
    obs = sensor(model, margins, .8, .15)
    for table, prob in zip(obs.tables, margins):
        np.testing.assert_allclose(table.sum(-1), 1., atol=1e-12)
        assert np.all(table > 0)  # includes the far tail
        implied = np.einsum('ijk,j->ik', table.mean(2), model.mass)
        np.testing.assert_allclose(implied, prob, atol=1e-5)
    assert np.isfinite(losses(model, obs, data())).all()


def test_filter_matches_dense_enumeration():
    y = data()[:, :8]
    model = process('recovery', .72, direct=True)
    obs = sensor(model, marginals(y), .65, .15)
    transition = np.kron(model.d, model.m)
    dense = np.broadcast_to(model.pi.ravel(), (len(y), model.pi.size))
    forecasts = predict(model, obs, y, levels=LEVELS)
    for t in range(y.shape[1]):
        dense = dense * obs.likelihood(y[:, t])
        dense /= dense.sum(1, keepdims=True)
        for h in (1, 3):
            if t+h < y.shape[1]:
                ahead = dense @ np.linalg.matrix_power(transition, h)
                likelihood = (ahead*obs.likelihood(y[:, t+h])).sum(1)
                np.testing.assert_allclose(forecasts[h][:, t, -1], -np.log(likelihood), atol=1e-12)
        dense = dense @ transition
    assert np.allclose(obs.likelihood(np.full((5, 2), np.nan)), 1.)


def test_no_lookahead_in_forecasts_or_controls():
    y = data()
    model = process('spells', 6, .6, direct=True)
    obs = sensor(model, marginals(y[:, :28]), .6)
    changed = y.copy()
    changed[:, 28:] = 0
    for h in (1, 3):
        assert np.flatnonzero(pairs(y, h).any(0))[0] == 27
        a, b = [predict(model, obs, x, levels=LEVELS)[h] for x in (y, changed)]
        # Final column is a score evaluated against the future observation.
        np.testing.assert_allclose(a[:, :28, :-1], b[:, :28, :-1])
        originals = baselines(y, h)
        for name, value in baselines(changed, h).items():
            np.testing.assert_allclose(originals[name][:, 27], value[:, 27])


def test_alarm_negatives_gaps_and_mixed():
    y = np.array([[[13,10],[14,10],[40,4],[12,3]]])
    assert tags(y, [14,10])[0,:,2].tolist() == [False, True, False, False]
    a = alarm_counts(np.ones(5), np.array([1,0,1,1,0], bool),
                     np.array([1,1,0,1,1],bool), np.array([1,1,1,0,1],bool), .2)
    assert [a['tp'],a['fp'],a['unverified']] == [1,2,1]
    assert a['precision_bounds'] == [.25,.5]


def test_episode_boundaries_and_confirmation():
    # Initial high is left-censored. A single quiet week is bridged.
    y = np.array([1,0,0,1,0,1,0,0,1,1,1,1],bool)
    runs, left, late = episodes(y, 2)
    assert left and not late
    assert runs == [(3, True), (2, False)]
    assert episodes(np.array([0,0,1],bool), 2) == ([],False,1)
    assert episodes(np.zeros(12,bool), 8) == ([],False,0)
    assert episodes(np.ones(12,bool), 8) == ([],True,0)


def test_km_ties_and_unreached():
    q, s = kaplan_meier([(1,True),(1,False),(2,True),(3,False)])
    np.testing.assert_allclose(s,[1,.75,.375,.375])
    assert q == [1,2,None]


def test_ordinal_control_and_independence():
    from controls import ordinal_kernel, ordinal
    p = np.array([[.15,.55,.3],[.03,.01,.96]])
    m = ordinal_kernel(p, .6)
    np.testing.assert_allclose(m.sum(2), 1)
    np.testing.assert_allclose(np.einsum('ij,ijk->ik', p,m), p, atol=.0002)
    y = data()
    fit, params = ordinal(y, 28, LEVELS)
    changed = y.copy()
    changed[:, 28:] = 0
    new, params2 = ordinal(changed, 28, LEVELS)
    assert params == params2
    for h in (1,3):
        np.testing.assert_allclose(fit[h][:, 27, :-1], new[h][:, 27, :-1])
        np.testing.assert_allclose(fit[h][:, 27, 4], fit[h][:,27,2]*fit[h][:,27,3])


def test_historical_and_logistic_controls_fit_only_training():
    from controls import logistic_risk
    y = data()
    a = logistic_risk(y, 28, LEVELS[0])
    y[:, 28:] = 0
    b = logistic_risk(y, 28, LEVELS[0])
    np.testing.assert_allclose(a[:,0], b[:,0])


def test_auc_ties_and_degenerate():
    from alerts import auc
    assert auc([.1, .4, .4, .9], [0, 0, 1, 1]) == pytest.approx(.875)
    assert auc([.2, .2], [0, 1]) == pytest.approx(.5)
    assert auc([.2, .3], [1, 1]) is None


def test_calibration_fit_scores_every_family_on_the_same_people():
    from calibration import fit, CONTRASTS, truths
    chosen, loss = fit(data())
    assert set(loss) == {'recovery', 'direct', 'phase', 'marginal', 'matched'}
    assert len({len(v) for v in loss.values()}) == 1
    assert all(np.isfinite(v).all() for v in loss.values())
    # Same tuning as the circuit model, so it must come from the direct grid.
    assert chosen['recovery'] in [(rho, signal) for rho in (.4, .72, .9, .97) for signal in (.15, .4, .65, .8)]
    assert all(a in loss and b in loss for a, b in CONTRASTS.values())
    specs = truths({'phase': {'process': {'family': 'phase'}, 'signal': .15, 'shared': 0.},
                    'recovery': 1, 'matched': 2})
    assert [specs[k]['signal'] for k in ('cycle_0.15', 'cycle_0.4', 'cycle_0.65')] == [.15, .4, .65]
