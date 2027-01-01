"""./run revised_branches/test_branches.py [name ...]   Plain asserts; no argument runs everything."""
import sys
import time

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import root

from model import Clamped, circuit, core, excess, field, jac17, jac_state, label, newton, par, surface_margin
from run_branches import FINE, load, segment


def states(n, seed=0):
    return np.random.default_rng(seed).uniform(.02, .48, (n, 17))


def test_parameters():
    for lam in (0., .17, .5, .83, 1.):
        p, q = circuit.params(lam), par(lam)
        for k in q:
            assert abs(p[k]-q[k]).max() < 1e-14, k
        assert (p['tau_E'], p['tau_I'], p['a_E'], p['a_I'], p['th_E'], p['th_I'], p['c_IE'], p['c_II']) == (
            .010, .020, 1.3, 2., 4., 3.7, 8., 3.)


def test_field_one_step():
    """One kernel step with noise off is x + dt f(x) to rounding, on both sides of the max and in the dead zone."""
    X = states(12)
    X[:3, :2] = .01, .03
    assert len({bool(x[1] > x[0]) for x in X[3:]}) == 2
    for lam in (0., .5, 1.):
        for g, tau in ((0., 5.), (2., 5.), (4.5, 2.5)):
            p = circuit.params(lam, gain=g, tau=tau)
            _, y = circuit.simulate(p, [], .00025, n=12, seed=None, init=X, interval=.00025)
            for x, z in zip(X, y):
                assert abs(z-np.clip(x+.00025*field(x, lam, g, tau), 0, None)).max() < 1e-14


def test_field_trajectories():
    """Kernel trajectories converge to an adaptive solution of our field at first order in dt."""
    for seed, lam, g in ((1, 1., 2.), (2, .5, 1.), (3, 1., 3.2), (4, .8, 0.)):
        x = states(1, seed)[0]
        ref = solve_ivp(lambda t, v: field(v, lam, g, 5.), (0, .1), x, method='LSODA', rtol=1e-10, atol=1e-12).y[:, -1]
        e = [abs(circuit.simulate(circuit.params(lam, gain=g), [], .1, seed=None, dt=dt, init=x)[1][0]-ref).max()
             for dt in (.00025, .000125, .0000625)]
        print('   max error at t = .1 s for dt = .25, .125, .0625 ms:', ['%.1e' % v for v in e])
        assert e[2] < 5e-3 and 1.6 < e[1]/e[2] < 2.5, (seed, e)


def test_jacobians():
    h = 1e-6

    def num(x, lam, g):
        return np.stack([(field(x+d, lam, g, 5.)-field(x-d, lam, g, 5.))/(2*h) for d in np.eye(17)*h], 1)
    for x in states(8, 5):
        assert abs(num(x, .7, 2.3)-jac_state(x, .7, 2.3, 5.)).max() < 1e-4
    for d in load('cache_gain')['segments'][::9]:
        m = d['mid']
        x = np.r_[m['y'], m['a']]
        assert abs(num(x, d['lam'], m['g'])-jac17(x[:16], d['lam'], m['s'], 5.)).max() < 1e-4


def test_saved_branch_points():
    """Residual, critical eigenvalue, and an independent solver that knows nothing about s."""
    for c in ('cache_gain', 'cache_lam'):
        for d in load(c)['segments']:
            for e in d['ends']:
                y = np.array(e['y'])
                x = np.r_[y, excess(y)]
                assert abs(field(x, e['lam'], e['g'], 5.)).max() < 1e-9
                assert abs(y[0]-y[1]) > 1e-3
                w = np.linalg.eigvals(jac_state(x, e['lam'], e['g'], 5.))
                if e['kind'] == 'Hopf':
                    k = np.argmin(abs(w.real))
                    assert abs(w[k].real) < 1e-6 and abs(w[k].imag) > 1e-3 and (w.real > 1e-6).sum() == 0
                if e['kind'] == 'fold':
                    assert abs(w).min() < 1e-4
    for d in load('cache_gain')['segments']:
        if d['lam'] in FINE:
            e = max(d['ends'], key=lambda e: e['g'])
            x = np.r_[e['y'], e['a']]
            s = root(field, x+1e-5, args=(e['lam'], e['g'], 5.), tol=1e-12).x
            assert abs(s-x).max() < 1e-7


def test_continuation_matches_direct_solve():
    """Same set of stable patterns from continuation in s and from Newton on the closed equations."""
    S, X = load('cache_gain')['segments'], load('cache_exist')
    for lam, g in {(q['lam'], q['g']) for q in X}:
        a = sorted(r['core'] for q in X if (q['lam'], q['g']) == (lam, g)
                   for r in q['roots'] if r['leading'] < 0 and r['label'] != 'neither')
        b = sorted(d['core0'] for d in S if d['lam'] == lam and d['g_min'] < g < d['g_max'])
        assert a == b, (lam, g, a, b)


def test_lambda_and_gain_sweeps_agree():
    """A Hopf point found by moving lambda at g = 2 is found again by moving g at that lambda."""
    for d in load('cache_lam')['segments']:
        e = min(d['ends'], key=lambda e: e['lam'])
        s = e['s']-.03  # weaker brake, same branch, inside the stable range
        y = newton(np.array(e['y']), e['lam'], s)
        _, ends = segment(Clamped(e['lam']), np.r_[y, s], 0., 3.)
        h = max(ends, key=lambda e: e['g'])
        assert h['kind'] == 'Hopf' and abs(h['g']-2) < 1e-5, (d['core'], h['g'])


def test_relaxation():
    """Last stable state of each type: the perturbed ODE returns 2% below the limit in g, leaves 2% above it."""
    for lam in FINE:
        for t in ('joint', 'ACC-only', 'AMY-only'):
            d = max((d for d in load('cache_gain')['segments'] if d['lam'] == lam and t in d['labels']),
                    key=lambda d: d['g_max'])
            e = max(d['ends'], key=lambda e: e['g'])
            for f in (.98, 1.02):
                g = f*e['g']
                x = root(field, np.r_[e['y'], e['a']], args=(lam, g, 5.), tol=1e-12).x
                assert abs(field(x, lam, g, 5.)).max() < 1e-9 and label(x) == t
                assert (np.linalg.eigvals(jac_state(x, lam, g, 5.)).real.max() < 0) == (f < 1)
                v = x*(1+1e-3*np.random.default_rng(1).standard_normal(17))
                z = solve_ivp(lambda t, v: field(v, lam, g, 5.), (0, 60), v, method='LSODA', rtol=1e-9, atol=1e-11,
                              jac=lambda t, v: jac_state(v, lam, g, 5.)).y[:, -1]
                dist = abs(z-x).max()
                print('   lam %.1f %-8s g %.4f distance after 60 s %.1e -> %s' % (lam, t, g, dist, core(z)))
                assert (dist < 1e-4) if f < 1 else (dist > .05), (lam, t, f, dist)


def test_no_equilibrium_on_switching_surface():
    m = [surface_margin(l) for l in np.linspace(.4, 1, 13)]  # below about .37 the bound is inconclusive
    print('   smallest input gap for lambda in [.4, 1]: %.4f' % min(m))
    assert min(m) > 0, m


def test_headline():
    S = load('cache_gain')['segments']
    top = {lam: max(d['g_max'] for d in S if d['lam'] == lam) for lam in FINE}
    assert abs(top[1.]-3.27964) < 1e-4 and abs(top[.5]-1.24094) < 1e-4, top
    assert abs(max(d['g_max'] for d in S if d['lam'] == 1. and 'joint' in d['labels'])-2.19557) < 1e-4


if __name__ == '__main__':
    names = sys.argv[1:] or [n for n in globals() if n.startswith('test_')]
    for n in names:
        t = time.time()
        globals()[n]()
        print('ok', n, '%.1f s' % (time.time()-t), flush=True)
