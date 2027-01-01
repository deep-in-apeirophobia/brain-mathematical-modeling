"""Stages. Each writes cache_<stage>.json; `summarize.py` turns them into results.json and the CSV.
  slices    stable roots of the clamped-brake system on a (lambda, s) grid: the seeds
  gain      those roots followed in s at fixed lambda, hence in g; stability ends refined (needs slices)
  lam       stable equilibria at g = 2 followed in lambda                              (needs gain)
  euler     the same g limits for the fixed-step Euler map that circuit.simulate iterates  (needs gain)
  exist     direct solve of the revised equilibrium equations at given g               (needs gain)
  limit     largest g at which each type exists at all                                 (needs exist)
  surface   equilibria with E_ACC = E_AMY
  tau       the six stable states at lambda = 1, g = 2 for tau = 2.5, 5, 10
  fate      relaxation near each Hopf point and a g sweep from every stable state      (needs gain)
  cycle     long runs just beyond the unusual Hopf points                              (needs gain)
  random    random starts, a probe for attractors that are not equilibria
  ramp      the original circuit's 5.8 Hz oscillation followed in g
Usage: WORKERS=4 ./run revised_branches/run_branches.py STAGE"""
import csv
import json
import multiprocessing as mp
import os
import sys
import time

import numpy as np

from model import (Clamped, Closed, F, Fs, HERE, bisect, correct, core, excess, field, gain, istar, jac17, label,
                   lyapunov1, multistart, newton, on_curve, par, spectrum, trace, J)

WORKERS, SMAX, TAUS = int(os.environ.get('WORKERS', 4)), 3., (2.5, 5., 10.)
FINE = (.5, 1.)
LAMS = [round(x, 3) for x in np.linspace(0, 1, 21)]


def count(c, x, tau=5.):
    return int((spectrum(*c.point(x), tau).real > 0).sum())


def describe(c, x, tau=5.):
    """Everything needed to check one equilibrium."""
    y, lam, s = c.point(x)
    w, clamped = spectrum(y, lam, s, tau), np.linalg.eigvals(J(y, lam, s))
    g = gain(y, s)
    return dict(lam=float(lam), g=float(g), s=float(s), tau=tau, E_ACC=float(y[0]), E_AMY=float(y[1]),
                a=excess(y), label=label(y), core=core(y),
                residual=float(abs(field(np.r_[y, excess(y)], lam, g, tau)).max()),
                leading=float(w[0].real), leading_imag=float(abs(w[0].imag)),
                clamped_leading=float(clamped.real.max()), y=[float(v) for v in y])


def boundary(c, x0, x1, tau=5.):
    """Refine a loss of stability between neighbouring points and name it."""
    x = bisect(c, x0, x1, lambda z: count(c, z, tau) > 0)
    y, lam, s = c.point(x)
    w = spectrum(y, lam, s, tau)
    k = np.argmin(abs(w.real))
    d = describe(c, x, tau)
    hopf = abs(w[k].imag) > 1e-3 and abs(w[k].real) < 1e-4
    d['kind'] = 'Hopf' if hopf else 'fold' if abs(w[k].real) < 1e-3 else 'kink'
    if hopf:
        d['critical_re'] = float(w[k].real)
        d['period_s'] = float(2*np.pi/abs(w[k].imag))
        q = np.linalg.eigvals(J(y, lam, s))
        j = np.argmin(abs(q-w[k]))
        # the same pair with the brake clamped: near zero too means the slow loop did not create it
        d['clamped_pair'] = [float(q[j].real), float(abs(q[j].imag))]
        d['l1'], d['l1_check'] = [lyapunov1(np.r_[y, excess(y)], lam, d['g'], tau, h) for h in (1e-3, 4e-4)]
    return d


def segment(c, x, lo, hi, ds=.01, tau=5.):
    """Stable piece of the curve through stable x, with its two ends."""
    parts, ends = [], []
    for direction in (-1, 1):
        pts, why = trace(c, x, direction, lo, hi, ds, stop=lambda z: count(c, z, tau) > 0
                         or (isinstance(c, Closed) and z[c.piece] < z[1-c.piece]))
        if why == 'stop' and count(c, pts[-1], tau) > 0:
            ends.append(boundary(c, pts[-2], pts[-1], tau))
        elif why == 'stop':
            z = bisect(c, pts[-2], pts[-1], lambda q: q[c.piece] < q[1-c.piece])
            ends.append(dict(describe(c, z, tau), kind='switch'))
        elif why == 'range':
            z = bisect(c, pts[-2], pts[-1], lambda q: lo <= q[-1] <= hi) if len(pts) > 1 else pts[-1]
            ends.append(dict(describe(c, z, tau), kind='range'))
        else:
            ends.append(dict(describe(c, pts[-1], tau), kind=why))
        parts.append(pts[:-1] if why in ('stop', 'range') and len(pts) > 1 else pts)
    return np.vstack([parts[0][::-1], parts[1][1:]]), ends


def slice_job(job):
    lam, s = job
    R = multistart(lam, s, 1500 if lam in FINE else 0)
    return job, len(R), [y for y in R if excess(y) > 0 and np.linalg.eigvals(J(y, lam, s)).real.max() < 0]


def gain_job(job):
    lam, seeds, full = job
    c, segs, curves = Clamped(lam), [], []
    for s, y in seeds:
        x = np.r_[y, s]
        if max(y[:2]) <= .15 or any(on_curve(p, x, 3e-4) for p, _ in segs if len(p) > 1):
            continue
        segs.append(segment(c, x, 0., SMAX))
    out = []
    for p, ends in segs:
        g = np.array([gain(q[:-1], q[-1]) for q in p])
        mid = p[len(p)//2]
        top = max(ends, key=lambda e: e['g'])
        d = dict(lam=lam, core0=core(p[np.argmin(g)][:-1]), labels=sorted({label(q) for q in p}),
                 g_min=min(e['g'] for e in ends), g_max=top['g'], ends=ends, n=len(p),
                 mid=describe(c, mid),
                 gap_min=float(min(abs(q[0]-q[1]) for q in p)),
                 switch_crossings=int((np.diff(np.sign(p[:, 0]-p[:, 1])) != 0).sum()),
                 path=[[float(a), float(q[-1]), float(q[0]), float(q[1])] for a, q in zip(g, p)][::max(1, len(p)//60)])
        d['tau_gmax'] = {}
        for tau in TAUS if full else ():
            # the equilibrium curve does not depend on tau, only the loss of stability along it
            if top['kind'] == 'Hopf':
                _, e = segment(c, mid, 0., SMAX, tau=tau)
                e = max(e, key=lambda q: q['g'])
                d['tau_gmax'][str(tau)] = {k: e.get(k) for k in ('g', 'kind', 'period_s', 'l1', 'leading')}
        if full:
            # past the end of the stable piece: how far does the (now unstable) equilibrium exist in g?
            # A fold in g is where g(s) turns along the curve, i.e. a zero of the full determinant.
            i = int(np.argmax(g))
            way = np.sign(p[i]-p[i-1] if i else p[i]-p[i+1])[-1] if len(p) > 1 else 1
            pts, why = trace(c, p[i], way, 0., SMAX, .01, 2500, stop=lambda q: max(q[:2]) < .06)
            gs = np.array([gain(q[:-1], q[-1]) for q in pts])
            sign = np.array([np.sign(np.linalg.det(jac17(*c.point(q), 5.)/50)) for q in pts])
            sign_y = pts[:, 0] > pts[:, 1]
            j = np.flatnonzero(sign[1:] != sign[:-1])
            d['beyond'] = dict(why=why, n=len(pts), g_end=float(gs[-1]))
            if len(j):
                z = bisect(c, pts[j[0]], pts[j[0]+1],
                           lambda q: np.linalg.det(jac17(*c.point(q), 5.)/50) > 0)
                e = describe(c, z)
                w = spectrum(*c.point(z), 5.)
                e['zero_eig'] = float(w[np.argmin(abs(w))].real)
                d['beyond']['first_g_fold'] = e
            k = np.flatnonzero(sign_y[1:] != sign_y[:-1])
            d['beyond']['switch_points'] = []
            for q in k:
                z = bisect(c, pts[q], pts[q+1], lambda v: v[0] > v[1])
                y, l, s = c.point(z)
                d['beyond']['switch_points'].append(dict(describe(c, z),
                    leading_ACC_side=float(spectrum(y, l, s, 5., 0)[0].real),
                    leading_AMY_side=float(spectrum(y, l, s, 5., 1)[0].real)))
        out.append(d)
    return out


def stage_slices(pool):
    jobs = [(lam, round(s, 3)) for lam in LAMS for s in np.arange(0, 1.61, .1 if lam in FINE else .2)]
    found = pool.map(slice_job, jobs, chunksize=1)
    dump('cache_slices', [dict(lam=l, s=s, roots=n, stable=[y.tolist() for y in R]) for (l, s), n, R in found])


def stage_gain(pool):
    found, work = load('cache_slices'), []
    for lam in sorted(LAMS, key=lambda l: (l not in FINE, -l)):  # longest jobs first
        seeds = [(d['s'], np.array(y)) for d in found if d['lam'] == lam for y in d['stable']]
        work.append((lam, seeds, lam in FINE))
    segs = []
    for d in sum(pool.map(gain_job, work, chunksize=1), []):
        # two seeds can land on one curve when the interpolation test is too strict; keep one
        if not any(d['lam'] == q['lam'] and d['core0'] == q['core0'] and
                   np.allclose([d['g_min'], d['g_max']], [q['g_min'], q['g_max']], atol=1e-7) for q in segs):
            segs.append(d)
    segs.sort(key=lambda d: (d['lam'], d['labels'], d['g_max']))
    dump('cache_gain', dict(slices=[dict(lam=d['lam'], s=d['s'], roots=d['roots'], stable_high=sum(
        max(y[:2]) > .15 for y in d['stable'])) for d in found], segments=segs))
    for d in segs:
        if d['lam'] in FINE:
            e = max(d['ends'], key=lambda e: e['g'])
            print(d['lam'], d['core0'], d['labels'], 'g %.4f-%.4f' % (d['g_min'], d['g_max']), e['kind'],
                  e.get('period_s'), e.get('l1'), e.get('clamped_pair'), d['beyond'].get('first_g_fold', {}).get('g'),
                  len(d['beyond']['switch_points']), d['tau_gmax'])


def lam_job(job):
    y, lam, g = job
    piece = int(y[1] > y[0])
    p, ends = segment(Closed(g, piece), np.r_[y, lam], 0., 1.)
    return p, ends, piece


def stage_lam(pool, g=2.):
    todo = []
    for d in load('cache_gain')['segments']:
        if not d['g_min'] <= g <= d['g_max']:
            continue
        # polish the g = 2 equilibrium on this segment: bisect in g along it
        c, lo = Clamped(d['lam']), d['mid']
        x = np.r_[lo['y'], lo['s']]
        way = 1 if lo['g'] < g else -1
        pts, _ = trace(c, x, way, 0., SMAX, .01, stop=lambda q: (gain(q[:-1], q[-1])-g)*way > 0)
        x = bisect(c, pts[-2], pts[-1], lambda q: gain(q[:-1], q[-1]) > g)
        todo.append((x[:-1], d['lam'], g))
    done = []
    while todo:
        # a batch of seeds with distinct lambda/pattern; the rest are dropped if already covered
        batch, todo = todo[-8:], todo[:-8]
        for p, ends, piece in pool.map(lam_job, batch, chunksize=1):
            if not any(q[2] == piece and len(q[0]) > 1 and on_curve(q[0], p[len(p)//2], 3e-4) for q in done):
                done.append((p, ends, piece))
                for e in ends:
                    if e['kind'] == 'switch':
                        print('switch end', e['lam'], e['core'])
        todo = [t for t in todo if not any(len(p) > 1 and on_curve(p, np.r_[t[0], t[1]], 3e-4) for p, _, _ in done)]
    out = [dict(core=core(p[len(p)//2][:-1]), labels=sorted({label(q) for q in p}), piece=('ACC', 'AMY')[m],
                lam_min=min(e['lam'] for e in ends), lam_max=max(e['lam'] for e in ends), ends=ends,
                path=[[float(q[-1]), float(q[0]), float(q[1])] for q in p][::max(1, len(p)//60)]) for p, ends, m in done]
    out.sort(key=lambda d: (d['labels'], d['lam_min']))
    dump('cache_lam', dict(g=g, segments=out))
    for d in out:
        print(d['core'], d['labels'], d['piece'], 'lam %.5f-%.5f' % (d['lam_min'], d['lam_max']),
              [(e['kind'], e.get('period_s'), e.get('l1')) for e in d['ends']])


def integrate(x, lam, g, tau=5., T=40., dt=.001, tail=10., every=10):
    """Batched RK4. Returns final states and min/max of E over the tail and 10 ms samples of ACC/AMY/a."""
    g = np.broadcast_to(np.asarray(g, float), x.shape[:1])

    def f(x):
        a = x[:, 16]
        da = (np.maximum(0, x[:, :2].max(1)-.05)-a)/tau
        return np.column_stack([F(x[:, :16], lam, g*a), da])
    n, tr = round(T/dt), []
    lo, hi = np.full((len(x), 17), np.inf), np.full((len(x), 17), -np.inf)
    for k in range(n):
        a = f(x)
        b = f(x+dt/2*a)
        c = f(x+dt/2*b)
        x = x+dt/6*(a+2*b+2*c+f(x+dt*c))
        if k % every == every-1:
            tr.append(x[:, [0, 1, 16]])
        if k >= n-round(tail/dt):
            lo, hi = np.minimum(lo, x), np.maximum(hi, x)
    return x, lo, hi, np.array(tr)


def fate_job(job):
    lam, x, g, info, kw = job
    x, lo, hi, tr = integrate(np.array(x), lam, np.array(g), **kw)
    rows = []
    for i, q in enumerate(info):
        r = dict(q, lam=lam, g=float(g[i]), final=label(x[i]), final_core=core(x[i]),
                 swing=float((hi[i]-lo[i])[:8].max()), lo=lo[i][:2].tolist(), hi=hi[i][:2].tolist())
        if r['swing'] > 1e-3:
            z = tr[-1000:, i, :]
            j = int(np.argmax((hi[i]-lo[i])[:2]))
            v = z[:, j]-(lo[i][j]+hi[i][j])/2
            up = np.flatnonzero((v[1:] > 0) & (v[:-1] <= 0))
            r['period_s'] = float(np.diff(up).mean()*.01) if len(up) > 2 else None
        rows.append(r)
    return rows


def stage_fate(pool):
    segs, jobs = load('cache_gain')['segments'], []
    for lam in FINE:
        S = [d for d in segs if d['lam'] == lam]
        # (1) from every stable state at its lowest g with a = 0, constant g from 0 to 6
        X, G, I = [], [], []
        for d in S:
            e = min(d['ends'], key=lambda e: e['g'])
            for g in np.arange(0, 6.01, .5):
                X.append(np.r_[e['y'], 0.]), G.append(g), I.append(dict(test='sweep', start=d['core0']))
        # (2) relaxation from a perturbed equilibrium 1% inside and just outside each upper Hopf point
        for d in S:
            e = max(d['ends'], key=lambda e: e['g'])
            for f in (.97, .99, 1.01, 1.03):
                x = np.r_[e['y'], e['a']]
                x[:2] *= 1+1e-3
                X.append(x), G.append(f*e['g']), I.append(dict(test='hopf', start=d['core0'], factor=f, g_hopf=e['g']))
            m = d['mid']
            x = np.r_[m['y'], m['a']]*(1+.002*np.random.default_rng(3).standard_normal(17))
            X.append(x), G.append(m['g']), I.append(dict(test='relax', start=d['core0'], target=m['y'][:2]))
        for k in range(2):
            jobs.append((lam, X[k::2], G[k::2], I[k::2], {}))
    rows = sum(pool.map(fate_job, jobs, chunksize=1), [])
    dump('cache_fate', rows)
    for r in rows:
        if r['test'] != 'sweep':
            print({k: (round(v, 4) if isinstance(v, float) else v) for k, v in r.items()})
    for lam in FINE:
        for g in np.arange(0, 6.01, .5):
            z = [r for r in rows if r['test'] == 'sweep' and r['lam'] == lam and r['g'] == g]
            print(lam, g, {k: sum(r['final'] == k for r in z) for k in {r['final'] for r in z}})


def cycle_job(job):
    """Small oscillation near a Hopf point, at several distances dg, for a long time."""
    d, e, dgs, T = job
    x = np.r_[e['y'], e['a']]
    X = np.array([x]*len(dgs))
    X[:, int(x[1] > x[0])] += 1e-3
    y, lo, hi, tr = integrate(X, d['lam'], e['g']+np.array(dgs), T=T, dt=.002, tail=20., every=2)
    w, out = 200, []
    for i, dg in enumerate(dgs):
        z = tr[:len(tr)//w*w, i, int(x[1] > x[0])].reshape(-1, w)
        out.append(dict(lam=d['lam'], start=d['core0'], g_hopf=e['g'], period_s=e['period_s'], l1=e['l1'], dg=dg,
                        final=label(y[i]), final_core=core(y[i]), tail_swing=float((hi[i]-lo[i])[:2].max()),
                        swing_every_10pct=np.ptp(z, axis=1)[::max(1, len(z)//10)].round(5).tolist()))
    return out


def stage_cycle(pool):
    """Is the oscillation born at the Hopf point stable? Cases: l1 < 0 (fast) and the slow Hopf."""
    jobs = []
    for d in load('cache_gain')['segments']:
        if d['lam'] not in FINE:
            continue
        for e in d['ends']:
            if e['kind'] == 'Hopf' and e['l1'] < 0:
                jobs.append((d, e, [.0003, .0006, .001, .0015, .002, .003], 300.))
            elif e['kind'] == 'Hopf' and e['period_s'] > 1:
                jobs.append((d, e, [-.003, -.001, -.0003, .0003, .001, .003], 300.))
    rows = sum(pool.map(cycle_job, jobs, chunksize=1), [])
    dump('cache_cycle', rows)
    for r in rows:
        print({k: (round(v, 4) if isinstance(v, float) else v) for k, v in r.items()})


def ramp_job(lam):
    """The original circuit's 5.8 Hz joint oscillation (stability/README.md), followed upward in g."""
    E = np.array([.4584, .4323, .4121, .41108, .16382, .02415, .28957, .20942])  # its published mean state
    x, rows = np.r_[E, istar(E, E @ par(lam)['V'].T), 0.][None], []
    for g in np.arange(0, 3.01, .05):
        x, lo, hi, _ = integrate(x, lam, g, T=20. if g == 0 else 10., tail=2.)
        rows.append(dict(lam=lam, g=float(g), swing=float((hi-lo)[0, :8].max()), lo=lo[0, :2].tolist(),
                         final_core=core(x[0])))
        if rows[-1]['swing'] < 1e-2:
            break
    return rows


def stage_ramp(pool):
    rows = pool.map(ramp_job, [.35, .5, .6, .65], chunksize=1)
    dump('cache_ramp', rows)
    for r in rows:
        print(r[0], r[max(0, len(r)-2):])


def exist_job(job):
    """Direct solve of the revised equilibrium equations at given g, both sides of the max."""
    lam, g, m = job
    out = []
    for y in multistart(lam, None, 1500, closed=(g, m)):
        s = g*excess(y)
        out.append(dict(label=label(y), core=core(y), y=y.tolist(), piece=m, leading=float(spectrum(y, lam, s)[0].real),
                        residual=float(abs(F(y, lam, s)).max())))
    return dict(lam=lam, g=g, piece=m, roots=out)


def stage_exist(pool):
    G = {1.: (.75, 1.25, 1.75, 2., 2.5, 3., 3.5, 4., 5., 6.), .5: (.25, .5, 1., 1.5, 2., 3.)}
    rows = pool.map(exist_job, [(l, g, m) for l in G for g in G[l] for m in (0, 1)], chunksize=1)
    dump('cache_exist', rows)
    segs = load('cache_gain')['segments']
    for l in G:
        for g in G[l]:
            z = [r for q in rows if q['lam'] == l and q['g'] == g for r in q['roots']]
            lab = [r['label'] for r in z]
            st = sorted(r['core'] for r in z if r['leading'] < 0 and r['label'] != 'neither')
            want = sorted(d['core0'] for d in segs if d['lam'] == l and d['g_min'] < g < d['g_max'])
            print(l, g, {k: lab.count(k) for k in sorted(set(lab))}, 'stable', len(st), 'continuation', len(want),
                  '' if len(st) == len(want) else (st, want))


def limit_job(job):
    """Largest g at which any located equilibrium of one type exists (stable or not): the fold in g."""
    lam, lab, roots = job
    best = None
    for g0, y in roots:
        y = np.array(y)
        c, s = Clamped(lam), g0*excess(y)
        for way in (-1, 1):
            pts, why = trace(c, np.r_[y, s], way, 0., SMAX, .005, 3000, stop=lambda q: label(q) != lab)
            g = np.array([gain(q[:-1], q[-1]) if label(q) == lab else -1 for q in pts])
            i = int(g.argmax())
            if not best or g[i] > best['g']+1e-9:
                x, kind = pts[i], 'label edge or end'
                if 0 < i < len(pts)-1:
                    det = lambda q: np.linalg.det(jac17(*c.point(q), 5.)/50) > 0
                    for a, b in ((i-1, i), (i, i+1)):
                        if det(pts[a]) != det(pts[b]):
                            x, kind = bisect(c, pts[a], pts[b], det), 'fold'
                best = dict(describe(c, x), kind=kind)
    return dict(best, type=lab)


def stage_limit(pool):
    rows, jobs = load('cache_exist'), []
    for lam in FINE:
        for lab in ('joint', 'ACC-only', 'AMY-only'):
            z = [(q['g'], t['y']) for q in rows if q['lam'] == lam for t in q['roots'] if t['label'] == lab]
            top = max(g for g, _ in z)
            jobs.append((lam, lab, [v for v in z if v[0] == top][:12]))
    out = pool.map(limit_job, jobs, chunksize=1)
    dump('cache_limit', out)
    for d in out:
        print(d['lam'], d['type'], d['kind'], d['g'], d['core'], d['residual'], d['leading'])


def stage_tau(pool):
    out = []
    for y in (np.array(r['y']) for q in load('cache_exist') if (q['lam'], q['g']) == (1., 2.) for r in q['roots']
              if r['label'] != 'neither' and r['leading'] < 5):
        w = {t: spectrum(y, 1., 2*excess(y), t) for t in TAUS}
        stable = {str(t): bool(v[0].real < 0) for t, v in w.items()}
        out.append(dict(type=label(y), pattern=core(y), E_ACC=float(y[0]), E_AMY=float(y[1]), a=excess(y), stable=stable,
                        residual=float(abs(F(y, 1., 2*excess(y))).max()), leading={str(t): float(v[0].real) for t, v in w.items()},
                        weakest_fast_pair={str(t): max([float(q.real), float(abs(q.imag))] for q in v if abs(q.imag) > 30)
                                           for t, v in w.items()}))
    dump('cache_tau', out)
    for r in out:
        print(r['pattern'], r['stable'], r['leading'], r['weakest_fast_pair'])


def surface_job(job):
    """Equilibria with E_ACC = E_AMY: unknowns (y, s), equations F = 0 and E_ACC - E_AMY = 0."""
    lam, seed = job
    rng, n = np.random.default_rng(seed), 4000
    E = rng.uniform(0, .5, (n, 8))
    E[:, 1] = E[:, 0]
    x = np.column_stack([E, istar(E, E @ par(lam)['V'].T), rng.uniform(0, SMAX, n)])
    done = []
    for _ in range(80):
        y, s = x[:, :16], x[:, 16]
        f = np.column_stack([F(y, lam, s), y[:, 0]-y[:, 1]])
        ok = abs(f).max(1) < 1e-9
        done.append(x[ok])
        x, f, y, s = x[~ok], f[~ok], y[~ok], s[~ok]
        if not len(x):
            break
        A = np.zeros((len(x), 17, 17))
        A[:, :16, :16], A[:, :16, 16] = J(y, lam, s), Fs(y, lam, s)
        A[:, 16, 0], A[:, 16, 1] = 1, -1
        d = np.linalg.solve(A, f[..., None])[..., 0]
        d *= np.minimum(1, .1/np.maximum(abs(d).max(1, keepdims=True), 1e-300))
        x = x-d
        x[:, :16] = np.clip(x[:, :16], 0, .5)
        x[:, 16] = np.clip(x[:, 16], -2, 6)
    x = np.vstack(done)
    _, k = np.unique(x.round(6), axis=0, return_index=True)
    out = []
    for z in x[k]:
        y, s = z[:16], z[16]
        if s < 0 or excess(y) <= 0:
            continue
        out.append(dict(lam=lam, g=gain(y, s), E=float(y[0]), label=label(y), core=core(y),
                        residual=float(abs(F(y, lam, s)).max()),
                        leading_ACC_side=float(spectrum(y, lam, s, 5., 0)[0].real),
                        leading_AMY_side=float(spectrum(y, lam, s, 5., 1)[0].real)))
    return out


def stage_surface(pool):
    rows = []
    for r in sum(pool.map(surface_job, [(l, k) for l in FINE for k in (1, 2)], chunksize=1), []):
        if not any(q['lam'] == r['lam'] and abs(q['g']-r['g']) < 1e-4 and abs(q['E']-r['E']) < 1e-5 for q in rows):
            rows.append(r)
    dump('cache_surface', rows)
    for lam in FINE:
        z = [r for r in rows if r['lam'] == lam]
        print(lam, len(z), 'with g<=6:', sum(r['g'] <= 6 for r in z), 'least unstable leading',
              min([min(r['leading_ACC_side'], r['leading_AMY_side']) for r in z], default=None),
              sorted((round(r['g'], 3), round(r['E'], 3)) for r in z if r['g'] <= 6)[:12])


def stage_random(pool, n=48):
    """Random initial states with a = 0: a probe for attractors that are not equilibria."""
    rng, jobs = np.random.default_rng(11), []
    X = np.column_stack([rng.uniform(0, .5, (n, 16)), np.zeros(n)])
    for lam in FINE:
        for G in ((0, .5, 1, 1.25, 1.5, 2), (2.5, 3, 3.25, 3.5, 4, 6)):
            jobs.append((lam, np.vstack([X]*len(G)), np.repeat(np.array(G, float), n),
                         [dict(start=i) for _ in G for i in range(n)], dict(T=25., tail=5.)))
    rows = sum(pool.map(fate_job, jobs, chunksize=1), [])
    # anything still moving after 25 s is followed for 100 s in all
    for lam in FINE:
        z = [r for r in rows if r['lam'] == lam and r['swing'] > 1e-3]
        if z:
            again = fate_job((lam, np.array([X[r['start']] for r in z]), [r['g'] for r in z], [{} for _ in z],
                              dict(T=100., tail=5.)))
            for r, q in zip(z, again):
                r.update(q, followed_s=100.)
    dump('cache_random', rows)
    for lam in FINE:
        for g in sorted({r['g'] for r in rows}):
            z = [r for r in rows if r['lam'] == lam and r['g'] == g]
            f = [r['final']+('~' if r['swing'] > 1e-3 else '') for r in z]
            print(lam, g, {k: f.count(k) for k in sorted(set(f))},
                  [(r['final_core'], round(r['swing'], 3), r['period_s']) for r in z if r['swing'] > 1e-3][:3])


def euler_job(job):
    """g at which the fixed-step Euler map of circuit.simulate loses the same equilibrium."""
    d, dt = job
    m, e = d['mid'], max(d['ends'], key=lambda e: e['g'])
    c, x = Clamped(d['lam']), np.r_[m['y'], m['s']]
    bad = lambda q: (abs(1+dt*spectrum(*c.point(q))) > 1).any()
    if bad(x):
        return dict(lam=d['lam'], core0=d['core0'], dt=dt, g=None)
    way = np.sign(e['s']-m['s'])
    pts, why = trace(c, x, way, -1e-6, SMAX, .01, stop=bad)
    z = bisect(c, pts[-2], pts[-1], bad)
    return dict(lam=d['lam'], core0=d['core0'], dt=dt, g=gain(z[:-1], z[-1]), why=why)


def stage_euler(pool):
    jobs = [(d, dt) for d in load('cache_gain')['segments'] if d['lam'] in FINE for dt in (.000125, .00025, .0005)]
    rows = pool.map(euler_job, jobs, chunksize=1)
    dump('cache_euler', rows)
    for r in rows:
        print(r)


def dump(name, v):
    (HERE/f'{name}.json').write_text(json.dumps(v, default=float))


def load(name):
    return json.loads((HERE/f'{name}.json').read_text())


if __name__ == '__main__':
    t = time.time()
    with mp.get_context('fork').Pool(WORKERS) as pool:
        globals()['stage_'+sys.argv[1]](pool)
    print('%.0f s' % (time.time()-t))
