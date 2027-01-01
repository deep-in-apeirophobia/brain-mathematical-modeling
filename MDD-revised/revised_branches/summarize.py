"""Collect the cached stages into results.json and branch_points.csv."""
import csv
import json

from run_branches import FINE, HERE, load

TYPES = 'joint', 'ACC-only', 'AMY-only'
COLS = ('sweep', 'lam', 'g', 'type', 'pattern', 'end', 'kind', 's', 'a', 'E_ACC', 'E_AMY', 'residual', 'leading',
        'leading_imag', 'clamped_leading', 'period_s', 'l1', 'l1_check')


def point(e, **kw):
    d = dict(type=e['label'], **{k: e.get(k) for k in COLS if k not in ('sweep', 'type', 'pattern', 'end')}, **kw)
    return {k: d.get(k) for k in COLS}


def main():
    G, L = load('cache_gain'), load('cache_lam')
    rows = []
    for d in G['segments']:
        lo, hi = sorted(d['ends'], key=lambda e: e['g'])
        rows += [point(lo, sweep='g', pattern=d['core0'], end='lower'), point(hi, sweep='g', pattern=d['core0'], end='upper')]
    for d in L['segments']:
        lo, hi = sorted(d['ends'], key=lambda e: e['lam'])
        rows += [point(lo, sweep='lambda', pattern=d['core'], end='lower'),
                 point(hi, sweep='lambda', pattern=d['core'], end='upper')]
    for e in load('cache_limit'):
        rows.append(dict(point(e, sweep='existence', pattern=e['core'], end='upper'), type=e['type']))
    with open(HERE/'branch_points.csv', 'w', newline='') as f:
        w = csv.DictWriter(f, COLS)
        w.writeheader()
        w.writerows(rows)

    def top(lam, t=None):
        z = [(max(d['ends'], key=lambda e: e['g']), d) for d in G['segments']
             if d['lam'] == lam and (t is None or t in d['labels'])]
        if not z:
            return None
        e, d = max(z, key=lambda v: v[0]['g'])
        return dict(point(e, sweep='g', pattern=d['core0'], end='upper'), clamped_pair=e.get('clamped_pair'), y=e['y'])

    res = dict(
        definitions=dict(brake='tau da/dt = max(0, max(E_ACC,E_AMY)-.05) - a; input to ACC, AMY reduced by g a',
                         type='E > .15 in ACC, AMY', pattern='regions with E > .15 among ACC AMY AI dlPFC mPFC HPC',
                         leading='largest real part of the 17x17 Jacobian eigenvalues, 1/s', tau=5.,
                         l1='Re(c1)/omega, negative = stable small cycle'),
        smallest_g_without_stable_high_equilibrium={str(l): top(l) for l in FINE},
        last_stable_g_by_type={str(l): {t: top(l, t) for t in TYPES} for l in FINE},
        largest_g_where_type_exists=[dict(point(e, sweep='existence', pattern=e['core'], end='upper'), type=e['type'])
                                     for e in load('cache_limit')],
        stable_segments_in_g=[dict(lam=d['lam'], pattern=d['core0'], labels=d['labels'], g_min=max(0, d['g_min']),
                                   g_max=d['g_max'], ends=[e['kind'] for e in sorted(d['ends'], key=lambda e: e['g'])],
                                   tau_gmax=d['tau_gmax'], closest_E_gap=d['gap_min'],
                                   path_g_s_ACC_AMY=d['path'] if d['lam'] in FINE else None) for d in G['segments']],
        stable_segments_in_lambda_at_g2=[{k: d[k] for k in ('core', 'labels', 'lam_min', 'lam_max', 'path')}
                                         for d in L['segments']],
        two_parameter_boundary=[dict(lam=l, **{t: (top(l, t) or {}).get('g') for t in TYPES})
                                for l in sorted({s['lam'] for s in G['slices']})],
        euler_map_limits=load('cache_euler'),
        direct_solve_counts=[dict(lam=q['lam'], g=q['g'], piece=('ACC', 'AMY')[q['piece']], **{
            t: dict(all=sum(r['label'] == t for r in q['roots']),
                    stable=sum(r['label'] == t and r['leading'] < 0 for r in q['roots'])) for t in TYPES},
            max_residual=max([r['residual'] for r in q['roots']], default=None)) for q in load('cache_exist')],
        lambda1_g2_by_tau=load('cache_tau'),
        switching_surface=load('cache_surface'),
        long_runs_near_unusual_hopf=load('cache_cycle'),
        relaxation=[{k: v for k, v in r.items() if k not in ('lo', 'hi')} for r in load('cache_fate')],
        random_starts=[{k: r.get(k) for k in ('lam', 'g', 'start', 'final', 'final_core', 'swing')}
                       for r in load('cache_random')],
        original_oscillation_ramp=load('cache_ramp'))
    (HERE/'results.json').write_text(json.dumps(res, indent=1)+'\n')
    for l in FINE:
        for t in TYPES:
            e = res['last_stable_g_by_type'][str(l)][t]
            print(l, t, e['pattern'], e['kind'], 'g %.5f res %.1e lead %.1e E %.3f %.3f T %.4f l1 %.1f/%.1f pair %s' % (
                e['g'], e['residual'], e['leading'], e['E_ACC'], e['E_AMY'], e['period_s'], e['l1'], e['l1_check'],
                e['clamped_pair']))
    for e in res['largest_g_where_type_exists']:
        print('exists', e['lam'], e['type'], e['kind'], e['g'], e['pattern'], e['leading'])


if __name__ == '__main__':
    main()
