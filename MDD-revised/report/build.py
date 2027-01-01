"""Assemble report/index.html from the saved aggregate results.

Only aggregate values are embedded. No participant-level rows exist in the
work tree, so none can reach the page.
"""
import csv
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(ROOT))
from circuit import params  # noqa: E402


def load(path):
    return json.loads((ROOT / path).read_text())


def rnd(x, k=4):
    if isinstance(x, float):
        return round(x, k)
    if isinstance(x, dict):
        return {a: rnd(b, k) for a, b in x.items()}
    if isinstance(x, (list, tuple)):
        return [rnd(v, k) for v in x]
    return x


def ci(x):
    return None if x is None else [x['mean'], x.get('halfwidth')]


def wil(x):
    return [x['p'], x['lo'], x['hi']]


def stability():
    rows = list(csv.DictReader((ROOT / 'stability/results/stable_segments.csv').open()))
    return [dict(id=r['segment'], cls=r['limbic'], label=r['core_label'], lo=float(r['lambda_min']),
                 hi=float(r['lambda_max']), lower=r['lower_boundary'], upper=r['upper_boundary'],
                 euler_lo=float(r['euler_lambda_min']), at50=int(r['stable_at_050'])) for r in rows]


def grid():
    out = {}
    for g in load('results/grid.json'):
        d = out.setdefault(str(g['amp']), [])
        j = g['states'][3]
        d.append(dict(lam=g['lam'], entry_joint=wil(j['entry']), dwell_joint=ci(j['restricted_s']),
                      entry_any=wil(g['any']['entry']), dwell_any=ci(g['any']['restricted_s']),
                      late_acc=wil(g['late_ACC']), late_amy=wil(g['late_AMY']), late_four=wil(g['late_four']),
                      late_states=[s['late']['p'] for s in g['states']]))
    return out


def circuit_parameters():
    out = {}
    for lam in (0., 1.):
        p = params(lam)
        out[str(int(lam))] = dict(P=p['P'].tolist(), c_EE=p['c_EE'].tolist(), W=(p['W'] * p['G']).tolist(), V=(p['V'] * p['G']).tolist(),
                                  sigma=p['sigma'].tolist(), g_DA=float(p['g_DA']))
    return out


def data():
    det = load('results/deterministic.json')
    swap = load('results/swap.json')
    rivals = load('results/rivals.json')
    transfer = load('results/transfer.json')
    mood = load('recovery_data/results.json')
    d = dict(
        regions=['ACC', 'AMY', 'AI', 'dlPFC', 'mPFC', 'HPC', 'MDT', 'VS'],
        params=circuit_parameters(),
        stability=stability(),
        access=[dict(amp=a['amp'], dt=a['dt'], threshold=a['threshold']) for a in load('results/access.json')],
        adaptive=[dict(amp=b['amp'], threshold=b['hi']) for b in det['boundaries']],
        examples=[dict(lam=e['lam'], inputs=e['inputs'], state=e['state']) for e in det['examples']],
        sweep=det['sweep'],
        legacy=load('results/legacy.json'),
        grid=grid(),
        from_high=[dict(lam=f['lam'], joint=ci(f['uninterrupted_joint']), any=ci(f['uninterrupted_any']),
                        quiet=f['first_quiet_by_9']['p'], final=[x['p'] for x in f['final']])
                   for f in load('results/from_high.json')],
        factorial=[dict(recurrence=f['recurrence'], tonic=f['tonic'], reward_gain=f['reward_gain'],
                        vs_drive=f['vs_drive'], sham=wil(f['sham']['late_four']), event=wil(f['event']['late_four']),
                        reward=ci(f['reward_response']), early=f['event']['early_any']['p'])
                   for f in load('results/factorial.json')],
        convergence=[dict(lam=c['lam'], g=c['gain'],
                          steps=[dict(dt=s['dt'], v=[e['mean'] for e in s['estimates']]) for s in c['steps']])
                     for c in load('results/convergence.json')],
        single=[dict(g=s['g'], tau=s['tau'], occupied=ci(s['occupied_s']),
                     entry_joint=s['metrics']['states'][3]['entry']['p'],
                     late_acc=s['metrics']['late_ACC']['p'], late_amy=s['metrics']['late_AMY']['p'],
                     curve=s['curve']) for s in load('results/single.json')],
        paired=[dict(g=p['g'], tau=p['tau'], delay=p['delay'], dt=p['dt'], pre_quiet=p['pre_quiet']['p'],
                     second_alone=ci(p['second_alone']), after_first=ci(p['after_first']),
                     interaction=ci(p['interaction']), beyond=ci(p['beyond_ceiling']),
                     bold=ci(p['BOLD_beyond_ceiling']), responses=p['responses'])
                for p in load('results/paired.json')],
        reset=[dict(delay=r['delay'], effect=ci(r['all']), quiet=r['pre_quiet']['p']) for r in load('results/reset.json')],
        distraction=[dict(g=r['g'], delay=r['delay'], occupied=ci(r['occupied_s']),
                          acc=ci(r['signals']['ACC']['direct']), amy=ci(r['signals']['AMY']['direct']))
                     for r in load('results/distraction.json')],
        escape=[dict(g=e['g'], noise=e['noise'], n=e['n'], final=[x['p'] for x in e['final']],
                     any=ci(e['any_s']), joint=ci(e['joint_s']), quiet=e['quiet']['p'])
                for e in load('results/escape.json')],
        swap=dict(exact=[dict(amp=e['amp'], swap=e['swap'], amy=e['end'][1], inh=e['pre'][9]) for e in swap['exact']],
                  noise=[dict(noise=n['noise'], weak=n['weak'][1]['p'], strong=n['strong'][1]['p'])
                         for n in swap['noise']]),
        rivals=dict(reference=rivals['reference'], best=rivals['best'], training=rivals['training'],
                    replication=rivals['replication'], heldout=[[ci(v) for v in x] for x in rivals['heldout']],
                    tolerance=rivals['tolerance']),
        transfer=dict(times=transfer['times'], targets=transfer['targets'], observed=transfer['observed'],
                      timing={k: {m: dict(prediction=v['prediction'], late=v['late'], error=v['error'])
                                  for m, v in r.items()} for k, r in transfer['timing'].items()},
                      other075={m: dict(late=v['late'], scale=v['scale'])
                                for m, v in transfer['by_other_word']['0.75']['timing']['0'].items()},
                      specificity=transfer['specificity']),
        extras=load('results/extras.json'),
        mood=dict(n=mood['n'], groups=mood['groups'], contrasts=mood['contrasts'], curves=mood['curves'],
                  regression=mood['late_deficit_regression']),
    )
    r = load('results/rescore.json')
    for c in r['circuit']:
        for v in c.values():
            v.pop('simulation_interval', None)
    r['sweep'] = [{k: s[k] for k in ('g', 'noise', 'other_word', 'late', 'full', 'scale')} for s in r['sweep']]
    r.pop('readout', None)
    d['rescore'] = r
    hm = load('recovery_data/heldout.json')['inputs']['amount_change']
    keys = ['base_carry', 'base_block1_mean', 'single_indiv', 'single_sharedtau', 'two_tau_indiv',
            'two_tau_sharedtau', 'asymmetric_indiv', 'asymmetric_sharedtau']
    d['heldout'] = dict(
        models={k: dict(groups={g: dict(rmse=v['rmse'], late3_resid=v['late3_resid'])
                                for g, v in hm['models'][k]['groups'].items()},
                        mdd_minus_hv=dict(rmse=hm['models'][k]['mdd_minus_hv']['rmse']),
                        vs_single=hm['models'][k].get('paired_rmse_minus_single_same_level', {}).get('ALL'))
                for k in keys},
        tau=dict(MDD=hm['parameters']['single_sharedtau_tau_MDD'], HV=hm['parameters']['single_sharedtau_tau_HV'],
                 ratio=hm['parameters']['single_sharedtau_tau_log10_ratio_mdd_over_hv']))
    br = load('revised_branches/results.json')
    top = next(x for x in br['stable_segments_in_g'] if x['lam'] == 1.0 and x['pattern'] == 'ACC+AMY+AI+mPFC+HPC')
    d['branches'] = dict(
        boundary=br['two_parameter_boundary'],
        last={lam: {t: dict(g=v['g'], pattern=v['pattern'], kind=v['kind'], period=v['period_s'])
                    for t, v in types.items()} for lam, types in br['last_stable_g_by_type'].items()},
        at_g2=[dict(core=x['core'], cls=x['labels'][0], lo=x['lam_min'], hi=x['lam_max'])
               for x in br['stable_segments_in_lambda_at_g2']],
        tau={k: v['g'] for k, v in top['tau_gmax'].items()})
    d['timing'] = load('results/timing.json')
    for e in d['extras']['shape']:
        for k in ('final', 'at_offset'):
            e.pop(k, None)
    return rnd(d, 5)


def main():
    blob = json.dumps(data(), separators=(',', ':'), allow_nan=False)
    theme = Path('/home/atrin/.claude/skills/t3-visuals/theme.css').read_text()
    html = (HERE / 'template.html').read_text()
    html = html.replace('/*THEME*/', theme).replace('/*DATA*/', blob.replace('</', '<\\/'))
    html = html.replace('/*LIB*/', (HERE / 'lib.js').read_text()).replace('/*APP*/', (HERE / 'app.js').read_text())
    (HERE / 'index.html').write_text(html)
    print(len(html), 'bytes')


if __name__ == '__main__':
    main()
