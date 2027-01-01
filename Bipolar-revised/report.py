"""Build report.html from results/*.json. Aggregates and synthetic traces only.

    ./run report.py

The page is one standalone file: theme.css, the text in report_template.html and a
JSON block with the numbers every chart reads. No participant rows enter it.
"""
import json
import re
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
RESULTS = HERE / 'results'

LABELS = {
    'marginal': ('Personal score distribution, no memory', 'stat'),
    'mean': ('Personal mean', 'stat'),
    'persistence': ('Carry the last rating forward', 'stat'),
    'own': ('Own lag', 'stat'),
    'history': ('Own lag plus weighted history', 'stat'),
    'rank_one': ('Rank one, a single shared axis', 'stat'),
    'var': ('Both lags', 'stat'),
    'ewma': ('Running average', 'stat'),
    'ordinal': ('Score-to-score chain', 'stat'),
    'phase': ('49-day cycle', 'cycle'),
    'weak_phase': ('49-day cycle, weaker link allowed', 'cycle'),
    'hybrid': ('Cycle plus depressive pressure', 'cycle'),
    'recovery': ('Noisy recovery through the circuit', 'circuit'),
    'shared': ('Recovery through the circuit, shared shock', 'circuit'),
    'original_brake': ('Recovery through the original circuit', 'circuit'),
    'direct': ('Noisy recovery, no circuit, own tuning', 'direct'),
    'matched': ('Noisy recovery, no circuit, same tuning', 'direct'),
    'direct_shared': ('No circuit, shared shock', 'direct'),
    'duration': ('Duration-aware spells', 'spells'),
    'memoryless': ('Memoryless spells', 'spells'),
    'long_tail': ('Duration-aware spells, 42-day memory', 'spells'),
    'logistic': ('Logistic regression on ratings', 'stat'),
    'historical': ('Personal crossing rate', 'stat'),
}
FAMILY = {'phase': '49-day cycle', 'hybrid': 'Cycle plus pressure', 'recovery': 'Recovery through circuit',
          'duration': 'Duration-aware spells', 'memoryless': 'Memoryless spells',
          'matched': 'Recovery, no circuit'}


def load(name):
    path = RESULTS / f'{name}.json'
    return json.loads(path.read_text()) if path.exists() else None


def r(value, digits=3):
    """Round nested numbers so the page stays small."""
    if isinstance(value, dict):
        return {k: r(v, digits) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [r(v, digits) for v in value]
    if isinstance(value, float):
        return round(value, digits)
    return value


def ci(block, scale=1.):
    return [block['mean']*scale, block['ci'][0]*scale, block['ci'][1]*scale]


def circuit_data(saved):
    from circuit import Readout, params, BRAKE
    grid = np.linspace(0, 1, 21)
    surfaces = {}
    for key, brake in (('original', 1.), ('revised', BRAKE)):
        table = np.clip(Readout(params(brake), n=21).table, 0, 1)
        surfaces[key] = dict(D=table[..., 0], M=table[..., 1])
    levels = [dict(b=q['brake'], m=q['M_mixed'], band=q['M_mixed_perturbed_p5_p50_p95'],
                   blunt=q['depression_over_rest']) for q in saved['calibration']['levels']]
    return dict(grid=grid.tolist(), brake=BRAKE, levels=levels,
                surfaces={k: {o: v.tolist() for o, v in s.items()} for k, s in surfaces.items()})


def forecast_data(f):
    out = {}
    for h in ('1', '3'):
        block, review = f['scores'][h], f['review_scale'][h]['models']
        rows = []
        for key, row in block['models'].items():
            label, group = LABELS[key]
            rows.append(dict(
                key=key, label=label, group=group, rmse=row['rmse_pct'], native=row['rmse'],
                vs_ewma=ci(row['vs_ewma']), vs_recovery=ci(row['vs_recovery']),
                nll=row.get('nll'), nll_vs_recovery=ci(row['vs_recovery_nll']) if 'nll' in row else None,
                sd=review[key]['rmse'] if key in review else None))
        out[h] = dict(people=block['people'], pairs=block['pairs'], rows=rows,
                      review_people=f['review_scale'][h]['people'], review_pairs=f['review_scale'][h]['pairs'])
    return out


def alert_data(a):
    keep = ['recovery', 'matched', 'phase', 'duration', 'ordinal', 'logistic', 'historical']
    cuts = []
    for block in a:
        targets = {}
        for name, rec in block['targets'].items():
            models = {}
            for key in keep:
                m = rec['models'][key]
                models[key] = dict(
                    brier=m['brier'], auc=m['auc'], auc_all=m['auc_all'], vs_hist=ci(m['vs_historical']),
                    risk={str(x['cut']): [x['tp'], x['fp'], x['fn'], x['tn'], x['unverified']] for x in m['alarms']},
                    all={str(x['cut']): [x['tp'], x['fp'], x['fn'], x['tn'], x['unverified']]
                         for x in m['alarms_all']} if m['alarms_all'] else None,
                    cal=[[c['n'], c['events'], c['expected']] for c in m['calibration']])
            c = rec['carry_forward']
            targets[name] = dict(n=rec['n'], events=rec['events'], people=rec['people'], missing=rec['missing'],
                                 all_days=rec['all_days'], all_high=rec['all_high'],
                                 carry=[c['tp'], c['fp'], c['fn'], c['tn'], c['unverified']], models=models)
        cuts.append(dict(cut=block['cut'], days=block['days'], high=block['high'], people=block['people'],
                         targets=targets))
    return cuts


def course_data(c):
    out = {}
    for key, rec in c['records'].items():
        def rows(items):
            return [dict(cut=w['cut'], quiet=w['quiet'], burden=w['burden'], n=w['n'], right=w['right'],
                         left=w['left'], late=w['late'], q=w['quartiles'], s=w['survival']) for w in items]
        ex = rec['example']
        out[key] = dict(label=FAMILY[key], pooled=rows(rec['weekly']), personal=rows(rec['heterogeneous']),
                        rates=ex['rates'], measured=ex['measured'])
    return dict(n=c['n'], weeks=c['weeks'], families=out)


TRUTHS = {'circuit': 'Noisy recovery through the circuit', 'direct': 'Noisy recovery, no circuit',
          'cycle_0.15': '49-day cycle, link 0.15', 'cycle_0.4': '49-day cycle, link 0.4',
          'cycle_0.65': '49-day cycle, link 0.65'}
CONTRASTS = {'recovery_minus_no_memory': ('rn', 'Recovery minus no memory'),
             'cycle_minus_no_memory': ('cn', 'Cycle minus no memory'),
             'cycle_minus_recovery': ('cr', 'Cycle minus recovery'),
             'direct_minus_circuit': ('dc', 'No circuit minus circuit, own tuning'),
             'direct_same_tuning_minus_circuit': ('mc', 'No circuit minus circuit, same tuning')}


def calibration_data(cal):
    rows = {}
    for contrast, (short, label) in CONTRASTS.items():
        obs = cal['observed'][contrast]
        rows[short] = dict(label=label, observed=[obs['mean'], *obs['ci']], truths=[
            dict(label=TRUTHS[name], q=block[contrast]['quantiles'],
                 le=sum(v <= obs['mean'] for v in block[contrast]['values']),
                 ge=sum(v >= obs['mean'] for v in block[contrast]['values']))
            for name, block in cal['truths'].items()])
    return dict(trials=cal['trials'], contrasts=rows)


def tracking_data(t):
    def rows(models, spec, metric):
        out = []
        for key, label, group in spec:
            m = models[key]
            lo, hi = m['ci95'][metric]
            k = 100 if metric == 'accuracy' else 1
            out.append([label, k*m[metric], k*lo, k*hi, group])
        return out
    now, ahead = t['current_state'], t['state_in_3_days']
    onset = t['onset_in_3_days_from_euthymia']['any']
    return dict(
        now=dict(min=40, max=100, unit='%', digits=1, rows=rows(now['models'], [
            ('majority', 'Most common label', 'stat'), ('previous_label', "Previous visit's label", 'stat'),
            ('history', 'Label history', 'stat'), ('hmm_original_course', 'Original HMM, unchanged', 'circuit'),
            ('hmm_majority', 'HMM refitted on training courses', 'circuit'),
            ('fc6', 'Connectivity, 6 edges', 'circuit'), ('fc28', 'Connectivity, 28 edges', 'circuit'),
            ('history+fc6', 'History plus 6 edges', 'direct')], 'accuracy'),
            caption=f"Share of {now['visits']:,} visits labelled correctly, with 95% intervals over test courses. "
                    'Label rows use true labels up to the previous visit, three days earlier. '
                    'Colour marks what a predictor sees: labels only, scans only, or both.'),
        ahead=dict(min=40, max=100, unit='%', digits=1, rows=rows(ahead['models'], [
            ('current_label', "Today's label carried forward", 'stat'), ('history', 'Label history', 'stat'),
            ('noisy_rating', 'Noisy mood rating, two visits', 'stat'),
            ('hmm_majority', 'Refitted HMM carried forward', 'circuit'),
            ('fc6', 'Connectivity, 6 edges', 'circuit'), ('fc28', 'Connectivity, 28 edges', 'circuit'),
            ('history+fc6', 'History plus 6 edges', 'direct'), ('history+hmm', 'History plus HMM', 'direct'),
            ('oracle_slow_state', 'Exact hidden state, unattainable', 'cycle')], 'accuracy'),
            caption=f"Share of {ahead['visits']:,} visits whose label three days later is predicted correctly. "
                    'Label rows now include the current true label.'),
        onset=dict(min=.5, max=1, unit='', digits=3, rows=rows(onset['models'], [
            ('duration', 'Days in euthymia only', 'stat'), ('history', 'Label history', 'stat'),
            ('noisy_rating', 'Noisy mood rating, two visits', 'stat'), ('hmm', 'HMM state shares', 'circuit'),
            ('fc6', 'Connectivity, 6 edges', 'circuit'), ('history+fc6', 'History plus 6 edges', 'direct'),
            ('history+hmm', 'History plus HMM', 'direct'),
            ('oracle_slow_state', 'Exact hidden state, unattainable', 'cycle')], 'auroc'),
            caption=f"Area under the curve for an onset at the next visit, among {onset['at_risk_visits']:,} "
                    f"euthymic visits with {onset['onsets']} onsets. 0.5 is chance."))


def tokens(D, f, s, e, cal, c):
    one = {row['key']: row for row in D['forecasts']['1']['rows']}
    three = {row['key']: row for row in D['forecasts']['3']['rows']}

    def span(x, digits=2, sign=False):
        fmt = f'{{:+.{digits}f}}' if sign else f'{{:.{digits}f}}'
        return f'{fmt.format(x[0])} [{fmt.format(x[1])}, {fmt.format(x[2])}]'.replace('-', '−')

    a = D['alerts'][0]['targets']
    dr, mr = a['D']['models']['recovery']['risk']['0.2'], a['M']['models']['recovery']['risk']['0.2']
    cov = e['sensitivity']['covariates']
    sel = s['selection']
    t = dict(
        period=f"{f['period']:.1f}",
        people=D['forecasts']['1']['people'], pairs=D['forecasts']['1']['pairs'],
        pairs3=D['forecasts']['3']['pairs'],
        phase_nll=span(one['phase']['nll_vs_recovery']),
        marginal_nll=span(one['marginal']['nll_vs_recovery']),
        matched_nll=span(one['matched']['nll_vs_recovery'], 3, True),
        matched_nll3=span(three['matched']['nll_vs_recovery'], 3, True),
        direct_nll=span(one['direct']['nll_vs_recovery'], 3, True),
        brake_nll=span(one['original_brake']['nll_vs_recovery']),
        hybrid_nll=span(one['hybrid']['nll_vs_recovery']),
        duration_nll=span(one['duration']['nll_vs_recovery'], 3, True),
        rec_rmse=f"{one['recovery']['rmse']:.2f}", ewma_rmse=f"{one['ewma']['rmse']:.2f}",
        matched_rmse=f"{one['matched']['rmse']:.2f}", phase_rmse=f"{one['phase']['rmse']:.2f}",
        mean_rmse=f"{one['mean']['rmse']:.2f}", own_rmse=f"{one['own']['rmse']:.2f}",
        hist_rmse=f"{one['history']['rmse']:.2f}", rank_rmse=f"{one['rank_one']['rmse']:.2f}",
        own_rmse3=f"{three['own']['rmse']:.2f}", hist_rmse3=f"{three['history']['rmse']:.2f}",
        rec_rmse3=f"{three['recovery']['rmse']:.2f}", ewma_rmse3=f"{three['ewma']['rmse']:.2f}",
        rec_vs_ewma=span(one['recovery']['vs_ewma'], 1, True),
        rec_vs_ewma3=span(three['recovery']['vs_ewma'], 1, True),
        rec_native=f"{one['recovery']['native'][0]:.1f} and {one['recovery']['native'][1]:.1f}",
        ewma_sd=f"{one['ewma']['sd']:.2f}", matched_sd=f"{one['matched']['sd']:.2f}",
        rec_sd=f"{one['recovery']['sd']:.2f}", phase_sd=f"{one['phase']['sd']:.2f}",
        rho=f['selection']['recovery']['process']['speed'], signal=f['selection']['recovery']['signal'],
        phase_signal=f['selection']['phase']['signal'],
        d_events=a['D']['events'], d_risk=a['D']['n'], d_people=a['D']['people'],
        d_tp=dr[0], d_fp=dr[1], d_fn=dr[2], d_prec=f"{100*dr[0]/(dr[0]+dr[1]):.0f}",
        d_false100=f"{100*dr[1]/a['D']['n']:.1f}",
        m_events=a['M']['events'], m_risk=a['M']['n'], m_tp=mr[0], m_fp=mr[1], m_fn=mr[2],
        both_events=a['both']['events'], both_risk=a['both']['n'],
        carry_tp=a['D']['carry'][0], carry_fp=a['D']['carry'][1], carry_fn=a['D']['carry'][2],
        all_high=a['D']['all_high'], all_days=a['D']['all_days'],
        d_auc=f"{a['D']['models']['recovery']['auc']:.2f}", d_auc_hist=f"{a['D']['models']['historical']['auc']:.2f}",
        d_auc_all=f"{a['D']['models']['recovery']['auc_all']:.2f}",
        d_brier_hist=span(a['D']['models']['recovery']['vs_hist'], 3, True),
        high_days=f"{D['alerts'][0]['high'][2]} of {D['alerts'][0]['days']}",
        high_people=D['alerts'][0]['people'][2],
        high_days_low=f"{D['alerts'][1]['high'][2]} of {D['alerts'][1]['days']}",
        high_people_low=D['alerts'][1]['people'][2],
        missing_targets=s['missing_target_bounds']['1']['missing'],
        bound_phase='{:.0f} to {:+.0f}'.format(*s['missing_target_bounds']['1']['vs']['phase']).replace('-', '−'),
        bound_ewma='{:.0f} to {:+.0f}'.format(*s['missing_target_bounds']['1']['vs']['ewma']).replace('-', '−'),
        gap_pairs=s['missing_origin']['1']['pairs'],
        gap_vs_ewma=span(ci(s['missing_origin']['1']['vs_ewma']), 1, True),
        sel_phase='{:.2f} [{:.2f}, {:.2f}]'.format(sel['phase']['nll_minus_recovery'][1], sel['phase']['nll_minus_recovery'][0], sel['phase']['nll_minus_recovery'][2]),
        sel_direct='{:+.3f} [{:+.3f}, {:+.3f}]'.format(sel['direct']['nll_minus_recovery'][1], sel['direct']['nll_minus_recovery'][0], sel['direct']['nll_minus_recovery'][2]).replace('-', '−'),
        sel_duration='{:+.3f} [{:+.3f}, {:+.3f}]'.format(s['selection']['duration_minus_memoryless'][1], s['selection']['duration_minus_memoryless'][0], s['selection']['duration_minus_memoryless'][2]).replace('-', '−'),
        sleep_people=cov['sleep_h1']['n_scored_people'], sleep_pairs=cov['sleep_h1']['n_test_pairs'],
        orig_manic=f"{100*c['original']['autonomous_16x2y']['manic']:.1f}",
        orig_dep=f"{100*c['original']['autonomous_16x2y']['depressed']:.1f}",
        gcrit=f"{c['original']['stability']['g_crit']:.3f}",
        local_period=f"{c['original']['stability']['period_days']:.1f}",
    )
    weak = f['scores']['1']['models']['weak_phase']['vs_marginal_nll']
    t.update(weak_link=f['selection']['weak_phase']['signal'],
             weak_vs_none='{:.3f} [{:+.3f}, {:+.3f}]'.format(weak['mean'], *weak['ci']).replace('-', '−'))

    def loo(row, key):
        return '{:.1f} to {:+.1f}'.format(*row[key]['leave_one_out']).replace('-', '−')
    raw1, raw3 = f['scores']['1']['models'], f['scores']['3']['models']
    t['rec_vs_ewma_loo'] = loo(raw1['recovery'], 'vs_ewma')
    t['rec_vs_ewma3_loo'] = loo(raw3['recovery'], 'vs_ewma')
    t['cal_trials'] = cal['trials']
    t['n_cycle'] = 3*cal['trials']
    t['save_obs'] = f"{-cal['observed']['cycle_minus_no_memory']['mean']:.2f}"
    for tag, name in (('015', 'cycle_0.15'), ('065', 'cycle_0.65')):
        t['save_'+tag] = f"{-cal['truths'][name]['cycle_minus_no_memory']['quantiles'][2]:.2f}"
    t['obs_cn_mean'] = f"{cal['observed']['cycle_minus_no_memory']['mean']:+.2f}".replace('-', '\u2212')
    t['ge_cycle_cn'] = sum(v >= cal['observed']['cycle_minus_no_memory']['mean']
                           for name, block in cal['truths'].items() if name.startswith('cycle')
                           for v in block['cycle_minus_no_memory']['values'])
    for contrast, (short, _) in CONTRASTS.items():
        obs = cal['observed'][contrast]
        t[f'obs_{short}'] = span([obs['mean'], *obs['ci']], 3, True)
        for name, block in cal['truths'].items():
            q, tag = block[contrast]['quantiles'], name.replace('.', '')
            digits = 3 if short in ('dc', 'mc') else 2
            t[f'cal_{tag}_{short}'] = span([q[2], q[0], q[4]], digits, True).replace('\u22120.000', '0.000').replace('+0.000', '0.000')
            t[f'med_{tag}_{short}'] = f'{q[2]:+.2f}'.replace('-', '−')
            t[f'le_{tag}_{short}'] = sum(v <= obs['mean'] for v in block[contrast]['values'])
            t[f'ge_{tag}_{short}'] = sum(v >= obs['mean'] for v in block[contrast]['values'])
    for key in ('ge_cycle_cn', 'le_circuit_mc'):
        t[key+'_w'] = 'None' if t[key] == 0 else f'Only {t[key]}'
    return {k: str(v) for k, v in t.items()}


def main():
    f, a, c = load('forecasts'), load('alerts'), load('circuit')
    s, e, cal = load('sensitivity'), load('empirical'), load('calibration')
    D = dict(circuit=circuit_data(c), forecasts=forecast_data(f), alerts=alert_data(a),
             courses=course_data(load('courses')), discrimination=load('discrimination'),
             calibration=calibration_data(cal), tracking=tracking_data(load('tracking')))
    page = (HERE / 'report_template.html').read_text()
    values = tokens(D, f, s, e, cal, c)
    values['theme'] = (HERE / 'theme.css').read_text()
    values['data'] = json.dumps(r(D), separators=(',', ':')).replace('</', '<\\/')
    missing = set(re.findall(r'\{\{(\w+)\}\}', page)) - set(values)
    if missing:
        raise KeyError(f'template tokens without values: {sorted(missing)}')
    page = re.sub(r'\{\{(\w+)\}\}', lambda m: values[m.group(1)], page)
    (HERE / 'report.html').write_text(page)
    print(f'report.html {len(page)/1024:.0f} KiB')


if __name__ == '__main__':
    main()
