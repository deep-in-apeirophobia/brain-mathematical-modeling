"""Write results/macros.tex: every number the LaTeX reports quote, from results/*.json.

    ./run texmacros.py

Macro names are \\Br + the token name in camel case, with digits spelled out
(rec_vs_ewma3 -> \\BrRecVsEwmaThree). Both language versions read the same file.
"""
import re

import report as R

DIGITS = dict(zip('0123456789', 'Zero One Two Three Four Five Six Seven Eight Nine'.split()))


def name(key):
    parts = re.split(r'_+', key)
    return 'Br' + ''.join(''.join(DIGITS.get(c, c) for c in p[:1].upper() + p[1:]) for p in parts)


def tex(value):
    """Minus signs as math so they keep their side in right-to-left text."""
    return str(value).replace('\u2212', r'\ensuremath{-}').replace('%', r'\%')


def pct(x, digits=1):
    return f'{100*x:.{digits}f}'


def extra(D, c, e, t, courses, f):
    """Numbers the web page states in fixed text or reads inside its charts."""
    out = {}
    corners = c['revised']['behaviour']['corners']
    levels = {round(q['brake'], 2): q for q in c['calibration']['levels']}
    out.update(
        brake=c['revised']['brake'],
        m_mixed_orig=f"{levels[1.0]['M_mixed']:.2f}", m_mixed_rev=f"{corners['mixed']['M']:.2f}",
        d_mixed_rev=f"{corners['mixed']['D']:.2f}",
        m_band_lo=f"{levels[0.15]['M_mixed_perturbed_p5_p50_p95'][0]:.2f}",
        m_band_hi=f"{levels[0.15]['M_mixed_perturbed_p5_p50_p95'][2]:.2f}",
        m_band_lo_next=f"{levels[0.2]['M_mixed_perturbed_p5_p50_p95'][0]:.2f}",
        vta_blunt_rev=f"{100*(1-levels[0.15]['depression_over_rest']['VTA']):.0f}",
        vta_blunt_orig=f"{100*(1-levels[1.0]['depression_over_rest']['VTA']):.0f}",
        m_silent=pct(c['revised']['behaviour']['share_of_square_with_M_0'], 0),
        orig_eps=f"{c['original']['autonomous_16x2y']['episodes_per_year']:.2f}",
        rev_eps=f"{c['revised']['with_original_slow_layer_16x2y']['episodes_per_year']:.1f}",
        rev_joint=pct(c['revised']['with_original_slow_layer_16x2y']['joint_m>.35_s>.5'], 2),
        draws=c['calibration']['draws'],
    )
    d = e['description']
    out.update(n_people=d['people'], n_days=d['days'], n_rated=d['observed_both'],
               n_possible=d['possible_person_days'], rated_pct=pct(d['observed_fraction'], 0))
    one = {row['key']: row for row in D['forecasts']['1']['rows']}
    three = {row['key']: row for row in D['forecasts']['3']['rows']}
    for key in ('recovery', 'matched', 'direct', 'ewma', 'phase', 'mean', 'own', 'rank_one', 'history',
                'duration', 'memoryless', 'persistence', 'original_brake', 'hybrid'):
        out[f'err_{key}'] = f"{one[key]['rmse']:.2f}"
        out[f'err3_{key}'] = f"{three[key]['rmse']:.2f}"
    now, ahead = t['current_state']['models'], t['state_in_3_days']['models']
    onset = t['onset_in_3_days_from_euthymia']['any']
    rule = onset['alert_half_of_windows']['hmm_trained_here']
    out.update(
        tr_train=len(t['design']['train_course_seeds']), tr_test=len(t['design']['test_course_seeds']),
        tr_insample=pct(t['hmm']['original_reproduction']['accuracy']),
        tr_orig_out=pct(now['hmm_original_course']['accuracy']), tr_hmm=pct(now['hmm_majority']['accuracy']),
        tr_prev=pct(now['previous_label']['accuracy']), tr_fc6=pct(now['fc6']['accuracy']),
        tr_hist3=pct(ahead['history']['accuracy']), tr_hist_fc3=pct(ahead['history+fc6']['accuracy']),
        tr_gain3=pct(ahead['history+fc6']['accuracy']-ahead['history']['accuracy']),
        tr_hmm3=pct(ahead['hmm_majority']['accuracy']), tr_oracle3=pct(ahead['oracle_slow_state']['accuracy']),
        tr_alerts=f"{rule['alerts']:,}", tr_false=f"{rule['false_alerts']:,}",
        tr_false30=f"{rule['false_alerts_per_30_at_risk_days']:.1f}",
        tr_at_risk=f"{onset['at_risk_visits']:,}", tr_onsets=onset['onsets'],
        tr_rec_hist=pct(onset['models']['history']['budget']['recall'], 0),
        tr_rec_fc=pct(onset['models']['history+fc6']['budget']['recall'], 0),
        tr_auc_hist=f"{onset['models']['history']['auroc']:.2f}",
        tr_auc_fc=f"{onset['models']['history+fc6']['auroc']:.2f}",
    )
    sens = R.load('sensitivity')['missing_target_bounds']['1']['vs']['phase']
    loo3 = f['scores']['3']['models']['recovery']['vs_ewma']['leave_one_out']
    sign = lambda x, d: f'{x:+.{d}f}'.replace('-', '\u2212')
    out.update(rec_native_d=f"{one['recovery']['native'][0]:.1f}", rec_native_m=f"{one['recovery']['native'][1]:.1f}",
               high_n=D['alerts'][0]['high'][2], high_low_n=D['alerts'][1]['high'][2],
               bound_phase_lo=sign(sens[0], 0), bound_phase_hi=sign(sens[1], 0),
               loo_three_lo=sign(loo3[0], 1), loo_three_hi=sign(loo3[1], 1))
    risk = D['alerts'][0]['targets']['D']['models']['recovery']['risk']['0.2']
    fired = risk[0] + risk[1] + risk[4]
    out.update(d_unrated=risk[4], d_prec_lo=f'{100*risk[0]/fired:.0f}', d_prec_hi=f'{100*(risk[0]+risk[4])/fired:.0f}',
               sd_people=D['forecasts']['1']['review_people'], sd_pairs=D['forecasts']['1']['review_pairs'],
               spell_signal=f['selection']['duration']['signal'])
    assert f['selection']['memoryless']['signal'] == f['selection']['duration']['signal']
    fam = D['courses']['families']
    cut = D['alerts'][0]['cut'][0]

    def med(key, kind, quiet):
        return next(w['q'][1] for w in fam[key][kind] if w['quiet'] == quiet and w['cut'][0] == cut)
    pooled = [med(k, 'pooled', 8) for k in fam]
    out.update(course_people=D['courses']['n'], course_years=D['courses']['weeks']//52,
               spell_pooled=med('recovery', 'pooled', 8), spell_personal=med('recovery', 'personal', 8),
               spell_one_week=med('recovery', 'pooled', 1), spell_min=min(pooled), spell_max=max(pooled),
               cut_d=cut, cut_m=D['alerts'][0]['cut'][1])
    disc = D['discrimination']
    i, j = disc['names'].index('recovery'), disc['names'].index('matched')
    a, b = disc['names'].index('duration'), disc['names'].index('memoryless')
    out.update(disc_n=disc['n'], disc_circuit_right=disc['counts']['recovery']['42'][i],
               disc_circuit_wrong=disc['counts']['recovery']['42'][j],
               disc_duration_right=disc['counts']['duration']['42'][a],
               disc_duration_wrong=disc['counts']['duration']['42'][b],
               disc_year_right=disc['counts']['recovery']['365'][i])
    cov = e['sensitivity']['covariates']
    gain = cov['sleep_h1']['comparisons']['var_bivariate__vs__var+cov1']
    gain3 = cov['sleep_steps_restingHR_h1']['comparisons']['var_bivariate__vs__var+cov3']
    fmt = lambda g: '{:.3f} [{:.3f}, {:.3f}]'.format(g['mse_gain'], *g['ci95_refit']).replace('-', '\u2212')
    out.update(sleep_gain=fmt(gain), wear_gain=fmt(gain3),
               wear_people=cov['sleep_steps_restingHR_h1']['n_scored_people'])
    return out


def main():
    f, a, c = R.load('forecasts'), R.load('alerts'), R.load('circuit')
    s, e, cal = R.load('sensitivity'), R.load('empirical'), R.load('calibration')
    D = dict(forecasts=R.forecast_data(f), alerts=R.alert_data(a), courses=R.course_data(R.load('courses')),
             discrimination=R.load('discrimination'))
    values = R.tokens(D, f, s, e, cal, c)
    sel = f['selection']
    links = sorted(v['spec']['signal'] for k,v in cal['truths'].items() if k.startswith('cycle_'))
    values.update(zip(('link_low','link_mid','link_high'), links, strict=True))
    values.update(hybrid_rho=sel['hybrid']['process']['speed'], hybrid_signal=sel['hybrid']['signal'],
                  direct_rho=sel['direct']['process']['speed'], direct_signal=sel['direct']['signal'],
                  duration_shape=sel['duration']['process']['shape'], duration_scale=sel['duration']['process']['speed'],
                  markov_scale=sel['memoryless']['process']['speed'])
    values.update({k: str(v) for k, v in extra(D, c, e, R.load('tracking'), None, f).items()})
    lines = ['% Generated by texmacros.py from results/*.json. Do not edit.']
    seen = {}
    for key in sorted(values):
        macro = name(key)
        if macro in seen:
            raise KeyError(f'{key} and {seen[macro]} give the same macro name')
        seen[macro] = key
        lines.append(f'\\newcommand{{\\{macro}}}{{{tex(values[key])}}}')
    (R.RESULTS / 'macros.tex').write_text('\n'.join(lines) + '\n')
    print(f'macros.tex: {len(lines)-1} macros')


if __name__ == '__main__':
    main()
