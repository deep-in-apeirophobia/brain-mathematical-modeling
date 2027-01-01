"""Sub-scan timing check for rescore.py.

The amygdala slice could be acquired anywhere within the 1.5 s scan. rescore.py
assumes the midpoint. Here every scan time moves half a scan earlier or later.
Run sequentially: the shift is a module setting.
"""
import rescore as rs
from circuit import save
from empirical import digitize

if __name__ == '__main__':
    obs = digitize()
    y = obs['bilateral']['contrast']
    rows = []
    for shift in (-.75, 0., .75):
        rs.SHIFT = shift
        b = rs.baselines(y, 0., 8)
        r = dict(shift=shift, brief=b['brief']['late'], decay=b['decay']['late'], decay_tau=b['decay']['tau'],
                 brief_full=b['brief']['full'], decay_full=b['decay']['full'])
        for g, name in ((2., 'revised'), (0., 'original')):
            c = rs.cell(g, 1., 0., 6, 8, obs)
            r[name], r[name + '_full'] = c['late'], c['full']
        rows.append(r)
    rs.SHIFT = 0.
    save('timing', rows)
