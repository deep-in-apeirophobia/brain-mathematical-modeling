"""Three controls requested by the independent review.

1. Pulse-shape control at lambda .50: a tapered offset against its time
   reverse (tapered onset, abrupt offset), with equal onset, duration, peak
   and integral. Only the order of ramp and plateau differs.
2. The slow-loop multiplier as a function of the coupling alpha, and the
   alpha at which it reaches 1.
3. Paired-pulse time-step check on shared Gaussian increments.
"""
import json
import numpy as np
from scipy.integrate import solve_ivp
from circuit import BIN, OUT, params, save, simulate, mean_ci, wc
from mapping import EVENT, labels, rhs, parallel

NAMES = ['quiet', 'ACC only', 'AMY only', 'both']


def shaped(job):
    lam, amp, ramp, kind = job
    p = params(lam)
    u = np.array(amp, float)
    flat = .5 - ramp / 2                     # unit integral .5 for every shape
    pieces = dict(square=[(.5 if ramp == 0 else flat + ramp, 1., 0.)],
                  taper_off=[(flat, 1., 0.), (ramp, 1., -1 / ramp)],
                  taper_on=[(ramp, 0., 1 / ramp), (flat, 1., 0.)])[kind]
    if kind == 'square':
        # Same onset and duration as the tapered pulses, lower peak, same integral.
        pieces = [(flat + ramp, .5 / (flat + ramp), 0.)]
    x = solve_ivp(lambda _, y: rhs(y, p), [0, 1.], np.zeros(16), method='DOP853',
                  rtol=1e-10, atol=1e-12).y[:, -1]
    area = 0.
    for length, level, slope in pieces:
        def drift(t, y):
            q = wc.copy(p)
            q['P'][:3] += u * (level + slope * t)
            return rhs(y, q)
        x = solve_ivp(drift, [0, length], x, method='DOP853', rtol=1e-10, atol=1e-12).y[:, -1]
        area += length * (level + slope * length / 2)
    offset = x.copy()
    x = solve_ivp(lambda _, y: rhs(y, p), [0, 8.], x, method='DOP853', rtol=1e-10, atol=1e-12).y[:, -1]
    return dict(lam=lam, amp=amp, ramp=ramp, kind=kind, integral=area, duration=flat + ramp,
                state=NAMES[int(labels(x))], final=x[:8], at_offset=offset,
                residual=float(np.max(abs(rhs(x, p)))))


def slow():
    s = json.loads((OUT / 'slow.json').read_text())
    z = np.array(s['z'])
    b = np.array([o['mean'] for o in s['occupancy']])
    hw = np.array([o['halfwidth'] for o in s['occupancy']])
    m = len(z) // 2
    central = (b[m + 2] - b[m - 2]) / (z[m + 2] - z[m - 2])
    central_hw = np.hypot(hw[m + 2], hw[m - 2]) / (z[m + 2] - z[m - 2])
    secants = (b - b[m])[z != 0] / z[z != 0]
    rho = s['rho']
    alphas = np.round(np.arange(0, .61, .02), 2)
    return dict(rho=rho, alpha_used=s['alpha'], central_slope=central, central_slope_halfwidth=central_hw,
                largest_secant=float(secants.max()),
                critical_alpha=dict(central=(1 - rho) / central,
                                    central_interval=[(1 - rho) / (central + central_hw),
                                                      (1 - rho) / (central - central_hw)],
                                    largest_secant=(1 - rho) / float(secants.max())),
                alphas=alphas, multiplier_central=rho + alphas * central,
                multiplier_secant=rho + alphas * float(secants.max()),
                note='Occupancy is the share of 100 ms bins with ACC or AMY above .15 in the 9 s after the pulse. '
                     'rho and alpha are free; no data constrain them.')


def coupled(job):
    g, delay, n = job
    p = params(gain=g)
    start = 1. + delay
    pulse = [('AMY', start, start + .5, 1.5)]
    rows = []
    for dt in (.00025, .000125):
        def run(history):
            o, _ = simulate(p, history, start + 6., n=n, seed=6251, dt=dt, fine=.000125)
            return o[:, round(start / BIN):, 1].copy()
        sham, first, second, both = run([]), run(EVENT), run(pulse), run(EVENT + pulse)
        simple = first + second - sham
        rows.append(np.column_stack([(both - simple)[:, :200].mean(1),
                                     (both - np.clip(simple, 0, .5))[:, :200].mean(1)]))
    names = ('interaction', 'beyond_ceiling')
    return dict(g=g, delay=delay, n=n,
                coarse={k: mean_ci(v) for k, v in zip(names, rows[0].T)},
                fine={k: mean_ci(v) for k, v in zip(names, rows[1].T)},
                paired_difference={k: mean_ci(v) for k, v in zip(names, (rows[0] - rows[1]).T)})


if __name__ == '__main__':
    jobs = [(.5, [1.5] * 3, r, k) for r in (.05, .1, .2) for k in ('square', 'taper_off', 'taper_on')]
    jobs += [(.5, [1.5, 1.5, 0.], r, k) for r in (.05, .1) for k in ('taper_off', 'taper_on')]
    save('extras', dict(shape=[shaped(j) for j in jobs], slow=slow(),
                        paired_dt=parallel(coupled, [(0., 6., 192), (2., 6., 192)], 2)))
