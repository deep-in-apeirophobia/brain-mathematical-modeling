"""Checks of the trial-train scoring and of the saved review controls."""
import json
import unittest
import numpy as np
from numpy.testing import assert_allclose

from circuit import BIN, OUT
from empirical import hrf
import rescore as rs


def read(name):
    return json.loads((OUT/f'{name}.json').read_text())


class ScoringTests(unittest.TestCase):
    def test_scanner_samples_the_kernel_at_scan_midpoints(self):
        H = rs.scanner(smooth=False)
        grid = (np.arange(H.shape[1])+.5)*BIN
        s = 40                                   # midpoint 60.75 s
        assert_allclose(H[s], hrf(60.75-grid)*BIN, atol=1e-15)
        self.assertAlmostEqual(grid[H[s].argmax()], 60.75-5., delta=.02)   # gamma(6) mode
        F = rs.scanner(smooth=True)
        assert_allclose(F[s], (H[s-2]+2*H[s-1]+3*H[s]+2*H[s+1]+H[s+2])/9, atol=1e-15)

    def test_epochs_use_negative_trials_and_their_first_scan(self):
        seq = rs.sequences(1)[0]
        self.assertEqual(sorted(np.bincount(seq).tolist()), [6, 6, 6])
        bold = np.arange(rs.TRIALS*8, dtype=float)**1.5
        e = rs.epochs(bold, seq)
        keep = [i for i in np.flatnonzero(seq == 0) if rs.SKIP <= i < rs.TRIALS-1]
        self.assertEqual(len(e), len(keep))
        assert_allclose(e[:, 0], 0.)
        assert_allclose(e[0], bold[8*keep[0]:8*keep[0]+8]-bold[8*keep[0]])

    def test_linear_baseline_is_linear_and_word_locked(self):
        box, exp = rs.kernels()
        a, b = rs.linear(box, 0., 3)[0], rs.linear(exp[10], 0., 3)[0]
        assert_allclose(rs.linear(box+2*exp[10], 0., 3)[0], a+2*b, atol=1e-12)
        self.assertEqual(a[0], 0.)
        self.assertEqual(int(a.argmax()), 4)     # about 5.75 s after the word
        # Equal input on every word leaves no trial-locked difference between
        # a negative trial and the run it sits in, apart from the train's start.
        self.assertLess(abs(rs.linear(box, 1.5, 3)[0]).max(), abs(a).max())

    def test_scale_is_nonnegative_least_squares(self):
        y = np.array([0, .01, .04, .09, .1, .08, .05, .03])
        self.assertAlmostEqual(rs.fit(2*y, y), .5)
        self.assertEqual(rs.fit(-y, y), 0.)
        r = rs.score(2*y, y)
        self.assertAlmostEqual(r['late'], 0.)
        self.assertAlmostEqual(rs.score(0*y, y)['late'], rs.rmse(y[rs.LATE]))

    def test_noise_free_circuit_epoch(self):
        c = rs.circuit((0., 0., 0., 0., 1, 2, 6, True))
        self.assertEqual(c.shape[1], 8)
        assert_allclose(c[:, 0], 0.)
        self.assertGreater(c.mean(0).max(), 0.)


class SavedResults(unittest.TestCase):
    def test_rescore_ordering(self):
        d = read('rescore')
        assert_allclose(d['scan_midpoints_after_word'], np.arange(8)*1.5-.25)
        for w in (0., .75):
            get = lambda g: next(c for c in d['circuit'] if c['bilateral']['g'] == g
                                 and c['bilateral']['other_word'] == w)['bilateral']
            base = d['baselines'][str(w)]['bilateral']
            self.assertLess(base['brief']['late'], get(2.)['late'])
            self.assertLess(get(2.)['late'], get(0.)['late'])
            # The late gap between revised and brief is within two sampling errors.
            self.assertLess(get(2.)['late']-base['brief']['late'], 2*d['se'])
        self.assertGreater(get(0.)['late'], 0)
        self.assertEqual(next(c for c in d['circuit'] if c['bilateral']['g'] == 0.
                              and c['bilateral']['other_word'] == .75)['bilateral']['scale'], 0.)

    def test_shape_control(self):
        rows = [r for r in read('extras')['shape'] if r['amp'][2] > 0]
        for r in rows:
            self.assertAlmostEqual(r['integral'], .5)
            self.assertEqual(r['state'], 'both' if r['kind'] == 'taper_off' else 'ACC only')
            self.assertLess(r['residual'], 1e-6)
        self.assertTrue(all(r['state'] == 'ACC only' for r in read('extras')['shape'] if r['amp'][2] == 0))

    def test_slow_loop_and_coupled_step(self):
        e = read('extras')
        s = e['slow']
        self.assertGreater(s['critical_alpha']['central'], 2*s['alpha_used'])
        self.assertAlmostEqual(s['rho']+s['critical_alpha']['central']*s['central_slope'], 1.)
        for r in e['paired_dt']:
            self.assertLess(abs(r['paired_difference']['beyond_ceiling']['mean']), .01)
        self.assertLess(e['paired_dt'][1]['fine']['beyond_ceiling']['mean'], -.1)
        self.assertGreater(e['paired_dt'][0]['fine']['beyond_ceiling']['mean'], -.03)

    def test_cross_study_uses_the_trial_train_scales(self):
        t, d = read('transfer'), read('rescore')
        for w in ('0.0', '0.75'):
            rows = t['by_other_word'][w]['timing']['0']
            base = d['baselines'][w]['bilateral']
            self.assertAlmostEqual(rows['brief']['scale'], base['brief']['scale'])
            self.assertAlmostEqual(t['by_other_word'][w]['decay_tau'], base['decay']['tau'])
            circ = {c['bilateral']['g']: c['bilateral']['scale'] for c in d['circuit']
                    if c['bilateral']['other_word'] == float(w)}
            self.assertAlmostEqual(rows['revised']['scale'], circ[2.])
            self.assertAlmostEqual(rows['original']['scale'], circ[0.])
        main = t['timing']['0']
        self.assertGreater(t['observed']['late'], .15)
        # No candidate reproduces the late rise: three predict none, the original overshoots.
        for k in ('revised', 'brief', 'decay'):
            self.assertLess(abs(main[k]['late']), .02)
        self.assertGreater(main['original']['late'], 3*t['observed']['late'])

    def test_scan_timing_changes_the_top_order_but_not_the_last(self):
        rows = {r['shift']: r for r in read('timing')}
        self.assertLess(rows[0.]['brief'], rows[0.]['revised'])
        self.assertLess(rows[.75]['revised'], rows[.75]['brief'])
        for r in rows.values():
            self.assertEqual(max(('brief', 'decay', 'revised', 'original'), key=r.get), 'original')


if __name__ == '__main__':
    unittest.main()
