"""Small deterministic checks plus integrity of the committed aggregate outputs."""
import json
import unittest
import numpy as np
from numpy.testing import assert_allclose

from circuit import OUT, params, simulate, wc, share
from empirical import hrf, observation, fit, digitize, TIMES, T
from mapping import labels, spell
from revised_stability import drift
from transfer import targets


def read(name):
    return json.loads((OUT/f'{name}.json').read_text())


class ModelTests(unittest.TestCase):
    def test_against_reference_with_same_gaussian_path(self):
        for lam in [0.,.5,1.]:
            p=wc.mdd(lam)
            pr=(wc.Protocol(.6).pulse('AMY',.05,.25,1.5)
                .pulse('dlPFC',.21,.36,.65).pulse('VS',.3,.55,.8,'r'))
            t,e,i=wc.simulate(p,pr,n=3,seed=51,record_every=1)
            z=np.random.default_rng(51).standard_normal((len(t),3,8)).transpose(1,0,2)
            y,x=simulate(params(lam),[('AMY',.05,.25,1.5),('dlPFC',.21,.36,.65),
                ('reward',.3,.55,.8)],.6,n=3,dt=p['dt'],increments=z)
            expected=e.transpose(1,0,2).reshape(3,60,20,8).mean(2)
            assert_allclose(y[:,:,:8],expected,atol=2e-11,rtol=0.)
            assert_allclose(x[:,:16],np.c_[e[-1],i[-1]],atol=2e-11,rtol=0.)

    def test_adaptation_equation(self):
        p=params(gain=2.,tau=5.)
        x=np.r_[np.linspace(.1,.45,8),np.linspace(.05,.21,8),.12]
        dt=.00025
        o,y=simulate(p,[],dt,dt=dt,interval=dt,init=x)
        assert_allclose(y[0],x+dt*drift(x,p),atol=1e-14)
        self.assertAlmostEqual(o[0,0,-1],y[0,-1])

    def test_shared_increments(self):
        z=np.random.default_rng(19).normal(size=(2,200,2,8))
        _,x=simulate(params(),[],.1,n=2,dt=.0005,fine=.00025,increments=z)
        _,y=simulate(params(),[],.1,n=2,dt=.0005,increments=z.sum(2)/np.sqrt(2))
        assert_allclose(x,y,atol=1e-13)

    def test_state_and_censoring(self):
        self.assertEqual(labels(np.array([[.15,.15],[.3,.1],[.1,.3],[.3,.3]])).tolist(),[0,1,2,3])
        m=np.zeros((4,90),bool)
        m[0,9:]=True
        m[1,10:]=True
        m[2,0:3]=True
        m[2,4:90]=True
        hit,dwell=spell(m)
        self.assertEqual(hit.tolist(),[True,False,True,False])
        self.assertEqual(dwell.tolist(),[80,3])
        self.assertIsNone(share([])['p'])

    def test_grid_check(self):
        with self.assertRaises(ValueError):
            simulate(params(),[('AMY',.00011,.1,1.)],.2)

    def test_observation(self):
        self.assertEqual(hrf(-.5),0.)
        t=np.linspace(0,60,6001)
        self.assertAlmostEqual(np.trapezoid(hrf(t),t),1.,places=8)
        x=observation(smooth=False)
        self.assertTrue(np.all(x[TIMES[:,None]<T]==0.))
        assert_allclose(observation()[0],0.)

    def test_temporal_split(self):
        y=digitize()['bilateral']['contrast']
        x=observation()@np.exp(-T/3)
        f=fit(x,y)
        y[5:]+=5000
        self.assertEqual(f['scale'],fit(x,y)['scale'])

    def test_independent_digitizations(self):
        for side in ('left','right'):
            data=digitize()[side]
            self.assertLess(abs(data['digitized']-data['reported']),.01)
            check=targets(2007,side)['contrast']
            self.assertLess(np.sqrt(np.mean((data['contrast']-check)**2)),.006)


class ResultTests(unittest.TestCase):
    def test_saved_endpoints(self):
        self.assertEqual(read('legacy')['strong_bisection'],.740234375)
        d=read('deterministic')
        for b in d['boundaries']:
            self.assertEqual((b['below']['state'],b['above']['state']),(0,2))
            errors=[abs(r['threshold']-b['hi']) for r in read('access') if r['amp']==b['amp']]
            self.assertTrue(np.all(np.diff(errors)<0))
        for r in read('revised_stability'):
            self.assertLess(r['residual'],1e-7)
            self.assertLess(r['leading'],0)

    def test_probabilities(self):
        for r in read('grid'):
            s=r['states']
            self.assertEqual(sum(m['late']['count'] for m in s),r['late_ACC']['n'])
            self.assertEqual(s[1]['late']['count']+s[3]['late']['count'],r['late_ACC']['count'])
            self.assertAlmostEqual(sum(m['occupancy']['mean'] for m in s),1.)
            for m in s[1:]+[r['any']]:
                self.assertTrue(np.all(np.diff([x['count'] for x in m['survival']])<=0))

    def test_no_hidden_refit(self):
        r=read('transfer')
        self.assertEqual(r['times'],[-1,3,7,11,15,19,23,27])
        self.assertGreater(r['observed']['late_minus_early'],.15)
        self.assertLess(r['timing']['0']['revised']['late'],.01)
        self.assertLess(read('empirical')['models']['brief']['late'],
                        read('empirical')['models']['revised']['late'])

    def test_matched_responses(self):
        for r in read('paired'):
            self.assertAlmostEqual(r['interaction']['mean'],
                r['after_first']['mean']-r['second_alone']['mean'])
        for d in read('swap')['exact']:
            self.assertEqual(d['end'][1]>.15,(d['swap']==9) != (d['amp']==1.5))


if __name__=='__main__':
    unittest.main()
