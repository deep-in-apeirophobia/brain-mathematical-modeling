"""Cross-study challenge. No parameter tuning on the 2002 late response.

Scales and the decay time come from rescore.json. The 2002 trial pair is simulated
as one isolated 35 s trial, so carry-over between 32 s trial pairs is not modelled.
"""
import csv
import json
from itertools import product
import numpy as np
from circuit import HERE, OUT, BIN, params, save, simulate
from empirical import observation, fit, digitize, TIMES
from mapping import parallel, GAIN

GRID=(np.arange(3200)+.5)*BIN
MIDPOINTS=np.arange(8)*4.-1.
N=160


def targets(year,side,condition='negative'):
    with open(HERE/'evidence/targets/negative_recovery_targets.csv') as f:
        rows=list(csv.DictReader(f))
    def read(group):
        key=f'siegle{year}_amygdala_{side}_{group}_{condition}'
        vals=[float(r['value_pct']) for r in rows if r['series_id']==key]
        assert len(vals)==8
        return np.array(vals)
    d,c=read('depressed'),read('control')
    return dict(control=c,depressed=d,contrast=d-c)


def trial(job):
    lam,g=job
    p=params(lam,gain=g)
    word=[('AMY',3.,3.15,1.5)]
    memory=[('dlPFC',18.,21.,.65)]
    def amy(events):
        o,_=simulate(p,events,35.,n=N,seed=2401)
        return o[:,300:,1].copy()
    sham=amy(memory)
    neg=amy(word+memory)
    return neg-sham


def score(y,x):
    # Scans 2–4 and 6–8 are the early and delayed windows, respectively.
    mean=lambda a:float(np.mean(a))
    return dict(prediction=x,early=mean(x[1:4]),late=mean(x[5:]),
                late_minus_early=mean(x[5:])-mean(x[1:4]),
                error=np.sqrt(np.mean((x[5:]-y[5:])**2)))


def fitted(other_word):
    """Scales and decay time from the trial-train fit to the 2007 curve (rescore.py)."""
    r=json.loads((OUT/'rescore.json').read_text())
    b=r['baselines'][str(other_word)]['bilateral']
    c={x['bilateral']['g']:x['bilateral'] for x in r['circuit'] if x['bilateral']['other_word']==other_word}
    return dict(scale=dict(original=c[0.]['scale'],revised=c[2.]['scale'],brief=b['brief']['scale'],
                           decay=b['decay']['scale']),tau=b['decay']['tau'])


def test(raw):
    y=targets(2002,'left')['contrast']
    obs={c:targets(2002,'left',c) for c in ['negative','positive','neutral']}
    results={}
    for other_word in (0.,.75):
        f=fitted(other_word)
        curves={'original':raw[1]-raw[0],'revised':raw[3]-raw[2],
            'brief':np.atleast_2d((GRID<.15).astype(float)),
            'decay':np.atleast_2d(np.where(GRID<.15,1.,np.exp(-np.maximum(GRID-.15,0)/f['tau'])))}
        per={}
        for shift in [-2.,0.,2.]:
            H=observation(times=MIDPOINTS,grid=GRID,smooth=False,shift=shift)
            # Nothing is refitted to the 2002 curve. A study-specific scale fitted to
            # scans 2-4 is not identifiable here (their mean is near zero), so none is reported.
            per[str(int(shift))]={name:dict(scale=f['scale'][name],
                **score(y,f['scale'][name]*(x.mean(0)@H.T))) for name,x in curves.items()}
        results[str(other_word)]=dict(decay_tau=f['tau'],timing=per)
    return dict(n=N,times=MIDPOINTS,targets=obs,observed=score(y,y),
                rebased=score(y-y[0],y-y[0]),timing=results['0.0']['timing'],by_other_word=results,
                scales_from='rescore.json, bilateral 2007 contrast under the trial train',
                specificity={c:score(y,y-obs[c]['contrast'])['late_minus_early']
                             for c in ('positive','neutral')})


def train(job):
    """Simulated mixed trials to test carryover sensitivity, not actual order."""
    lam,g,weak=job
    p=params(lam,gain=g)
    # Six 12 s trials followed by another word. Two preceding triplets have
    # one strong pulse each. Rotate the history so the target has short,
    # medium and long intervals since the previous negative pulse.
    result=[]
    for gap in (1,2,3):
        stim=[('AMY',12.*i+1,12.*i+1.2,1.5 if i in (6-gap,3-gap,6) else weak)
              for i in range(8)]
        o,_=simulate(p,stim,88.,n=32,seed=20070+gap)
        # 32 s HRF support. Use middle-of-scan timing including adjacent scans.
        x=o[:,4100:,1]
        h=observation(shift=-.25,times=TIMES,grid=(np.arange(x.shape[1])+.5)*BIN-32.)
        result.append(x@h.T)
    return np.concatenate(result).mean(0)


def carryover(raw):
    y=digitize()['bilateral']['contrast']
    results=[]
    for j,weak in enumerate((0.,.75)):
        for i,name in enumerate(('original','revised')):
            c,d=raw[4*j+2*i:4*j+2*i+2]
            estimate=fit(d-c,y)
            results.append(dict(model=name,other_word=weak,control=c,depressed=d,
                                prediction=estimate['prediction'],early=estimate['early'],late=estimate['late'],
                                gain=estimate['scale']))
    return results


if __name__=='__main__':
    jobs=list(product([0.,GAIN],[0.,1.]))
    save('transfer',test(parallel(trial,[(l,g) for g,l in jobs],2)))
    # carryover() was the first trial-train probe and is superseded by rescore.py.
    if '--carryover' in __import__('sys').argv:
        save('carryover',carryover(parallel(train,[(l,g,w) for w in (0.,.75) for g,l in jobs],2)))
