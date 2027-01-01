"""Published means, exploratory temporal holdout and sensitivity analyses."""
from itertools import product
import json
import numpy as np
from scipy.stats import gamma
from circuit import HERE, BIN, params, save, simulate
from mapping import GAIN, TAU, parallel

SOURCE = json.loads((HERE/'benchmark/figure1.json').read_text())
TIMES = np.array(SOURCE['seconds'])
N = 256
T = (np.arange(1600)+.5)*BIN
FIT = slice(1,5)
TEST = slice(5,8)


def digitize(jitter=None):
    rows = {}
    for side in ['left','right']:
        m = SOURCE[side]
        y = np.array([m['control'],m['depressed']],float)
        if jitter is not None:
            y[:,1:] += jitter.uniform(-3,3,(2,7))
        c,d = (m['zero']-y)*m['value']/(m['zero']-m['tick'])
        lo,hi = m['table2_window']
        mean = (d-c)[(TIMES>=lo)&(TIMES<=hi)].mean()
        rows[side] = dict(control=c,depressed=d,contrast=d-c,window=[lo,hi],
                          digitized=mean,reported=m['table2_difference'])
    rows['bilateral'] = {k:(rows['left'][k]+rows['right'][k])/2
                         for k in ('control','depressed','contrast')}
    return rows


def hrf(t,peak=6):
    """SPM-like mixture with unit integral, evaluated in seconds."""
    return (gamma.pdf(t,peak)-gamma.pdf(t,16)/6)*1.2


def observation(peak=6,shift=0.,smooth=True,times=TIMES,grid=T):
    """Linear map from binned AMY activity to baseline-referenced BOLD shape.

    Shift denotes sample time relative to plotted time. Zero input before onset.
    Smoothing approximates an unspecified five-point middle-peaked filter.
    """
    offsets = np.arange(-2,3) if smooth else np.array([0])
    weights = (3-abs(offsets)).astype(float)
    lag = times[:,None,None]+shift+1.5*offsets[None,:,None]-grid[None,None,:]
    h = np.average(hrf(lag,peak),weights=weights,axis=1)*BIN
    return h-h[:1]


def draw(job):
    lam,g,tau,amp = job
    p = params(lam,gain=g,tau=tau)
    signals = []
    for pulses in [[],[('AMY',1.,1.2,amp)]]:
        o,_ = simulate(p,pulses,17.,n=N,seed=1729)
        signals.append(o[:,100:,1].copy())
    return signals[1]-signals[0]


def fit(curves,y,train=FIT,test=TEST):
    x = np.atleast_2d(curves)
    a = x[:,train]
    scale = np.maximum(0,(a@y[train])/np.maximum(1e-20,(a*a).sum(1)))
    yh = x*scale[:,None]
    rmse = lambda r: np.sqrt(np.mean(r**2,axis=-1))
    errors = rmse(yh[:,train]-y[train])
    k = int(errors.argmin())
    return dict(index=k,scale=scale[k],prediction=yh[k],early=errors[k],
                late=rmse(yh[k,test]-y[test]),last=abs(yh[k,-1]-y[-1]))


DECAY = np.geomspace(.025,40.,161)
BOX = (T<.2).astype(float)
EXP = np.exp(-np.maximum(T-.2,0)[None,:]/DECAY[:,None])


def compare(inputs,y):
    results = {name:fit(x,y) for name,x in inputs.items()}
    results['decay']['tau'] = DECAY[results['decay']['index']]
    results['carry'] = dict(prediction=[None]*5+[y[4]]*3,
        late=np.sqrt(np.mean((y[TEST]-y[4])**2)),last=abs(y[-1]-y[4]))
    return results


def project(data,H):
    inputs = {'brief':H@BOX,'decay':EXP@H.T}
    for model,(control,affected) in data.items():
        inputs[model] = H@(affected-control).mean(0)
    return inputs


def sensitivity(data,y,main):
    rng = np.random.default_rng(2027)
    H = observation()
    inputs = project(data,H)
    sample = {k:(d-c)@H.T for k,(c,d) in data.items()}
    rows = {}
    for mode in ('readout','simulation'):
        errors = []
        for _ in range(1000):
            if mode=='simulation':
                ii = rng.integers(0,N,N)
                r = compare({**inputs,**{k:x[ii].mean(0) for k,x in sample.items()}},y)
            else:
                r = compare(inputs,digitize(rng)['bilateral']['contrast'])
            errors.append([r[k]['late'] for k in main])
        a = np.array(errors)
        rows[mode] = {k:np.quantile(x,[.025,.5,.975]) for k,x in zip(main,a.T)}
        rows[mode]['revised_minus_decay'] = np.quantile(
            a[:,list(main).index('revised')]-a[:,list(main).index('decay')],[.025,.5,.975])
    return rows


def evaluate(raw):
    targets = digitize()
    y = targets['bilateral']['contrast']
    data = {k:(raw[c],raw[d]) for k,c,d in [('original',0,1),('revised',2,3)]}
    H = observation()
    inputs = project(data,H)
    main = compare(inputs,y)
    cases = []
    for peak,shift,smooth in product([5,6,7],[-1.,0.,1.],[False,True]):
        r = compare(project(data,observation(peak,shift,smooth)),y)
        cases.append(dict(peak=peak,shift=shift,smooth=smooth,
            scores={k:x['late'] for k,x in r.items()},tau=r['decay']['tau']))
    group = {}
    for key,(c,d) in data.items():
        group[key] = {k:main[key]['scale']*(H@sig.mean(0))
                      for k,sig in [('control',c),('depressed',d)]}
    variant = []
    for i,(g,tau,amp) in enumerate(VARIANTS):
        shape = H@(raw[5+2*i]-raw[4+2*i]).mean(0)
        variant.append(dict(g=g,tau=tau,amp=amp,**fit(shape,y)))
    hemispheres = {side:compare(inputs,targets[side]['contrast']) for side in ['left','right']}
    return dict(n=N,times=TIMES,targets=targets,models=main,group_predictions=group,
                hemispheres=hemispheres,hrf_cases=cases,variants=variant,
                sensitivity=sensitivity(data,y,main))


VARIANTS = [(1.,5.,1.5),(4.,5.,1.5),(2.,2.5,1.5),(2.,10.,1.5),
            (2.,5.,1.),(2.,5.,3.)]

if __name__=='__main__':
    jobs = [(l,g,t,a) for g,t,a in [(0.,TAU,1.5),(GAIN,TAU,1.5),*VARIANTS] for l in (0.,1.)]
    raw = parallel(draw,jobs,workers=2)
    save('empirical',evaluate(raw))
