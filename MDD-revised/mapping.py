"""Access, occupancy and dwell on the original path. All times in seconds."""
from concurrent.futures import ThreadPoolExecutor
from itertools import product
import numpy as np
from scipy.optimize import root
from circuit import params, simulate, save, BIN, DT, share, mean_ci, kernel, wc, ORIGINAL
import json

STATES = ['quiet','ACC only','AMY only','both']
LAM = [0,.25,.38,.49,.5,.6,.7,.74,.78,.82,.84,.86,.88,.90,.94,.98,1.]
AMPS = [0,.75,1.,1.5,3.]
N = 192
EVENT = [('AMY',1.,1.5,1.5)]
GAIN = 2.
TAU = 5.


def parallel(f, jobs, workers=4):
    kernel()
    with ThreadPoolExecutor(workers) as pool:
        return list(pool.map(f, jobs))


def labels(x, level=.15):
    """Labels only specify the two limbic regions. Other regions unconstrained."""
    return (x[...,0]>level).astype(int) + 2*(x[...,1]>level)


def blocks(o, start=1.5, stop=10.5, width=.1):
    y = o[:,round(start/BIN):round(stop/BIN)]
    return y.reshape(len(y),-1,round(width/BIN),9).mean(2)


def spell(mask, search=10, length=80):
    """First qualifying bin within search, then duration up to length bins.

    Count the first positive bin. Unbroken spells at the cap are censored.
    """
    if mask.shape[1] < search+length-1:
        raise ValueError('incomplete follow-up')
    enter = mask[:,:search].any(1)
    first = mask[:,:search].argmax(1)
    runs = mask[np.arange(len(mask))[:,None],first[:,None]+np.arange(length)][enter]
    return enter, runs.cumprod(1).sum(1)


def describe(mask):
    hit, dwell = spell(mask)
    return dict(entry=share(hit), restricted_s=mean_ci(dwell/10),
                survival=[share(dwell>=k) for k in (5,10,20,40,80)])


def metrics(o):
    b = blocks(o)
    state = labels(b)
    late = b[:,-10:].mean(1)
    early = b[:,:10]
    return dict(pre=share(labels(o[:,50:100].mean(1))!=0),
        peak_AMY=mean_ci(o[:,130:150,1].mean(1)),
        states=[dict(name=label, late=share(labels(late)==i),
                     occupancy=mean_ci((state==i).mean(1)),
                     **(describe(state==i) if i else {})) for i,label in enumerate(STATES)],
        any=describe(state>0),
        late_ACC=share(late[:,0]>.15), late_AMY=share(late[:,1]>.15),
        late_four=share((late[:,[0,1,2,4]]>.15).all(1)),
        joint_sensitivity=[dict(level=l,early=share((labels(early,l)==3).any(1)),
                                late=share(labels(late,l)==3)) for l in [.1,.15,.25]])


def grid(job):
    lam,amp = job
    o,_ = simulate(params(lam),[('AMY',1,1.5,amp)],10.5,n=N,seed=701)
    return dict(lam=lam,amp=amp,**metrics(o))


def factorial(job):
    rec,ton,g,rp = job
    p = params(recurrent=rec,tonic=ton,reward=g,reward_tonic=rp)
    d = dict(recurrence=rec,tonic=ton,reward_gain=g,vs_drive=rp)
    pair = []
    for key,pulses in [('sham',[]),('event',EVENT)]:
        o,_ = simulate(p,pulses,10.5,n=256,seed=8200)
        late = o[:,950:1050].mean(1)
        pair.append((late[:,[0,1,2,4]]>.15).all(1))
        d[key]=dict(late_states=[share(labels(late)==i) for i in range(4)],
                    late_four=share(pair[-1]), early_any=describe(labels(blocks(o))!=0)['entry'])
    d['paired_four_delta']=mean_ci(pair[1].astype(float)-pair[0])
    o,_ = simulate(p,[('reward',1,1.5,.8)],2.,n=256,seed=8300)
    d['reward_response']=mean_ci(o[:,120:150,7].mean(1)-o[:,20:100,7].mean(1))
    return d


def convergence(job):
    lam,g = job
    rows=[]
    prev=None
    for dt in [.0005,.00025,.000125,.0000625]:
        o,_=simulate(params(lam,gain=g),EVENT,10.5,n=192,seed=9021,dt=dt,fine=.0000625)
        b=blocks(o)
        s=labels(b)
        x=np.column_stack([(s[:,:10]==3).any(1), b[:,-10:,0].mean(1)>.15,
                           (s!=0).mean(1),o[:,50:100,1].mean(1)])
        rows.append(dict(dt=dt,estimates=list(map(mean_ci,x.T)),
                         delta_vs_previous=None if prev is None else list(map(mean_ci,(x-prev).T))))
        prev=x
    return dict(lam=lam,gain=g,steps=rows)


def rhs(x,p):
    e,i=x[:8],x[8:]
    se=wc.S(p['c_EE']*e-10*i+p['P']+p['W']@e,1.3,4.)
    si=wc.S(8*e-3*i+p['V']@e,2.,3.7)
    return np.r_[(-e+(1-e)*se)/.01,(-i+(1-i)*si)/.02]


def from_high(lam):
    # Independent initialization on the joint high branch.
    p=params(lam)
    x=np.r_[[.48,.43,.41,.04,.41,.02,.28,.23],[.3,.25,.25,.01,.25,.01,.1,.03]]
    for l in np.linspace(.5,lam,31):
        x=root(rhs,x,args=(params(l),),tol=1e-11).x
        assert np.max(abs(rhs(x,params(l))))<1e-7
    o,_=simulate(p,[],9.,n=N,seed=214,dt=.0000625,init=np.r_[x,0.])
    s=labels(blocks(o,0,9))
    return dict(lam=lam,start=x,uninterrupted_joint=mean_ci((s==3).cumprod(1).sum(1)/10),
                uninterrupted_any=mean_ci((s>0).cumprod(1).sum(1)/10),
                first_quiet_by_9=share((s==0).any(1)),
                final=[share(s[:,-1]==i) for i in range(4)])


def access(job):
    amp,dt=job
    def endpoint(lam):
        return simulate(params(lam),[('AMY',1.,1.5,amp)],8.,dt=dt)[1][0,:8]
    lo,hi=.5,1.
    low,high=endpoint(lo),endpoint(hi)
    if low[1]>.15 or high[1]<=.15:
        return dict(amp=amp,dt=dt,low=low,high=high,threshold=None)
    while hi-lo>1e-6:
        mid=(lo+hi)/2
        if endpoint(mid)[1]>.15:
            hi=mid
        else:
            lo=mid
    return dict(amp=amp,dt=dt,low=low,high=high,threshold=hi,near=endpoint(hi))


def legacy():
    # Use the repository code for two verbatim noisy readouts and the bisection.
    saved=json.loads((ORIGINAL/'results/sim1_event.json').read_text())
    t,e,_=wc.simulate(wc.mdd(),wc.event(wc.Protocol(12),1.),n=40,seed=1)
    late=float((wc.window(t,e,10.,12.,'ACC')>.15).mean())
    path=[wc.persistence(wc.mdd(l),seed=4) for l in [.84,.88,1.]]
    lo,hi=.5,1.
    while hi-lo>.001:
        mid=(lo+hi)/2
        if wc.steady(wc.mdd(mid),wc.event(wc.Protocol(8.),1.,3.))[0][1]>.15:
            hi=mid
        else:
            lo=mid
    assert late==saved['mdd']['persist'] and hi==saved['path']['lambda_crit']
    assert path==[saved['path']['persist'][i] for i in [21,22,25]]
    return dict(strong_bisection=hi, late_10_12=late, late_95_105=path)


if __name__=='__main__':
    save('access',parallel(access,product([1.5,3.],[.0005,.00025,.000125,.0000625])))
    save('from_high',parallel(from_high,[.26,.3,.38,.5,.6,.7,.8,.9,1.]))
    save('factorial',parallel(factorial,[(12,.4,.5,1.4),(12,-.05,.5,1.4),(16,.4,.5,1.4),
                        *product([16],[-.05],[.5,1.],[1.4,1.6])]))
    save('grid',parallel(grid,product(LAM,AMPS)))
    save('convergence',parallel(convergence,[(.5,0),(.86,0),(1.,0),(1.,GAIN)]))
    save('legacy',legacy())
