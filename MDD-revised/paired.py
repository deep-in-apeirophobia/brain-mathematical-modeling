"""Prospective paired-pulse and distraction predictions, all simulations."""
from itertools import product
import numpy as np
from circuit import BIN, params, save, simulate, mean_ci, share
from mapping import EVENT, GAIN, TAU, labels, blocks, metrics, parallel
from empirical import hrf

N = 192
DELAYS = [1.,3.,6.,12.]


def series(o):
    """Decimate illustrations to 50 ms averages."""
    y = o.mean(0).reshape(-1,5,9).mean(1)
    return np.round(y[:,[0,1,3,8]],6)


def repeat(job):
    g,tau,delay,n,dt = job
    p = params(gain=g,tau=tau)
    start = 1.+delay
    pulse = [('AMY',start,start+.5,1.5)]
    # Include 6 s of follow-up. Every history receives exactly the same noise.
    def run(history):
        o,_=simulate(p,history,start+6.,n=n,seed=6251,dt=dt)
        return o[:,round(start/BIN):,1].copy(),o[:,round(start/BIN)-10:round(start/BIN),:].mean(1)
    sham,_=run([])
    first,before=run(EVENT)
    second,_=run(pulse)
    both,_=run(EVENT+pulse)
    simple = first+second-sham
    interaction = both-simple
    # Compare against a generous static ceiling account. Supply both single
    # pulse trajectories, including the same noise, to the comparator.
    capped = np.clip(simple,0,.5)
    score = lambda y:mean_ci(y[:,:200].mean(1))
    w = hrf(6.-(np.arange(both.shape[1])+.5)*BIN)*BIN
    return dict(g=g,tau=tau,delay=delay,dt=dt,n=n,pre_quiet=share(labels(before)==0),
        pre_a=mean_ci(before[:,8]), second_alone=score(second-sham),
        after_first=score(both-first), interaction=score(interaction),
        beyond_ceiling=score(both-capped), BOLD_interaction=mean_ci(interaction@w),
        BOLD_beyond_ceiling=mean_ci((both-capped)@w),
        # Illustrative recovery of the original response via a counterfactual
        # reset is computed separately with state copied at pulse onset.
        responses=np.round(np.array([x.mean(0).reshape(-1,5).mean(1)
                   for x in [sham,first,second,both,capped]]),6))


def reset(delay):
    p=params(gain=GAIN,tau=TAU)
    _,x=simulate(p,EVENT,1+delay,n=N,seed=4392)
    quiet=labels(x)==0
    y=x.copy()
    y[:,-1]=0.
    responses=[]
    for init in [x,y]:
        def replay(events):
            o,_=simulate(p,events,2.,n=N,seed=9967,init=init)
            return o[:,:,1].mean(1)
        responses.append(replay([('AMY',0,.5,1.5)])-replay([]))
    effect=responses[1]-responses[0]
    return dict(delay=delay,all=mean_ci(effect),quiet=mean_ci(effect[quiet]),
                pre_quiet=share(quiet))


def distraction(job):
    g,delay=job
    p=params(gain=g)
    onset=1.5+delay
    stim=[('dlPFC',onset,onset+2.,.65)]
    none,one,task,both=[simulate(p,events,10.5,n=N,seed=1231)[0]
                        for events in [[],EVENT,stim,EVENT+stim]]
    result={}
    for i,region in [(0,'ACC'),(1,'AMY'),(3,'dlPFC')]:
        avg=lambda x:x[:,round(onset/BIN):round((onset+2.)/BIN),i].mean(1)
        result[region]=dict(direct=mean_ci(avg(both-one)),interaction=mean_ci(avg(both-one-task+none)))
    def occupancy(o):
        return (labels(blocks(o))!=0).mean(1)*9.
    return dict(g=g,delay=delay,signals=result,occupied_s=mean_ci(occupancy(both)-occupancy(one)),
                curve=series(both))


def single(job):
    g,tau=job
    q=params(gain=g,tau=tau)
    o,_=simulate(q,EVENT,10.5,n=N,seed=1231)
    return dict(g=g,tau=tau,metrics=metrics(o),curve=series(o),
                occupied_s=mean_ci((labels(blocks(o))!=0).mean(1)*9.))


if __name__=='__main__':
    save('single',parallel(single,[(0.,5.),(1.,5.),(2.,5.),(4.,5.),(2.,2.5),(2.,10.)],2))
    save('paired',parallel(repeat,[(g,5.,d,N,.00025) for g,d in product([0.,2.],DELAYS)]
           +[(g,t,6.,N,.00025) for g,t in [(1.,5.),(4.,5.),(2.,2.5),(2.,10.)]]
           +[(2.,5.,6.,N,.000125)],3))
    save('reset',parallel(reset,DELAYS,2))
    save('distraction',parallel(distraction,product([0.,2.],[.5,2.]),2))
