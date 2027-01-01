"""Mechanism test at lambda .72: one-coordinate intervention at pulse offset."""
import numpy as np
from scipy.integrate import solve_ivp
from circuit import params, simulate, mean_ci, save, share
from mapping import labels, rhs, parallel

LAM=.72
AMPS=[1.5,3.]
N=256


def relax(x,n,p):
    sol=solve_ivp(lambda _,y:rhs(y,p),[0,n],x,method='DOP853',rtol=1e-10,atol=1e-12)
    assert sol.success
    return sol.y[:,-1]


def exact():
    p=params(LAM)
    x=relax(np.zeros(16),1.,p)
    q=params(LAM)
    states=[]
    for a in AMPS:
        q['P'][1]=p['P'][1]+a
        states.append(relax(x,.5,q))
    rows=[]
    for i,pre in enumerate(states):
        for j in [None,1,9]:
            y=pre.copy()
            if j is not None:
                y[j]=states[1-i][j]
            z=relax(y,6.5,p)
            rows.append(dict(amp=AMPS[i],swap=j,pre=y,end=z,residual=max(abs(rhs(z,p)))))
    return rows


def noisy(factor):
    p=params(LAM,noise=factor)
    samples=[]
    for amp in AMPS:
        o,_=simulate(p,[('AMY',1.,1.5,amp)],8.,n=N,seed=4907,dt=.000125)
        samples.append(np.stack([o[:,150:160,1].mean(1)>.15,o[:,700:800,1].mean(1)>.15]))
    return dict(noise=factor,weak=list(map(share,samples[0])),strong=list(map(share,samples[1])),
                strong_minus_weak=list(map(mean_ci,samples[1].astype(float)-samples[0])))


if __name__=='__main__':
    save('swap',dict(lam=LAM,exact=exact(),noise=parallel(noisy,[.01,.05,.1,.25,.5,1.],2)))
