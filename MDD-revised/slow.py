"""Exploratory session-to-session feedback test. No clinical time calibration."""
import numpy as np
from circuit import params, simulate, mean_ci, save
from mapping import GAIN, EVENT, blocks, labels, parallel

Z=np.round(np.arange(-.2,.201,.025),3)
RHO=.7
ALPHA=.12
N=192


def assay(z):
    p=params(gain=GAIN)
    p['P'][0]+=z
    o,_=simulate(p,EVENT,10.5,n=N,seed=6887)
    s=labels(blocks(o))
    return (s>0).mean(1)


def slopes(b):
    # Central secant over ±.05 and maximum one-sided secant anchored at 0.
    m=len(Z)//2
    rate=(b[...,m+2]-b[...,m-2])/.1
    change=b-b[...,m,None]
    ratios=change[...,Z!=0]/Z[Z!=0]
    return np.stack((rate,ratios.max(-1)),axis=-1)


def trajectory(b,alpha):
    z=.15
    values=[]
    base=np.interp(0.,Z,b)
    for _ in range(31):
        if not (Z[0]<=z<=Z[-1]):
            raise ValueError('outside sampled drive range')
        v=np.interp(z,Z,b)
        values.append([z,v])
        z=RHO*z+alpha*(v-base)
    return values


def analyze(x):
    b=x.mean(1)
    rng=np.random.default_rng(907)
    weights=rng.multinomial(N,np.ones(N)/N,size=2000)/N
    samples=weights@x.T
    slopes_mc=slopes(samples)
    bands=np.quantile(RHO+ALPHA*slopes_mc,[.025,.975],axis=0)
    return dict(n=N,z=Z,occupancy=[mean_ci(r) for r in x],rho=RHO,alpha=ALPHA,
            multipliers=RHO+ALPHA*slopes(b),bands=bands,
            feedback=trajectory(b,ALPHA),passive=trajectory(b,0.),
            root_residual=(RHO-1)*Z+ALPHA*(b-b[len(Z)//2]))


if __name__=='__main__':
    save('slow',analyze(np.array(parallel(assay,Z,2))))
