"""Can reduced local inhibition imitate stronger recurrence in synthetic trials?"""
from itertools import product
import numpy as np
from circuit import params, simulate, mean_ci, save
from mapping import labels, blocks, EVENT, GAIN, parallel

N=192
TOLERANCE=np.array([.005,.03,.10,.5,.04])
REF=(16.,10.,-.05)


def model(theta):
    c,d,p=theta
    return params(gain=GAIN,recurrent=c,inhibition=d,tonic=p)


def signatures(theta,n=48,seed=1602):
    p=model(theta)
    o,_=simulate(p,EVENT,10.5,n=n,seed=seed)
    sham,_=simulate(p,[],10.5,n=n,seed=seed)
    s=labels(blocks(o))
    return np.array([o[:,50:100,:2].mean(),o[:,130:150,1].mean(),(s[:,:10]==3).any(1).mean(),
                     (s>0).mean()*9.,(labels(blocks(sham))>0).mean()])


def withheld(theta):
    p=model(theta)
    t2=[('AMY',7.,7.5,1.5)]
    task=[('dlPFC',2.,4.,.65)]
    def run(events):
        o,_=simulate(p,events,10.5,n=N,seed=8882)
        return o[:,700:900,1].mean(1),(labels(blocks(o))>0).mean(1)*9.
    a,_=run([])
    b,dwell=run(EVENT)
    c,_=run(t2)
    d,_=run(EVENT+t2)
    _,distracted=run(EVENT+task)
    return np.array([d-b-c+a,distracted-dwell])


if __name__=='__main__':
    grid=list(product([12.],np.arange(0.,10.1,1.),[-.20,-.10,-.05,0.,.10,.20,.30,.40]))
    train=parallel(signatures,[REF,*grid],3)
    scores=np.sum(((np.array(train[1:])-train[0])/TOLERANCE)**2,axis=1)
    best=grid[int(scores.argmin())]
    new=[signatures(th,N,7992) for th in [REF,best]]
    a,b=parallel(withheld,[REF,best],2)
    save('rivals',dict(tolerance=TOLERANCE,reference=REF,training=train[0],best=best,
         grid=[dict(theta=k,score=v,summary=t) for k,v,t in zip(grid,scores,train[1:])],
         replication=new,heldout=[list(map(mean_ci,v)) for v in [a,b,b-a]]))
