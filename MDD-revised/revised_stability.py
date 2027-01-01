"""Noise and adaptation are different ways to change observed persistence."""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import root
from circuit import params, simulate, save, share, mean_ci
from mapping import labels, blocks, rhs, parallel, GAIN


def drift(y,p):
    q=p.copy()
    q['P']=p['P'].copy()
    q['P'][:2]-=p['gain']*y[-1]
    return np.r_[rhs(y[:16],q),(max(y[0],y[1],.05)-.05-y[-1])/p['tau']]


def initial(lam):
    # Continue only the specific ACC + AMY + AI + mPFC solution.
    x=np.r_[[.48,.43,.41,.04,.41,.02,.28,.23],[.3,.25,.25,.01,.25,.01,.1,.03]]
    for l in np.linspace(.5,lam,31):
        x=root(rhs,x,args=(params(l),),tol=1e-11).x
        assert np.max(abs(rhs(x,params(l))))<1e-7
    return np.r_[x,0.]


def inspect(job):
    lam,g=job
    p=params(lam,gain=g)
    x=initial(lam)
    o,y=simulate(p,[],80.,dt=.000125,init=x)
    sol=root(drift,y[0],args=(p,),tol=1e-11)
    r=sol.x
    assert np.max(abs(drift(r,p)))<1e-7 and max(abs(r-y[0]))<1e-4
    h=1e-6
    J=np.stack([(drift(r+d,p)-drift(r-d,p))/(2*h) for d in np.eye(17)*h],axis=1)
    ev=np.linalg.eigvals(J)
    return dict(lam=lam,g=g,start=x,final=r, state=int(labels(r)),residual=max(abs(drift(r,p))),
                leading=max(ev.real),eig=np.column_stack([ev.real,ev.imag]),
                trace=o[0,::50,[0,1,8]].round(6))


def escape(job):
    g,factor=job
    n=128 if factor else 1
    o,_=simulate(params(1.,gain=g,noise=factor),[],9.,n=n,
                seed=5614 if factor else None,init=initial(1.))
    state=labels(blocks(o,0,9))
    return dict(g=g,noise=factor,n=n,final=[share(state[:,-1]==i) for i in range(4)],
                any_s=mean_ci((state>0).cumprod(1).sum(1)/10),
                joint_s=mean_ci((state==3).cumprod(1).sum(1)/10),
                quiet=share((state==0).any(1)))


if __name__=='__main__':
    save('revised_stability',parallel(inspect,[(l,g) for l in (.5,1.) for g in (0.,2.,4.)],2))
    save('escape',parallel(escape,[(g,f) for g in (0.,2.) for f in (0.,.25,.5,.75,1.,1.25)],2))
