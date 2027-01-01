"""Access from zero, separately from stability of autonomous fixed points."""
import numpy as np
from scipy.integrate import solve_ivp
from circuit import params, simulate, save, wc
from mapping import rhs, labels


def adaptive(lam, amp, acc=0., ai=0., duration=.5):
    x = np.zeros(16)
    p = params(lam)
    for t,u in [(1.,[0]*3),(duration,[acc,amp,ai]),(6.5,[0]*3)]:
        q = wc.copy(p)
        q['P'][:3] += u
        sol = solve_ivp(lambda _,y:rhs(y,q),[0,t],x,method='DOP853',rtol=1e-10,atol=1e-12)
        if not sol.success:
            raise RuntimeError(sol.message)
        x = sol.y[:,-1]
    return dict(end=x[:8],residual=np.max(abs(rhs(x,p))),state=int(labels(x)))


def boundary(amp):
    lo,hi=.5,1.
    for _ in range(19):
        mid=(lo+hi)/2
        if adaptive(mid,amp)['end'][1]>.15:
            hi=mid
        else:
            lo=mid
    return dict(amp=amp,lo=lo,hi=hi,below=adaptive(lo,amp),above=adaptive(hi,amp))


def sweep():
    # Finite-time endpoint classification. Check for multiple transitions rather
    # than assuming the entire input surface is monotone.
    amps = np.round(np.arange(.6,3.01,.1),2)
    lams = np.round(np.arange(.65,.801,.005),3)
    states = np.empty((len(amps),len(lams)),int)
    for j,l in enumerate(lams):
        for i,a in enumerate(amps):
            _,x=simulate(params(l),[('AMY',1.,1.5,a)],8.,dt=.000125)
            states[i,j] = labels(x[0])
    return dict(lams=lams,amps=amps,states=states)


if __name__=='__main__':
    save('deterministic',dict(boundaries=[boundary(a) for a in (1.5,3.)],
        examples=[dict(lam=l,inputs=[acc,amy,ai],**adaptive(l,amy,acc,ai))
            for l in (.5,1.) for acc,amy,ai in [(0,3,0),(1.5,1.5,0),(1.5,1.5,1.5)]],
        sweep=sweep()))
