"""Equal-integral pulse offsets. Exploratory basin probe at lambda .50."""
import numpy as np
from scipy.integrate import solve_ivp
from circuit import params, wc, save, simulate
from mapping import labels, rhs


def endpoint(amp, ramp, keep_trace=False):
    p=params(.5)
    u=np.array(amp)
    # Both pulses end at t=1.6. Match integrated drive and peak on each channel.
    flat=.5-ramp/2
    x=np.zeros(16)
    traces=[]
    for start,length,level,slope in [(0,1.6-ramp-flat,0,0),(1.6-ramp-flat,flat,1,0),
                                     (1.6-ramp,ramp,1,-1/ramp if ramp else 0),(1.6,6.5,0,0)]:
        if length==0:
            continue
        def drift(t,y):
            q=wc.copy(p)
            q['P'][:3]+=u*(level+slope*t)
            return rhs(y,q)
        sol=solve_ivp(drift,[0,length],x,method='DOP853',rtol=1e-10,atol=1e-12,dense_output=True)
        assert sol.success
        x=sol.y[:,-1]
        ts=np.arange(round(start*1000),round((start+length)*1000))/1000
        ts=ts[(ts>=1.5)&(ts<=1.85)]
        if len(ts) and keep_trace:
            traces.extend(np.column_stack([ts-1.6,level+slope*(ts-start),
                                           sol.sol(ts-start)[[0,1,2,9]].T]))
    return dict(amp=amp,ramp=ramp,final=x[:8],residual=np.max(abs(rhs(x,p))),
                state=int(labels(x)),trace=np.round(traces,7))


if __name__=='__main__':
    entries=[endpoint(u,r,u==[1.5]*3 and r in (0.,.05)) for u in
             [[0.,3.,0.],[1.5,1.5,0.],[1.5]*3] for r in [0.,.01,.02,.025,.05,.1,.2,.4]]
    save('offset',entries)
