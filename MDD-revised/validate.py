"""Independent 16D check of solved equilibria, using the original vector field."""
import csv
import json
import numpy as np
from scipy.optimize import root
from circuit import HERE, params, save
from mapping import rhs
from swap import relax

STABILITY=HERE/'stability/results'


def check(lam,name,seed):
    p=params(lam)
    x=root(rhs,seed,args=(p,),tol=1e-11).x
    assert np.max(abs(rhs(x,p)))<1e-8
    # Complex-step derivatives avoid subtracting two almost equal vectors.
    J=np.stack([rhs(x+1j*d*1e-20,p).imag/1e-20 for d in np.eye(16)],axis=1)
    ev=np.linalg.eigvals(J)
    return dict(lam=lam,label=name,x=x,residual=max(abs(rhs(x,p))),leading=max(ev.real),
                euler_radius=[max(abs(1+ev*h)) for h in (.0005,.00025,.000125,.0000625)],
                errors=[max(abs(relax(np.maximum(x+d,0),6.,p)-x)) for d in [-.002,.002]])


def independently():
    high=np.r_[[.48,.43,.41,.04,.41,.02,.28,.23],[.3,.25,.25,.01,.25,.01,.1,.03]]
    rows=[check(.5,'rest',np.zeros(16)),check(.5,'high',high)]
    x=rows[-1]['x']
    for l in np.linspace(.5,.26,25):
        x=root(rhs,x,args=(params(l),),tol=1e-11).x
    rows.append(check(.26,'high',x))
    small=np.r_[[.42,.37,.39,.044,.065,.019,.22,.175],[.15,.12,.13,.001,.002,.001,.02,.01]]
    rows.append(check(.07,'early island',small))
    return rows


def crosscheck():
    data=list(csv.DictReader((STABILITY/'equilibria_lambda_050.csv').open()))
    p=params(.5)
    states=np.array([[float(r[k]) for k in r if k.startswith(('E_','I_'))] for r in data])
    eig=[]
    for x in states:
        J=np.array([rhs(x+1j*d*1e-20,p).imag/1e-20 for d in np.eye(16)]).T
        eig.append(max(np.linalg.eigvals(J).real))
    assert np.all((np.array(eig)<0)==[int(r['stable']) for r in data])
    assert len(np.unique(np.round(states,6),axis=0))==len(data)
    return dict(n=len(data),stable=sum(np.array(eig)<0),max_residual=max(max(abs(rhs(x,p))) for x in states),
                max_leading_error=max(abs(np.array(eig)-[float(r['max_real']) for r in data])))


if __name__=='__main__':
    save('validate',dict(checks=independently(),audit=crosscheck()))
