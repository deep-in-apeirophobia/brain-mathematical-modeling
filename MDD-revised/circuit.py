"""Eight-region Wilson–Cowan model with an optional activity-dependent brake."""
import ctypes as ct
from functools import lru_cache
import json
from pathlib import Path
import subprocess
import sys
import tempfile

import numpy as np

HERE = Path(__file__).resolve().parent
ORIGINAL = HERE.parent / 'mdd' / 'simulations'
sys.path.insert(0, str(ORIGINAL))
import wc_mdd as wc  # authoritative weights, ordering and demonstration path

BIN = .01
DT = .00025
OUT = HERE / 'results'


def params(lam=1., *, tonic=None, recurrent=None, reward=None, reward_tonic=None,
           inhibition=10., noise=1., gain=0., tau=5.):
    """Override axes in physical input units after applying the original path."""
    p = wc.mdd(lam)
    if tonic is not None:
        p['P'][:2] = tonic
    if recurrent is not None:
        p['c_EE'][:2] = recurrent
    if reward is not None:
        p['g_DA'] = reward
    if reward_tonic is not None:
        p['P'][7] = reward_tonic
    p['sigma'] *= noise
    p['inhibition'] = np.full(8, p['c_EI'])
    p['inhibition'][:2] = inhibition
    p.update(gain=gain, tau=tau)
    return p


def vector(p):
    return np.r_[p['P'], p['c_EE'], p['sigma'], p['inhibition'], p['gain'], p['tau']]


@lru_cache
def kernel():
    with tempfile.TemporaryDirectory() as d:
        so = Path(d) / 'wc.so'
        subprocess.run(['cc', '-shared', '-fPIC', '-O3', '-fno-math-errno',
                        str(HERE / 'kernel.c'), '-lm', '-o', str(so)], check=True)
        fn = ct.CDLL(str(so)).integrate
        fn.argtypes = [ct.c_int]*4 + [ct.c_double] + [ct.c_void_p]*8
        fn.restype = None
        return fn


def ticks(t, dt):
    n = round(t / dt)
    if n < 0 or abs(n * dt - t) > 1e-8:
        raise ValueError(f'{t} is off the {dt} s grid')
    return n


def simulate(p, pulses, duration, n=1, seed=None, dt=DT, fine=None, init=None,
             interval=BIN, increments=None):
    """Return post-update bin means [trial,bin,E1..E8,a] and final [E,I,a].

    Pulses are (region, start, stop, input). 'reward' is VS input via g_DA.
    seed=None runs the drift alone. Same seed, duration and fine step pair paths.
    """
    bins, steps = ticks(duration, interval), ticks(interval, dt)
    sub = ticks(dt, fine or dt)
    if min(n, bins, steps, sub, p['tau']) <= 0:
        raise ValueError('positive lengths required')
    stim = np.zeros((bins*steps, 8))
    for region, start, stop, amp in pulses:
        if not (0 <= start < stop <= duration+1e-9):
            raise ValueError('pulse outside simulation')
        j = 7 if region == 'reward' else wc.IDX[region]
        stim[ticks(start, dt):ticks(stop, dt), j] += amp * (p['g_DA'] if region == 'reward' else 1)
    x = np.zeros((n, 17))
    if init is not None:
        x[:] = init
    out = np.zeros((n, bins, 9))
    end = np.empty_like(x)
    par = vector(p)
    w, v = [np.ascontiguousarray(p['G']*p[key], dtype=float) for key in ('W','V')]
    if par.shape != (34,) or w.shape != (8,8) or v.shape != (8,8):
        raise ValueError('expected eight-region model')
    rng = np.random.default_rng(seed) if seed is not None else None
    size = bins*steps*sub*8
    block = max(1, 2000000//size)
    if increments is not None:
        increments = np.ascontiguousarray(increments, dtype=float).reshape(n, size)
    for i in range(0,n,block):
        m = min(n-i, block)
        z = (increments[i:i+m] if increments is not None else
             rng.standard_normal(m*size) if rng else None)
        arrays = (par,w,v,stim,x[i:],z,out[i:],end[i:])
        kernel()(m,bins,steps,sub,dt,*(a.ctypes.data if a is not None else None for a in arrays))
    return out, end


def save(name, value):
    OUT.mkdir(exist_ok=True)
    (OUT / f'{name}.json').write_text(json.dumps(value, indent=2, allow_nan=False,
        default=lambda x: x.tolist())+'\n')


def share(mask):
    """Binomial Wilson interval. A missing denominator stays missing."""
    n = len(mask)
    if n == 0:
        return dict(n=0, count=0, p=None, lo=None, hi=None)
    k = int(np.sum(mask))
    p = k / n
    z = 1.959964
    c = (p+z*z/(2*n))/(1+z*z/n)
    w = z*np.sqrt(p*(1-p)/n+z*z/(4*n*n))/(1+z*z/n)
    return dict(n=n, count=k, p=p, lo=max(0.,c-w), hi=min(1.,c+w))


def mean_ci(x):
    if not len(x):
        return None
    m = np.mean(x)
    w = 1.96*np.std(np.asarray(x,dtype=float), ddof=1)/np.sqrt(len(x)) if len(x)>1 else None
    return dict(n=len(x), mean=m, halfwidth=w)
