"""Finite-state slow processes and their map to the original fast circuit."""
from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path
import sys

import numpy as np
from scipy.integrate import solve_ivp
from scipy.signal import find_peaks
from scipy.special import comb

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT.parent / 'bpd' / 'simulations'))
import model_b as original  # noqa: E402


def stationary(a):
    """Unique invariant distribution for each irreducible chain used here."""
    n = len(a)
    pi = np.linalg.solve(np.eye(n) - a.T + 1, np.ones(n))
    if pi.min() < -1e-10 or not np.allclose(pi @ a, pi):
        raise ValueError('invalid transition matrix')
    return np.maximum(pi, 0) / pi.sum()


def recovery(rho, n=6):
    """K out of n independent active switches. E[K'-n/2|K]=rho*(K-n/2)."""
    def binomial(k, p):
        i = np.arange(k + 1)
        return comb(k, i) * p**i * (1 - p)**(k - i)

    a = np.array([np.convolve(binomial(k, (1+rho)/2),
                              binomial(n-k, (1-rho)/2)) for k in range(n+1)])
    return a, np.linspace(0, 1, n+1)


def spells(scale, shape, cap=14):
    """Alternating discrete Weibull spells. Constant final hazard beyond cap."""
    age = np.arange(cap)
    a = np.zeros((2*cap, 2*cap))
    for high in (0, 1):
        lam = scale * (2-high)
        stay = np.exp((age/lam)**shape - ((age+1)/lam)**shape)
        i = high*cap + age
        a[i, (1-high)*cap] = 1-stay
        a[i, high*cap + np.minimum(age+1, cap-1)] = stay
    return a, np.repeat([0.15, 0.85], cap)


@lru_cache(maxsize=1)
def orbit():
    """Noise-free limit cycle from the unchanged Model B RHS, near one sample/day."""
    b = original
    land = b.Landscape(b.BD)
    t = np.arange(600, 1000, .05)
    sol = solve_ivp(lambda _, x: b.slow_rhs(x, b.BD, land, xi=0),
                    [0, 1000], np.zeros(3), t_eval=t, max_step=.5,
                    rtol=1e-7, atol=1e-9)
    if not sol.success:
        raise RuntimeError(sol.message)
    m, _, s = sol.y
    peaks = find_peaks(m, prominence=.05)[0]
    start, end = peaks[-2:]
    period = t[end] - t[start]
    sample = np.linspace(t[start], t[end], round(period), endpoint=False)
    reward = np.interp(sample, t, m)
    return period, np.interp(sample, t, s), (reward-reward.min()) / np.ptp(reward)


@dataclass
class Process:
    d: np.ndarray
    m: np.ndarray
    drives: np.ndarray
    rates: np.ndarray
    pi: np.ndarray
    index: np.ndarray
    mass: np.ndarray
    z: np.ndarray

    def advance(self, p, h=1):
        for _ in range(h):
            p = self.d.T @ p @ self.m
        return p

    def compress(self, p):
        """Sum probabilities of states having identical drives."""
        if self.mass.size == self.index.size:
            return p.reshape(len(p), -1)
        flat = p.reshape(len(p), -1)
        return np.stack([flat[:, self.index == j].sum(1)
                         for j in range(len(self.mass))], axis=1)

    def simulate(self, people, days, seed):
        """Draw stationary independent paths using two uniform shocks/day."""
        rng = np.random.default_rng(seed)
        u = rng.random((days, 2, people))
        paths = []
        for j, a in enumerate((self.d, self.m)):
            cdf = a.cumsum(1)
            cdf[:, -1] = 1
            path = np.empty((days, people), int)
            initial = stationary(a).cumsum()
            initial[-1] = 1
            path[0] = np.searchsorted(initial, u[0, j])
            for t in range(1, days):
                path[t] = (u[t, j, :, None] > cdf[path[t-1]]).sum(1)
            paths.append(path.T)
        return self.index.reshape(self.pi.shape)[tuple(paths)]


def process(family, speed=None, shape=1., direct=False, original_brake=False, cap=14):
    """Factorized slow transitions, with joint fast-circuit outputs."""
    if family in ('phase', 'hybrid'):
        _, s, m = orbit()
        am = np.roll(np.eye(len(m)), 1, axis=1)
        ad, pressure = (recovery(speed) if family == 'hybrid'
                        else (np.ones((1, 1)), np.zeros(1)))
        d = s + (1-s) * pressure[:, None]
    else:
        if family == 'recovery':
            ad, levels = recovery(speed)
        elif family == 'spells':
            ad, levels = spells(speed, shape, cap)
        else:
            raise ValueError(family)
        am, d, m = ad, levels[:, None], levels
    drives = np.stack(np.broadcast_arrays(d, m), -1).reshape(-1, 2)
    pi = np.outer(stationary(ad), stationary(am))
    # Keep natural order for distinct states. Only spells have tied drive pairs.
    if family == 'spells':
        drives, index = np.unique(drives, axis=0, return_inverse=True)
        index = index.ravel()
    else:
        index = np.arange(len(drives))
    mass = np.bincount(index, weights=pi.ravel())
    if direct:
        rates = drives
    elif original_brake:
        rates = full_brake()(drives)
    else:
        from circuit import readout
        rates = readout(drives)
    centered = rates - mass @ rates
    sd = np.sqrt(mass @ centered**2)
    if np.any(sd < 1e-8):
        raise ValueError('degenerate observation channel')
    return Process(ad, am, drives, rates, pi, index, mass, centered/sd)


@lru_cache(maxsize=1)
def full_brake():
    from circuit import Readout, params
    return Readout(params(1.), n=7)  # recovery inputs lie exactly on this grid
