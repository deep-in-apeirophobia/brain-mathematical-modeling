"""Model 1 (one CSTC loop) and Model 1b (a value loop and a switching loop).

Variables: C cortex, D D1 cells, I D2 cells, T thalamus (time in minutes). The pallidal output G
follows its inputs instantly. Parameter values follow the OCD modelling notes; they are
illustrative and not fitted to data.
"""

import numpy as np
from scipy.optimize import brentq

HEALTHY = dict(tau_C=1.0, tau_D=0.5, tau_I=0.5, tau_T=0.5, k_C=6.0, k=6.0, theta_C=0.4, w_TC=1.2,
               w_CD=1.4, beta=1.0, theta_D=0.7, w_CI=1.2, theta_I=0.6, g0=0.6, w_DG=1.6,
               w_IG=1.0, t0=0.2, w_GT=1.2, w_CT=0.4)
OCD = dict(HEALTHY, beta=1.3)
CUE, RITUAL = 0.5, -0.6            # standard cue and ritual inputs
CUE_MIN, RITUAL_MIN = 2.0, 3.0     # their durations
DT = 0.01


def F(x):
    return 1.0 / (1.0 + np.exp(-x))


def downstream(C, p):
    """Settled D, I, G, T for a cortical level C held fixed."""
    D = F(p["k"] * (p["beta"] * p["w_CD"] * C - p["theta_D"]))
    I = F(p["k"] * (p["w_CI"] * C - p["theta_I"]))
    G = F(p["k"] * (p["g0"] - p["w_DG"] * D + p["w_IG"] * I))
    T = F(p["k"] * (p["t0"] - p["w_GT"] * G + p["w_CT"] * C))
    return D, I, G, T


def return_map(C, p, u=0.0):
    return F(p["k_C"] * (p["w_TC"] * downstream(C, p)[3] + u - p["theta_C"]))


def fixed_points(p, u=0.0, n=4001):
    grid = np.linspace(0.0, 1.0, n)
    gap = return_map(grid, p, u) - grid
    roots = []
    for i in np.nonzero(np.sign(gap[:-1]) * np.sign(gap[1:]) < 0)[0]:
        roots.append(brentq(lambda c: return_map(c, p, u) - c, grid[i], grid[i + 1], xtol=1e-10))
    return roots


def rhs(x, p, u):
    """x = (C, D, I, T) along the first axis, so a batch of people is a 4 x n array."""
    C, D, I, T = x
    G = F(p["k"] * (p["g0"] - p["w_DG"] * D + p["w_IG"] * I))
    return np.array([
        (-C + F(p["k_C"] * (p["w_TC"] * T + u - p["theta_C"]))) / p["tau_C"],
        (-D + F(p["k"] * (p["beta"] * p["w_CD"] * C - p["theta_D"]))) / p["tau_D"],
        (-I + F(p["k"] * (p["w_CI"] * C - p["theta_I"]))) / p["tau_I"],
        (-T + F(p["k"] * (p["t0"] - p["w_GT"] * G + p["w_CT"] * C))) / p["tau_T"],
    ])


def rest_state(p, u=0.0):
    C = fixed_points(p, u)[0]
    D, I, _, T = downstream(C, p)
    return np.array([C, D, I, T])


def jacobian(x, p, u=0.0, h=1e-6):
    J = np.zeros((4, 4))
    for j in range(4):
        d = np.zeros(4)
        d[j] = h
        J[:, j] = (rhs(x + d, p, u) - rhs(x - d, p, u)) / (2 * h)
    return J


def stability(C, p, u=0.0):
    D, I, _, T = downstream(C, p)
    return float(np.max(np.linalg.eigvals(jacobian(np.array([C, D, I, T]), p, u)).real))


def simulate(p, inputs, t_end, x0=None, dt=DT):
    """Euler integration. inputs is a list of (start, stop, u)."""
    n = int(round(t_end / dt))
    t = np.arange(n) * dt
    u = np.zeros(n)
    for start, stop, value in inputs:
        u[(t >= start) & (t < stop)] += value
    xs = np.zeros((4, n))
    xs[:, 0] = rest_state(p) if x0 is None else x0
    for i in range(n - 1):
        xs[:, i + 1] = np.clip(xs[:, i] + dt * rhs(xs[:, i], p, u[i]), 0.0, 1.0)
    G = F(p["k"] * (p["g0"] - p["w_DG"] * xs[1] + p["w_IG"] * xs[2]))
    return t, xs, G, u


def locks(p, strength, minutes=CUE_MIN, wait=25.0):
    """Does a cue of this strength and length leave cortex on the high side after `wait` minutes?"""
    fps = fixed_points(p)
    if len(fps) < 3:
        return False
    x0 = rest_state(p)
    _, xs, _, _ = simulate(p, [(1.0, 1.0 + minutes, strength)], 1.0 + minutes + wait, x0, dt=0.02)
    return xs[0, -1] > fps[1]


def releases(p, strength, minutes=RITUAL_MIN, wait=25.0):
    fps = fixed_points(p)
    C = fps[-1]
    D, I, _, T = downstream(C, p)
    _, xs, _, _ = simulate(p, [(1.0, 1.0 + minutes, -strength)], 1.0 + minutes + wait,
                           np.array([C, D, I, T]), dt=0.02)
    return xs[0, -1] < fps[1]


def bisect(test, lo, hi, tol=5e-4):
    """Smallest value in [lo, hi] where test is True; test must be False at lo, True at hi."""
    if not test(hi):
        return None
    while hi - lo > tol:
        mid = 0.5 * (lo + hi)
        lo, hi = (lo, mid) if test(mid) else (mid, hi)
    return 0.5 * (lo + hi)


def bistable_range(p, lo=-1.0, hi=1.0, n=801):
    """Band of constant input u within which the loop has two stable states."""
    us = np.linspace(lo, hi, n)
    inside = np.array([len(fixed_points(p, u, n=801)) >= 3 for u in us])
    if not inside.any():
        return None
    return float(us[inside].min()), float(us[inside].max())


# ---------------------------------------------------------------- Model 1b: two coupled loops
TWO_HEALTHY = dict(HEALTHY, beta_V=1.0, beta_S=1.0, w_VS=1.0, w_SV=0.8, theta_V=0.4, theta_S=0.6)
TWO_OCD = dict(TWO_HEALTHY, beta_V=1.3, w_SV=0.2)


def rhs_two(x, p, u_V, u_S=0.0):
    """x = (V, D_V, I_V, T_V, S, D_S, I_S, T_S) along the first axis."""
    V, Dv, Iv, Tv, S, Ds, Is, Ts = x
    Gv = F(p["k"] * (p["g0"] - p["w_DG"] * Dv + p["w_IG"] * Iv))
    Gs = F(p["k"] * (p["g0"] - p["w_DG"] * Ds + p["w_IG"] * Is))
    return np.array([
        (-V + F(p["k_C"] * (p["w_TC"] * Tv + u_V - p["w_SV"] * S - p["theta_V"]))) / p["tau_C"],
        (-Dv + F(p["k"] * (p["beta_V"] * p["w_CD"] * V - p["theta_D"]))) / p["tau_D"],
        (-Iv + F(p["k"] * (p["w_CI"] * V - p["theta_I"]))) / p["tau_I"],
        (-Tv + F(p["k"] * (p["t0"] - p["w_GT"] * Gv + p["w_CT"] * V))) / p["tau_T"],
        (-S + F(p["k_C"] * (p["w_TC"] * Ts + p["w_VS"] * V + u_S - p["theta_S"]))) / p["tau_C"],
        (-Ds + F(p["k"] * (p["beta_S"] * p["w_CD"] * S - p["theta_D"]))) / p["tau_D"],
        (-Is + F(p["k"] * (p["w_CI"] * S - p["theta_I"]))) / p["tau_I"],
        (-Ts + F(p["k"] * (p["t0"] - p["w_GT"] * Gs + p["w_CT"] * S))) / p["tau_T"],
    ])


def settle_two(p, x0=None, t_end=200.0, dt=0.02, inputs=()):
    x = np.full(8, 0.05) if x0 is None else np.array(x0, float)
    n = int(round(t_end / dt))
    for i in range(n):
        t = i * dt
        u = sum(v for a, b, v in inputs if a <= t < b)
        x = np.clip(x + dt * rhs_two(x, p, u), 0.0, 1.0)
    return x


def simulate_two(p, inputs, t_end, dt=DT):
    n = int(round(t_end / dt))
    t = np.arange(n) * dt
    u = np.zeros(n)
    for start, stop, value in inputs:
        u[(t >= start) & (t < stop)] += value
    xs = np.zeros((8, n))
    xs[:, 0] = settle_two(p)
    for i in range(n - 1):
        xs[:, i + 1] = np.clip(xs[:, i] + dt * rhs_two(xs[:, i], p, u[i]), 0.0, 1.0)
    return t, xs, u
