"""Wilson–Cowan excitatory–inhibitory population model with a catecholamine gain G.

    tau_E dE/dt = -E + S_E(w_EE E - w_EI I + P(t)) + noise
    tau_I dI/dt = -I + S_I(w_IE E - w_II I + Q(t)) + noise

    S(x) = 1 / (1 + exp(-G a (x - theta))) - 1 / (1 + exp(G a theta))

The sigmoid is the Wilson & Cowan (1972) form, shifted so S(0) = 0. G multiplies its
slope around the threshold theta, the "neural gain" of Servan-Schreiber et al. (1990)
and Hauser et al. (2016). G = 1 is the reference (control) circuit.

Time is in milliseconds. Noise is additive on the rates (finite-size fluctuations of
the population), so it does not pass through the sigmoid and is not scaled by G.
"""

from dataclasses import dataclass, replace

import numpy as np
from scipy.optimize import fsolve


@dataclass(frozen=True)
class WCParams:
    tau_E: float = 10.0
    tau_I: float = 20.0
    a_E: float = 1.2
    theta_E: float = 2.8
    a_I: float = 1.0
    theta_I: float = 4.0
    w_EE: float = 9.0
    w_EI: float = 4.0
    w_IE: float = 13.0
    w_II: float = 11.0
    G: float = 1.0

    def with_(self, **kw):
        return replace(self, **kw)


# Bistable set: a quiescent state and a persistent "up" state (working memory).
BISTABLE = WCParams()
# Oscillatory set: a single unstable focus surrounded by a limit cycle when P = 0.8.
OSCILLATORY = WCParams(w_EE=6.4, w_EI=4.8, w_IE=6.0, w_II=1.2)


def sigmoid(x, a, theta, G=1.0):
    return 1.0 / (1.0 + np.exp(-G * a * (x - theta))) - 1.0 / (1.0 + np.exp(G * a * theta))


def dsigmoid(x, a, theta, G=1.0):
    s = 1.0 / (1.0 + np.exp(-G * a * (x - theta)))
    return G * a * s * (1.0 - s)


def sigmoid_inv(y, a, theta, G=1.0):
    """Inverse of `sigmoid`, used to draw the E-nullcline as I(E)."""
    y0 = 1.0 / (1.0 + np.exp(G * a * theta))
    return theta - np.log(1.0 / (y + y0) - 1.0) / (G * a)


def rhs(E, I, p: WCParams, P=0.0, Q=0.0):
    dE = (-E + sigmoid(p.w_EE * E - p.w_EI * I + P, p.a_E, p.theta_E, p.G)) / p.tau_E
    dI = (-I + sigmoid(p.w_IE * E - p.w_II * I + Q, p.a_I, p.theta_I, p.G)) / p.tau_I
    return dE, dI


def nullclines(p: WCParams, P=0.0, Q=0.0, n=400):
    """E-nullcline as I(E) and I-nullcline as E(I), both on their valid ranges."""
    ymax_E = 1.0 - 1.0 / (1.0 + np.exp(p.G * p.a_E * p.theta_E))
    E = np.linspace(1e-4, ymax_E - 1e-4, n)
    I_of_E = (p.w_EE * E + P - sigmoid_inv(E, p.a_E, p.theta_E, p.G)) / p.w_EI
    ymax_I = 1.0 - 1.0 / (1.0 + np.exp(p.G * p.a_I * p.theta_I))
    I = np.linspace(1e-4, ymax_I - 1e-4, n)
    E_of_I = (p.w_II * I - Q + sigmoid_inv(I, p.a_I, p.theta_I, p.G)) / p.w_IE
    return (E, I_of_E), (E_of_I, I)


def jacobian(E, I, p: WCParams, P=0.0, Q=0.0):
    sE = dsigmoid(p.w_EE * E - p.w_EI * I + P, p.a_E, p.theta_E, p.G)
    sI = dsigmoid(p.w_IE * E - p.w_II * I + Q, p.a_I, p.theta_I, p.G)
    return np.array([
        [(-1 + p.w_EE * sE) / p.tau_E, -p.w_EI * sE / p.tau_E],
        [p.w_IE * sI / p.tau_I, (-1 - p.w_II * sI) / p.tau_I],
    ])


def fixed_points(p: WCParams, P=0.0, Q=0.0):
    """All fixed points in [0,1]^2, sorted by E, with their stability class."""
    found = []
    f = lambda z: rhs(z[0], z[1], p, P, Q)
    for e0 in np.linspace(0, 1, 41):
        for i0 in np.linspace(0, 1, 11):
            z, _, ier, _ = fsolve(f, [e0, i0], full_output=True)
            if ier != 1 or np.max(np.abs(f(z))) > 1e-10:
                continue
            if not any(np.allclose(z, q, atol=1e-5) for q, _ in found):
                ev = np.linalg.eigvals(jacobian(z[0], z[1], p, P, Q))
                if np.all(ev.real < 0):
                    kind = "stable"
                elif np.all(ev.real > 0):
                    kind = "unstable"
                else:
                    kind = "saddle"
                found.append((z, kind))
    return sorted(found, key=lambda t: t[0][0])


def simulate(p: WCParams, T, n=1, dt=0.5, P=None, Q=None, sigma=0.0, E0=0.0, I0=0.0,
             seed=0, record_every=None):
    """Euler–Maruyama integration of n independent copies.

    P, Q: callables t -> input (scalar or array of length n), or None for zero.
    sigma: SD of the rate noise, scaled so its effect is independent of dt and tau.
    Returns (t, E, I) recorded every `record_every` steps (default: only the final state).
    """
    rng = np.random.default_rng(seed)
    E = np.full(n, E0, dtype=float)
    I = np.full(n, I0, dtype=float)
    steps = int(round(T / dt))
    ts, Es, Is = [], [], []
    qE = sigma * np.sqrt(dt / p.tau_E)
    qI = sigma * np.sqrt(dt / p.tau_I)
    for k in range(steps):
        t = k * dt
        if record_every and k % record_every == 0:
            ts.append(t); Es.append(E.copy()); Is.append(I.copy())
        Pt = 0.0 if P is None else P(t)
        Qt = 0.0 if Q is None else Q(t)
        dE, dI = rhs(E, I, p, Pt, Qt)
        E = E + dt * dE
        I = I + dt * dI
        if sigma:
            E += qE * rng.standard_normal(n)
            I += qI * rng.standard_normal(n)
    if record_every:
        return np.array(ts), np.array(Es), np.array(Is)
    return np.array([steps * dt]), E[None], I[None]
