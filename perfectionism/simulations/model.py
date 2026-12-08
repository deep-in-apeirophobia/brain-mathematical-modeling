"""The SPEC.md ratchet, with no fitted psychological mechanisms.

All standards are PRE-task standards. Fixed gain means stationary fluctuations,
not almost-sure convergence to a point. Analytic formulas describe the zero-drift
fixed point (the small-gain limit).
"""

import numpy as np
from scipy.optimize import brentq
from scipy.special import ndtr


def expectile(tau):
    """Standard-normal expectile: tau E[(Z-e)+] = (1-tau) E[(e-Z)+]."""
    def scalar(q):
        if not 0 < q < 1:
            raise ValueError("tau must lie strictly between zero and one")
        def drift(e):
            phi = np.exp(-e * e / 2) / np.sqrt(2 * np.pi)
            return q * (phi - e * ndtr(-e)) - (1 - q) * (phi + e * ndtr(e))
        return brentq(drift, -10, 10, xtol=1e-13)
    x = np.asarray(tau)
    return scalar(float(x)) if x.ndim == 0 else np.array([scalar(q) for q in x.flat]).reshape(x.shape)


def success_rate(tau):
    return ndtr(-expectile(tau))


def equilibrium_mood(tau, lam):
    p = success_rate(tau)
    return p - np.asarray(lam) * (1 - p)


def ratchet(noise, tau, gain=0.04, mu=0.0, sigma=1.0, initial=None):
    """Vectorized people, sequential tasks. noise has shape (tasks, people)."""
    noise = np.asarray(noise)
    tasks, people = noise.shape
    mu = np.broadcast_to(np.asarray(mu), (tasks,))
    tau = np.broadcast_to(np.asarray(tau), (people,))
    s = np.broadcast_to(mu[0] if initial is None else initial, (people,)).copy().astype(float)
    standards = np.empty_like(noise)
    successes = np.empty(noise.shape, dtype=bool)
    for t in range(tasks):
        standards[t] = s
        error = mu[t] + sigma * noise[t] - s
        ok = error >= 0
        successes[t] = ok
        s += gain * np.where(ok, tau, 1 - tau) * error
    return standards, successes


def avoidance(noise, tau, lam, cost=0.8, gain=0.04, eta=0.03,
              prior=40.0, initial_s=None, initial_p=None, initial_m=0.0):
    """Attempt iff p_hat-lambda(1-p_hat)>-cost.

    p_hat is the running success fraction with `prior` initial pseudo-tasks.
    Avoidance freezes BOTH standard and success belief. We explicitly use -cost
    as the avoidance outcome for mood; SPEC.md leaves that bookkeeping open.
    tau and lam may have shape (tasks, people) for interventions.
    """
    tasks, people = noise.shape
    taus = np.broadcast_to(tau, (tasks, people))
    lams = np.broadcast_to(lam, (tasks, people))
    s = np.broadcast_to(expectile(taus[0]) if initial_s is None else initial_s, (people,)).copy().astype(float)
    p = np.broadcast_to(success_rate(taus[0]) if initial_p is None else initial_p, (people,)).copy().astype(float)
    count = np.full(people, prior, dtype=float)
    mood = np.broadcast_to(initial_m, (people,)).copy().astype(float)
    history = {k: np.empty((tasks, people)) for k in ("standard", "belief", "mood", "attempt")}
    for t in range(tasks):
        attempt = p - lams[t] * (1 - p) > -cost
        history["standard"][t] = s
        history["belief"][t] = p
        history["attempt"][t] = attempt
        error = noise[t] - s
        ok = error >= 0
        s += attempt * gain * np.where(ok, taus[t], 1 - taus[t]) * error
        count += attempt
        p += attempt * (ok - p) / count
        outcome = np.where(attempt, np.where(ok, 1.0, -lams[t]), -cost)
        mood += eta * (outcome - mood)
        history["mood"][t] = mood
    return history


def correlation(x, y, control=None):
    if control is not None:
        design = np.column_stack([np.ones(len(x)), control])
        x = x - design @ np.linalg.lstsq(design, x, rcond=None)[0]
        y = y - design @ np.linalg.lstsq(design, y, rcond=None)[0]
    return float(np.corrcoef(x, y)[0, 1])
