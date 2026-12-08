"""Model 6: three large-scale networks and the alarm of one intrusive thought.

D default mode, S salience, E central executive, A alarm (time in seconds). D, S and E are firing-rate
equations; A is a logistic equation. Every variable is clipped to [0, 1] after each step.
Parameter values are illustrative and not fitted to data.

Everything is written for arrays: a state has shape (4, people) and any parameter may be an array
of length `people`, so a parameter grid or a group of subjects is one integration.
"""

import numpy as np
from scipy.optimize import brentq
from scipy.special import gammaln

HEALTHY = dict(tau=1.0, tau_A=4.0, b_D=2.0, b_S=-3.0, b_E=-3.0, w_AD=4.0, w_ED=5.0, w_SD=3.0,
               w_DE=1.0, gamma=8.0, c_SE=10.0, eta=5.0, zeta=0.8, kappa=8.0)
OCD = dict(HEALTHY, gamma=11.0, c_SE=3.0)
OCD_REST = dict(OCD, w_SD=1.5)     # the third change, needed for the resting-state pattern
HANDOVER_ONLY = dict(HEALTHY, c_SE=3.0)

INTRUSION, INTRUSION_S, ONSET = 2.0, 2.0, 10.0
RITUAL_RELIEF, RITUAL_SD, RITUAL_S = 1.1, 0.5, 3.0
RITUAL_S_LEVEL, RITUAL_WAIT = 0.45, 6.0      # a ritual starts when S > 0.45 has held for 6 s
RESOLVED = 0.05
DT = 0.02


def F(x):
    return 1.0 / (1.0 + np.exp(-x))


def rhs(x, p, i=0.0, r=0.0, xi=(0.0, 0.0, 0.0)):
    D, S, E, A = x
    return np.array([
        (-D + F(p["b_D"] + p["w_AD"] * A - p["w_ED"] * E - p["w_SD"] * S + xi[0])) / p["tau"],
        (-S + F(p["b_S"] + p["gamma"] * A + xi[1])) / p["tau"],
        (-E + F(p["b_E"] + p["c_SE"] * S - p["w_DE"] * D + xi[2])) / p["tau"],
        (-A + (p["eta"] * S + p["zeta"] * D) * A * (1 - A) - p["kappa"] * E * A
         + i * D - r * A) / p["tau_A"],
    ])


def rest_state(p, people=1):
    x = np.tile(np.array([[0.8], [0.05], [0.1], [0.0]]), (1, people))
    for _ in range(3000):                  # 60 s without noise
        x = np.clip(x + DT * rhs(x, p), 0.0, 1.0)
    return x


def integrate(p, t_end, people=1, dt=DT, sigma=0.0, rng=None, onset=ONSET, intrusion=INTRUSION,
              intrusion_s=INTRUSION_S, rate=None, rituals=False, relief=RITUAL_RELIEF, relief_sd=0.0,
              ritual_s=RITUAL_S, x0=None, every=1):
    """Euler (noise-free) or Euler-Maruyama integration of `people` runs.

    One scheduled intrusion, or Poisson intrusions at `rate` per second. Rituals follow the rule in
    the header. Returns t, xs (4 x people x samples), r (people x samples), and ritual start times
    as a list of (person, time).
    """
    rng = np.random.default_rng() if rng is None else rng
    n = int(round(t_end / dt))
    x = rest_state(p, people) if x0 is None else np.array(x0, float)
    keep = np.arange(0, n, every)
    xs = np.zeros((4, people, keep.size))
    rs = np.zeros((people, keep.size))
    above, left, r_now = np.zeros(people), np.zeros(people), np.zeros(people)
    i_left = np.zeros(people)
    starts = []
    scale = sigma / np.sqrt(dt)
    relief = np.broadcast_to(relief, (people,))
    slot = 0
    for k in range(n):
        t = k * dt
        if k % every == 0:
            xs[:, :, slot] = x
            rs[:, slot] = r_now
            slot += 1
        if rate is None:
            i = intrusion if onset <= t < onset + intrusion_s else 0.0
        else:
            i_left = np.where(rng.random(people) < rate * dt, intrusion_s, i_left)
            i = np.where(i_left > 0, intrusion, 0.0)
            i_left = i_left - dt
        if rituals:
            free = left <= 0
            r_now = np.where(free, 0.0, r_now)
            above = np.where(free & (x[1] > RITUAL_S_LEVEL), above + dt, 0.0)
            begin = np.nonzero(above >= RITUAL_WAIT)[0]
            if begin.size:
                draw = relief[begin] if relief_sd == 0 else \
                    np.maximum(0.0, rng.normal(relief[begin], relief_sd))
                r_now[begin] = draw
                left[begin] = ritual_s
                above[begin] = 0.0
                starts.extend((int(b), t) for b in begin)
            left = left - dt
        xi = 0.0 if sigma == 0 else scale * rng.standard_normal((3, people))
        x = np.clip(x + dt * rhs(x, p, i, r_now, xi if sigma else (0.0, 0.0, 0.0)), 0.0, 1.0)
    return keep * dt, xs, rs, starts


def resolution_time(t, A, onset=ONSET, after=12.0, limit=110.0):
    """Seconds from intrusion onset until the alarm first falls below 0.05 after `after`."""
    below = (A < RESOLVED) & (t > after)
    hit = below.any(axis=-1)
    return np.where(hit, t[np.argmax(below, axis=-1)] - onset, limit)


def settled_networks(A, p):
    """D*, S*, E* with the alarm held at A (scalar or array)."""
    A = np.asarray(A, float)
    S = F(p["b_S"] + p["gamma"] * A)
    D, E = np.full(A.shape, 0.8), np.full(A.shape, 0.05)
    for _ in range(2000):
        D_new = F(p["b_D"] + p["w_AD"] * A - p["w_ED"] * E - p["w_SD"] * S)
        E_new = F(p["b_E"] + p["c_SE"] * S - p["w_DE"] * D)
        step = max(np.abs(D_new - D).max(), np.abs(E_new - E).max())
        D, E = D + 0.5 * (D_new - D), E + 0.5 * (E_new - E)
        if step < 1e-11:
            break
    return D, S, E


def alarm_rate(A, p):
    """tau_A dA/dt with the networks settled, split into build-up and removal."""
    D, S, E = settled_networks(A, p)
    return (p["eta"] * S + p["zeta"] * D) * A * (1 - A), (1 + p["kappa"] * E) * A


def steady_states(p, n=1500):
    """Nonzero alarm levels where build-up equals removal."""
    grid = np.linspace(1e-3, 0.999, n)
    build, remove = alarm_rate(grid, p)
    gap = build - remove
    out = []
    for j in np.nonzero(np.sign(gap[:-1]) * np.sign(gap[1:]) < 0)[0]:
        out.append(brentq(lambda a: float(np.subtract(*alarm_rate(a, p))), grid[j], grid[j + 1],
                          xtol=1e-8))
    return out


def full_state(A, p):
    D, S, E = settled_networks(A, p)
    return np.array([float(D), float(S), float(E), float(A)])


def eigenvalues(x, p, h=1e-6):
    x = np.asarray(x, float)
    J = np.zeros((4, 4))
    for j in range(4):
        d = np.zeros(4)
        d[j] = h
        J[:, j] = (rhs(x + d, p) - rhs(x - d, p)) / (2 * h)
    return np.linalg.eigvals(J)


def growth_rate(x, p):
    return float(eigenvalues(x, p).real.max())


def stuck_states(p):
    """Steady states with a nonzero alarm that are stable in the full four-variable model."""
    return [a for a in steady_states(p) if growth_rate(full_state(a, p), p) < 0]


def has_trap(p):
    return len(stuck_states(p)) > 0


def stuck_state(p):
    return full_state(stuck_states(p)[-1], p)


def gets_stuck(p, strength, seconds=INTRUSION_S, t_end=200.0):
    states = stuck_states(p)
    if not states:
        return False
    _, xs, _, _ = integrate(p, t_end, intrusion=strength, intrusion_s=seconds)
    return bool(xs[3, 0, -1] > 0.5 * states[-1])


def release_after(p, relief, x0, seconds=RITUAL_S, wait=500.0):
    """Start a ritual from state x0 (no intrusion); does the alarm end at rest?"""
    x = np.array(x0, float).reshape(4, -1)
    n1, n2 = int(round(seconds / DT)), int(round(wait / DT))
    for k in range(n1 + n2):
        x = np.clip(x + DT * rhs(x, p, 0.0, relief if k < n1 else 0.0), 0.0, 1.0)
    return bool(x[3, 0] < RESOLVED)


def release_batch(p, relief, x0, seconds=RITUAL_S, wait=500.0, dt=DT):
    """release_after for many starting states and ritual strengths at once."""
    x = np.array(x0, float)
    n1, n2 = int(round(seconds / dt)), int(round(wait / dt))
    for k in range(n1 + n2):
        x = np.clip(x + dt * rhs(x, p, 0.0, relief if k < n1 else 0.0), 0.0, 1.0)
    return x[3] < RESOLVED


def weakest_release(p, x0, lo=0.05, hi=4.0, rounds=12):
    """Weakest 3-s ritual that releases, for each column of x0."""
    lo, hi = np.full(x0.shape[1], lo), np.full(x0.shape[1], hi)
    for _ in range(rounds):
        mid = 0.5 * (lo + hi)
        ok = release_batch(p, mid, x0)
        lo, hi = np.where(ok, lo, mid), np.where(ok, mid, hi)
    return 0.5 * (lo + hi)


def persists(p, people=1, t_end=400.0, dt=0.05, tail=60.0):
    """Does an alarm survive with no input, from any of three starting alarms?

    This covers a stable state and a sustained oscillation alike. A fixed-point test alone misses
    the oscillation, which appears when the stuck state loses stability in a Hopf bifurcation.
    """
    starts = (0.3, 0.5, 0.8)
    result = np.zeros(people, bool)
    for a in starts:
        x = np.tile(np.array([[0.5], [0.8], [0.2], [a]]), (1, people))
        n, keep = int(round(t_end / dt)), int(round(tail / dt))
        peak = np.zeros(people)
        for k in range(n):
            x = np.clip(x + dt * rhs(x, p), 0.0, 1.0)
            if k >= n - keep:
                peak = np.maximum(peak, x[3])
        result |= peak > RESOLVED
    return result if people > 1 else bool(result[0])


def bisect(test, lo, hi, tol=1e-3):
    """Smallest value in [lo, hi] where test is True; test must be False at lo, True at hi."""
    if not test(hi):
        return None
    while hi - lo > tol:
        mid = 0.5 * (lo + hi)
        lo, hi = (lo, mid) if test(mid) else (mid, hi)
    return 0.5 * (lo + hi)


def hrf(dt, length=30.0):
    """Double-gamma haemodynamic response, peak near 5 s, undershoot near 15 s, summing to 1."""
    u = np.arange(dt, length + dt / 2, dt)
    h = np.exp(5 * np.log(u) - u - gammaln(6)) - np.exp(15 * np.log(u) - u - gammaln(16)) / 6
    return h / h.sum()


def to_bold(signal, dt):
    """Convolve along the last axis, keeping the original length."""
    h = hrf(dt)
    n = signal.shape[-1]
    return np.apply_along_axis(lambda s: np.convolve(s, h)[:n], -1, signal)
