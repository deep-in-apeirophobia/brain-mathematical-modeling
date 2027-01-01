"""From neural activity to the scanner signal, and the regression that turns a signal into an activation map.

Balloon-Windkessel model (Buxton et al. 1998; Friston et al. 2000, 2003), one copy per region, driven by the change
z in excitatory activity from rest:

    ds/dt = z - kappa s - gamma (f - 1)                 vasodilatory signal
    df/dt = s                                           blood inflow
    tau dv/dt = f - v^(1/alpha)                         blood volume
    tau dq/dt = f (1 - (1 - rho)^(1/f)) / rho - v^(1/alpha) q / v      deoxyhaemoglobin
    y = V0 [ k1 (1 - q) + k2 (1 - q/v) + k3 (1 - v) ],  k1 = 7 rho, k2 = 2, k3 = 2 rho - 0.2

Parameter values are the priors of Friston et al. 2003 (Table 1): kappa 0.65 /s, gamma 0.41 /s, tau 0.98 s,
alpha 0.32, rho 0.34, V0 0.02. They are hand-set, not fitted.

The regression (glm) is the standard first-level model: each condition's onsets and durations as a boxcar, convolved
with the canonical double-gamma response, plus a constant and slow cosine drifts, fitted by least squares. The same
function is applied to simulated signals here and, in tests, to signals with a known answer. The real maps were made
with the same kind of model in FSL FEAT by Gorgolewski et al. 2017; their models also contain reaction-time and
motion regressors, which a simulation without behaviour or head motion does not need.
"""

import numpy as np
from scipy.stats import gamma as gamma_dist

BW = dict(kappa=0.65, gamma=0.41, tau=0.98, alpha=0.32, rho=0.34, V0=0.02)


def balloon(z, dt=0.1, sub=4, **kw):
    """z: (time, regions) neural drive sampled every dt seconds. Returns BOLD fraction change, same shape."""
    p = {**BW, **kw}
    k1, k2, k3 = 7 * p["rho"], 2.0, 2 * p["rho"] - 0.2
    n = z.shape[1]
    s, f, v, q = np.zeros(n), np.ones(n), np.ones(n), np.ones(n)
    h = dt / sub
    y = np.empty_like(z, dtype=float)
    for t in range(len(z)):
        for _ in range(sub):
            ds = z[t] - p["kappa"] * s - p["gamma"] * (f - 1)
            fv = v ** (1 / p["alpha"])
            dv = (f - fv) / p["tau"]
            dq = (f * (1 - (1 - p["rho"]) ** (1 / f)) / p["rho"] - fv * q / v) / p["tau"]
            s, f, v, q = s + h * ds, np.maximum(f + h * s, 1e-3), np.maximum(v + h * dv, 1e-3), np.maximum(q + h * dq, 1e-3)
        y[t] = p["V0"] * (k1 * (1 - q) + k2 * (1 - q / v) + k3 * (1 - v))
    return y


def canonical_hrf(dt, length=32.0):
    """SPM's double-gamma response: peak near 5 s, undershoot near 15 s, ratio 1/6. Unit sum."""
    t = np.arange(0, length, dt)
    h = gamma_dist.pdf(t, 6) - gamma_dist.pdf(t, 16) / 6
    return h / h.sum()


def boxcar(onsets, durations, n_bins, dt):
    """1 while an event is on. Events shorter than one bin still fill the bin they start in."""
    x = np.zeros(n_bins)
    for o, d in zip(onsets, durations):
        a, b = int(np.floor(o / dt)), int(np.ceil((o + max(d, dt)) / dt))
        x[max(a, 0):min(b, n_bins)] = 1
    return x


def design(conditions, n_scans, tr, dt=0.1, drift_period=128.0):
    """Design matrix. conditions: dict name -> (onsets, durations) in seconds. Columns: conditions, constant, drifts."""
    n_bins = int(round(n_scans * tr / dt))
    h = canonical_hrf(dt)
    pick = (np.arange(n_scans) * tr / dt).astype(int)
    cols = [np.convolve(boxcar(o, d, n_bins, dt), h)[:n_bins][pick] for o, d in conditions.values()]
    t = np.arange(n_scans)
    k = int(np.floor(2 * n_scans * tr / drift_period))
    drifts = [np.cos(np.pi * (t + 0.5) * j / n_scans) for j in range(1, k + 1)]
    X = np.column_stack(cols + [np.ones(n_scans)] + drifts)
    return X, list(conditions)


def glm(y, X):
    """Least-squares betas, shape (columns, regions), for signals y (scans, regions)."""
    return np.linalg.lstsq(X, y, rcond=None)[0]


def simulate_task_map(network, seeds_value, onsets, durations, n_scans, tr, dt_out=0.1, noise=0.0, seed=0,
                      return_series=False):
    """Full pipeline for one condition: event timing -> neural activity -> BOLD -> regression -> activation map.

    The map is the beta of the condition regressor, in percent signal change per unit regressor.
    """
    n_bins = int(round(n_scans * tr / dt_out))
    box = boxcar(onsets, durations, n_bins, dt_out)
    drive = box[:, None] * np.asarray(seeds_value)[None, :]
    E, rest = network.run(drive, out_dt=dt_out, noise=noise, seed=seed)
    bold = 100 * balloon(E - rest, dt=dt_out)
    y = bold[(np.arange(n_scans) * tr / dt_out).astype(int)]
    X, _ = design({"task": (onsets, durations)}, n_scans, tr, dt_out)
    beta = glm(y, X)[0]
    if return_series:
        return beta, dict(t=np.arange(n_bins) * dt_out, box=box, E=E, rest=rest, bold=bold, y=y, X=X)
    return beta
