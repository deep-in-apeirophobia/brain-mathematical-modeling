"""Model B: a ten-population rate circuit (seconds) driven by a three-variable slow layer (days).

Re-implemented from the equations and parameter tables of the design document
(notes/hub-model-doc.md, section "Model B"). The original Python files were not available.

Fast circuit: tau_r dr_k/dt = -r_k + F(I_k), F(x) = 1 / (1 + exp(-4 (x - 0.5))).
Slow layer:   tau_m dm/dt = -m + g (VTA*(m, s) - VTA_0) - a + xi
              tau_a da/dt = k_a m - a
              tau_s ds/dt = sigmoid(w_s s - theta_s - w_ms m + stress) - s
              xi: Ornstein-Uhlenbeck life events (tau_xi, sigma_xi).
VTA*(m, s) is the fixed point of the fast circuit with m and s held constant.
"""

from dataclasses import dataclass, replace

import numpy as np

POPS = ["Amy", "HR", "HV", "HI", "VS", "AI", "SG", "HIP", "TH", "VTA"]
IDX = {p: i for i, p in enumerate(POPS)}
N = len(POPS)
# Regions as seen by fMRI: the hub is one region made of three pools.
REGIONS = ["Amy", "Hub", "VS", "AI", "SG", "HIP", "TH", "VTA"]


@dataclass(frozen=True)
class Params:
    # biases
    b_Amy: float = 0.05
    b_HR: float = 0.30
    b_HV: float = 0.0
    b_HI: float = -0.25
    b_VS: float = 0.0
    b_AI: float = 0.15
    b_SG: float = -0.15
    b_HIP: float = 0.35
    b_TH: float = 0.30
    b_VTA: float = 0.10
    # hub weights
    w_reg: float = 1.5
    w_AH: float = 1.3
    w_VH: float = 0.8
    w_inh: float = 1.4
    w_EI: float = 0.8
    # sgACC weights
    w_SA: float = 0.45
    w_SI: float = 0.9
    w_SV: float = 0.5
    w_SD: float = 0.6
    w_SS: float = 0.35
    # gains and volumes
    kappa: float = 1.5
    g_AI: float = 1.0
    v_H: float = 1.0
    v_T: float = 1.0
    # slow layer
    g: float = 0.5
    tau_m: float = 3.0
    tau_a: float = 15.0
    tau_s: float = 4.0
    k_a: float = 2.0
    w_s: float = 5.5
    theta_s: float = 4.0
    w_ms: float = 6.0
    stress: float = 0.0
    tau_xi: float = 10.0
    sigma_xi: float = 0.12


HEALTHY = Params()
BD = Params(b_VTA=0.16, g_AI=1.3, v_H=0.977, v_T=0.985, g=1.6)

TAU_R = 0.02  # s; the document gives "milliseconds" without a value


def F(x):
    return 1.0 / (1.0 + np.exp(-4.0 * (x - 0.5)))


def inputs(r, p, m, s, ext=None):
    """Input currents I_k for rates r (..., N). m, s and ext broadcast against r[..., 0]."""
    Amy, HR, HV, HI, VS, AI, SG, HIP, TH, VTA = (r[..., i] for i in range(N))
    lam = 1.0 + p.kappa * VTA
    I = np.empty_like(r)
    I[..., 0] = p.b_Amy + 0.35 * AI + p.w_SA * SG + 0.15 * p.v_H * HIP - p.w_reg * HR
    I[..., 1] = p.b_HR + p.w_AH * Amy + 0.3 * AI + 0.3 * p.v_T * TH + 0.15 * p.v_H * HIP - p.w_inh * HI
    I[..., 2] = p.b_HV + p.v_T * p.w_VH * lam * VS + 0.3 * AI + 0.3 * p.v_T * TH + 0.1 * Amy - p.w_inh * HI
    I[..., 3] = p.b_HI + p.w_EI * (HR + HV) + p.w_SI * SG
    I[..., 4] = p.b_VS + lam * (0.25 * HV + 0.25 * p.v_H * HIP) + 0.15 * AI - p.w_SV * SG
    I[..., 5] = p.b_AI + p.g_AI * (0.3 * Amy + 0.25 * VS)
    I[..., 6] = p.b_SG + 0.8 * s + 0.35 * Amy + 0.25 * p.v_H * HIP + p.w_SS * SG
    I[..., 7] = p.b_HIP + 0.15 * Amy
    I[..., 8] = p.b_TH + 0.25 * (HR + HV)
    I[..., 9] = p.b_VTA + m + 0.5 * np.sqrt(np.clip(p.v_H * HIP * p.v_T * TH, 0, None)) - p.w_SD * SG
    if ext is not None:
        I = I + ext
    return I


def fixed_point(p, m=0.0, s=0.0, ext=None, r0=None, tol=1e-10, max_iter=20000):
    """Fixed point of the fast circuit by relaxation (Euler, dt = 0.2 tau_r). Vectorised over m, s."""
    m, s = np.broadcast_arrays(np.asarray(m, float), np.asarray(s, float))
    r = np.full(m.shape + (N,), 0.3) if r0 is None else np.array(r0, float)
    for _ in range(max_iter):
        dr = F(inputs(r, p, m, s, ext)) - r
        r = r + 0.2 * dr
        if np.max(np.abs(dr)) < tol:
            break
    return r


def regions(r):
    """Population rates (..., N) to fMRI regions (..., 8); hub = HR + HV + 0.3 HI."""
    hub = r[..., 1] + r[..., 2] + 0.3 * r[..., 3]
    cols = [r[..., 0], hub, r[..., 4], r[..., 5], r[..., 6], r[..., 7], r[..., 8], r[..., 9]]
    return np.stack(cols, axis=-1)


# ------------------------------------------------------------------ slow layer
M_GRID = np.linspace(-2.0, 2.0, 161)
S_GRID = np.linspace(0.0, 1.0, 41)


class Landscape:
    """VTA*(m, s) and SG*(m, s) tabulated on a grid for one parameter set."""

    def __init__(self, p):
        mm, ss = np.meshgrid(M_GRID, S_GRID, indexing="ij")
        r = fixed_point(p, mm, ss)
        self.p = p
        self.r = r
        self.vta0 = float(fixed_point(p, 0.0, 0.0)[IDX["VTA"]])

    def at(self, m, s, k=None):
        """Bilinear interpolation of the fixed point at (m, s); population k, or all populations."""
        m, s = np.asarray(m, float), np.asarray(s, float)
        fm = (np.clip(m, M_GRID[0], M_GRID[-1]) - M_GRID[0]) / (M_GRID[1] - M_GRID[0])
        fs = (np.clip(s, S_GRID[0], S_GRID[-1]) - S_GRID[0]) / (S_GRID[1] - S_GRID[0])
        i = np.minimum(fm.astype(int), len(M_GRID) - 2)
        j = np.minimum(fs.astype(int), len(S_GRID) - 2)
        u, v = fm - i, fs - j
        z = self.r if k is None else self.r[..., k]
        if k is None:
            u, v = u[..., None], v[..., None]
        return ((1 - u) * (1 - v) * z[i, j] + u * (1 - v) * z[i + 1, j]
                + (1 - u) * v * z[i, j + 1] + u * v * z[i + 1, j + 1])

    def vta_at(self, m, s):
        return self.at(m, s, IDX["VTA"])


_HEALTHY_REF = None


def healthy_ref():
    """VTA* and SG* of the healthy circuit at m = s = 0 (mood index reference)."""
    global _HEALTHY_REF
    if _HEALTHY_REF is None:
        r = fixed_point(HEALTHY, 0.0, 0.0)
        _HEALTHY_REF = (float(r[IDX["VTA"]]), float(r[IDX["SG"]]))
    return _HEALTHY_REF


def slow_rhs(x, p, land, xi=0.0):
    m, a, s = x
    vta = float(land.vta_at(m, s))
    dm = (-m + p.g * (vta - land.vta0) - a + xi) / p.tau_m
    da = (p.k_a * m - a) / p.tau_a
    ds = (1.0 / (1.0 + np.exp(-(p.w_s * s - p.theta_s - p.w_ms * m + p.stress))) - s) / p.tau_s
    return np.array([dm, da, ds])


def simulate_course(p, days=730.0, dt=0.05, seed=0, land=None, x0=(0.0, 0.0, 0.0), burn=60.0):
    """Euler-Maruyama integration of the slow layer. Returns a dict of daily-resolution arrays."""
    land = land or Landscape(p)
    rng = np.random.default_rng(seed)
    n_burn, n = int(burn / dt), int(days / dt)
    m, a, s = x0
    xi = 0.0
    out = np.empty((n, 4))
    k_xi = np.sqrt(2.0 / p.tau_xi) * p.sigma_xi * np.sqrt(dt)
    for i in range(-n_burn, n):
        vta = float(land.vta_at(m, s))
        dm = (-m + p.g * (vta - land.vta0) - a + xi) / p.tau_m
        da = (p.k_a * m - a) / p.tau_a
        ds = (1.0 / (1.0 + np.exp(-(p.w_s * s - p.theta_s - p.w_ms * m + p.stress))) - s) / p.tau_s
        xi += -xi / p.tau_xi * dt + k_xi * rng.standard_normal()
        m, a, s = m + dt * dm, a + dt * da, min(max(s + dt * ds, 0.0), 1.0)
        if i >= 0:
            out[i] = (m, a, s, xi)
    t = np.arange(n) * dt
    m, a, s, xi = out.T
    vta = land.vta_at(m, s)
    sg = land.at(m, s, IDX["SG"])
    vta_h, sg_h = healthy_ref()
    mood = (vta - vta_h) / 0.3 - (sg - sg_h) / 0.6
    return {"t": t, "m": m, "a": a, "s": s, "xi": xi, "vta": vta, "sg": sg, "mood": mood,
            "state": classify(m, s), "dt": dt}


def classify(m, s):
    """0 euthymic, 1 manic, 2 depressed."""
    st = np.zeros(np.shape(m), int)
    st[(s <= 0.5) & (m > 0.35)] = 1
    st[s > 0.5] = 2
    return st


STATE_NAMES = ["euthymic", "manic", "depressed"]


def episodes(state, dt, min_days=0.0):
    """List of (kind, start_day, length_days) for manic (1) and depressed (2) runs."""
    out = []
    i, n = 0, len(state)
    while i < n:
        k = state[i]
        j = i
        while j < n and state[j] == k:
            j += 1
        if k > 0 and (j - i) * dt >= min_days:
            out.append((int(k), i * dt, (j - i) * dt))
        i = j
    return out


def course_stats(course, min_days=0.0):
    st, dt = course["state"], course["dt"]
    years = len(st) * dt / 365.0
    ep = episodes(st, dt, min_days)
    man = [e[2] for e in ep if e[0] == 1]
    dep = [e[2] for e in ep if e[0] == 2]
    return {"manic": float(np.mean(st == 1)), "depressed": float(np.mean(st == 2)),
            "episodes_per_year": len(ep) / years,
            "manic_len": float(np.mean(man)) if man else 0.0,
            "depressed_len": float(np.mean(dep)) if dep else 0.0}


# ------------------------------------------------------------------ fast simulations with noise
def hrf(dt, length=30.0):
    """Canonical double-gamma haemodynamic response (SPM shape), unit sum."""
    from scipy.stats import gamma
    t = np.arange(0, length, dt)
    h = gamma.pdf(t, 6) - gamma.pdf(t, 16) / 6.0
    return h / h.sum()


def run_fast(p, m, s, seconds, ext_fn=None, sigma=0.05, dt=0.002, seed=0, r0=None, record_dt=0.1):
    """Noisy fast circuit for one or many (m, s) at once. Returns rates sampled every record_dt s.

    m, s: arrays of shape (B,). ext_fn(t) -> (N,) or (B, N) external input, or None.
    Noise: additive white noise on each rate, sigma * sqrt(dt / tau_r) per step.
    """
    m, s = np.atleast_1d(np.asarray(m, float)), np.atleast_1d(np.asarray(s, float))
    B = m.shape[0]
    rng = np.random.default_rng(seed)
    r = fixed_point(p, m, s) if r0 is None else r0.copy()
    n = int(round(seconds / dt))
    every = int(round(record_dt / dt))
    out = np.empty((n // every, B, N))
    k = sigma * np.sqrt(dt / TAU_R)
    for i in range(n):
        ext = ext_fn(i * dt) if ext_fn is not None else None
        r = r + dt / TAU_R * (F(inputs(r, p, m, s, ext)) - r) + k * rng.standard_normal((B, N))
        if (i + 1) % every == 0:
            out[(i + 1) // every - 1] = r
    return out


def bold(rates, record_dt=0.1, tr=2.0):
    """BOLD per region: rates (T, B, N) -> regions convolved with the HRF and sampled at TR."""
    reg = regions(rates)
    h = hrf(record_dt)
    from scipy.signal import fftconvolve
    y = fftconvolve(reg, h[:, None, None], axes=0)[: reg.shape[0]]
    step = int(round(tr / record_dt))
    return y[::step]


def with_params(p, **kw):
    return replace(p, **kw)
