"""Eight-region Wilson-Cowan network model of major depressive disorder (MDD).

Re-implemented from the design document "A Wilson-Cowan Network Model of Major Depressive
Disorder" (claude.ai, 9 Nov 2026; copy in ../notes/design-doc.md). Every region X is an
excitatory-inhibitory pair (E_X, I_X):

    tau_E dE/dt = -E + (1 - E) S_E(h_E) + noise,    tau_I dI/dt = -I + (1 - I) S_I(h_I)

h_E collects local recurrence, tonic drive P, long-range projections onto E cells (W) and
stimuli; h_I collects local terms and projections onto I cells (V), which inhibit the target.
Time is in seconds. Activities are dimensionless (0 to 0.5 in practice).
"""

import numpy as np

REGIONS = ["ACC", "AMY", "AI", "dlPFC", "mPFC", "HPC", "MDT", "VS"]
IDX = {r: i for i, r in enumerate(REGIONS)}
N = len(REGIONS)

# (source, target, population reached, healthy weight). "E" excites the target; "I" reaches its
# interneurons and so inhibits it. 36 projections (dlPFC -> HPC has both components).
EDGES = [
    ("AMY", "ACC", "E", 1.0), ("AMY", "AI", "E", 0.6), ("AMY", "MDT", "E", 0.6),
    ("AMY", "VS", "E", 0.6), ("AMY", "mPFC", "E", 0.4), ("AMY", "HPC", "E", 0.4),
    ("ACC", "AMY", "E", 0.6), ("ACC", "mPFC", "E", 0.6), ("ACC", "MDT", "E", 0.5),
    ("ACC", "VS", "E", 0.4), ("ACC", "AI", "E", 0.4),
    ("AI", "ACC", "E", 0.5), ("AI", "AMY", "E", 0.5), ("AI", "dlPFC", "E", 0.6), ("AI", "mPFC", "I", 0.6),
    ("dlPFC", "ACC", "I", 0.9), ("dlPFC", "mPFC", "I", 1.2), ("dlPFC", "AMY", "I", 0.3),
    ("dlPFC", "MDT", "E", 0.4), ("dlPFC", "VS", "E", 0.2), ("dlPFC", "HPC", "E", 0.3), ("dlPFC", "HPC", "I", 0.8),
    ("mPFC", "AMY", "I", 0.7), ("mPFC", "ACC", "E", 0.6), ("mPFC", "VS", "E", 0.5),
    ("mPFC", "MDT", "E", 0.4), ("mPFC", "HPC", "E", 0.2),
    ("HPC", "mPFC", "E", 0.8), ("HPC", "VS", "E", 0.6), ("HPC", "AMY", "E", 0.3), ("HPC", "ACC", "E", 0.4),
    ("MDT", "ACC", "E", 0.6), ("MDT", "mPFC", "E", 0.6), ("MDT", "dlPFC", "E", 0.6), ("MDT", "AI", "E", 0.3),
    ("VS", "MDT", "E", 0.3),
]


def _matrices():
    W, V = np.zeros((N, N)), np.zeros((N, N))
    for src, tgt, onto, w in EDGES:
        (W if onto == "E" else V)[IDX[tgt], IDX[src]] = w
    return W, V


def _vec(d):
    return np.array([d[r] for r in REGIONS], float)


def healthy():
    """Healthy baseline parameters (design doc, Section 4)."""
    W, V = _matrices()
    return dict(
        tau_E=0.010, tau_I=0.020, a_E=1.3, th_E=4.0, a_I=2.0, th_I=3.7,
        c_EE=_vec(dict(ACC=12, AMY=12, AI=12, dlPFC=12, mPFC=12, HPC=12, MDT=6, VS=6)),
        c_EI=10.0, c_IE=8.0, c_II=3.0,
        P=_vec(dict(ACC=0.4, AMY=0.4, AI=0.5, dlPFC=0.8, mPFC=0.7, HPC=0.6, MDT=1.6, VS=1.6)),
        W=W, V=V, G=1.0, sigma=np.full(N, 0.012), g_DA=1.0, dt=0.0005,
    )


def copy(p):
    return {k: (v.copy() if isinstance(v, np.ndarray) else v) for k, v in p.items()}


# The ten MDD changes (design doc, Section 5). Each takes the parameter set and a scale lam in [0, 1]:
# a weight factor f becomes 1 + lam (f - 1) and an additive change d becomes lam d.
def _mul(p, key, tgt, src, f, lam):
    p[key][IDX[tgt], IDX[src]] *= 1 + lam * (f - 1)


def _excitable(region):
    def change(p, lam):
        p["c_EE"][IDX[region]] += 4 * lam
        p["P"][IDX[region]] -= 0.45 * lam
    return change


def _insula(p, lam):
    p["P"][IDX["AI"]] += 0.15 * lam
    _mul(p, "W", "AMY", "AI", 1.3, lam)
    _mul(p, "W", "ACC", "AI", 1.3, lam)


def _dlpfc_hypo(p, lam):
    p["P"][IDX["dlPFC"]] -= 0.25 * lam


def _weak_topdown(p, lam):
    _mul(p, "V", "ACC", "dlPFC", 0.5, lam)
    _mul(p, "V", "mPFC", "dlPFC", 0.6, lam)
    _mul(p, "V", "AMY", "dlPFC", 0.5, lam)
    _mul(p, "W", "HPC", "dlPFC", 0.5, lam)
    _mul(p, "V", "HPC", "dlPFC", 0.5, lam)


def _weak_vmpfc(p, lam):
    _mul(p, "V", "AMY", "mPFC", 0.5, lam)


def _acc_dmn(p, lam):
    _mul(p, "W", "mPFC", "ACC", 1.5, lam)
    _mul(p, "W", "ACC", "mPFC", 1.5, lam)


def _hpc_output(p, lam):
    p["W"][:, IDX["HPC"]] *= 1 + lam * (0.7 - 1)


def _reward(p, lam):
    p["P"][IDX["VS"]] -= 0.2 * lam
    p["g_DA"] *= 1 + lam * (0.5 - 1)


def _thalamic(p, lam):
    _mul(p, "W", "MDT", "AMY", 1.3, lam)
    _mul(p, "W", "ACC", "MDT", 1.3, lam)


CHANGES = {  # key: (label, function)
    "amy_excitability": ("Amygdala excitability", _excitable("AMY")),
    "acc_excitability": ("ACC excitability", _excitable("ACC")),
    "insula_salience": ("Insula salience", _insula),
    "dlpfc_hypo": ("dlPFC hypoactivity", _dlpfc_hypo),
    "weak_topdown": ("Weak top-down control", _weak_topdown),
    "weak_vmpfc": ("Weak ventromedial regulation", _weak_vmpfc),
    "acc_dmn": ("ACC-default mode coupling", _acc_dmn),
    "hpc_output": ("Hippocampal output", _hpc_output),
    "reward": ("Reward blunting", _reward),
    "thalamic": ("Thalamic loop", _thalamic),
}


def mdd(lam=1.0, **switches):
    """Healthy parameters with the MDD changes applied at scale lam. Pass key=False to leave one out."""
    p = healthy()
    for key, (_, change) in CHANGES.items():
        if switches.get(key, True):
            change(p, lam)
    return p


def only(key, lam=1.0):
    """Healthy parameters with a single MDD change."""
    p = healthy()
    CHANGES[key][1](p, lam)
    return p


def S(x, a, th):
    return 1.0 / (1.0 + np.exp(-a * (x - th)))


class Protocol:
    """Stimuli and parameter switches for one simulation.

    pulse(region, t0, t1, amp, pop): a square input to E cells ("E"), I cells ("I"), or the dopamine-scaled
    reward input of VS ("r"). switch(t, p): from time t, use parameter set p.
    """

    def __init__(self, T):
        self.T = T
        self.pulses, self.switches = [], []

    def pulse(self, region, t0, t1, amp, pop="E"):
        self.pulses.append((region, t0, t1, amp, pop))
        return self

    def switch(self, t, p):
        self.switches.append((t, p))
        return self


def simulate(p, proto, n=1, seed=0, record_every=10, noise=True, init=None):
    """Euler-Maruyama integration of n independent noisy trials.

    Noise: sigma * sqrt(dt / 1 ms) * xi added to E each step. E and I are clipped to [0, 1].
    Returns (t, E, I) with E and I of shape (samples, n, 8), sampled every record_every steps.
    """
    rng = np.random.default_rng(seed)
    dt = p["dt"]
    steps = int(round(proto.T / dt))
    uE, uI, r = np.zeros((steps, N)), np.zeros((steps, N)), np.zeros(steps)
    for region, t0, t1, amp, pop in proto.pulses:
        sl = slice(int(round(t0 / dt)), int(round(t1 / dt)))
        if pop == "r":
            r[sl] += amp
        else:
            (uE if pop == "E" else uI)[sl, IDX[region]] += amp
    switch_at = {int(round(t / dt)): q for t, q in proto.switches}
    E = np.zeros((n, N)) if init is None else np.array(init[0], float).copy()
    I = np.zeros((n, N)) if init is None else np.array(init[1], float).copy()
    vs = IDX["VS"]
    samples = steps // record_every
    Er, Ir = np.zeros((samples, n, N)), np.zeros((samples, n, N))
    q = p
    for k in range(steps):
        if k in switch_at:
            q = switch_at[k]
        if k == 0 or k in switch_at:
            kE, kI = dt / q["tau_E"], dt / q["tau_I"]
            WT, VT = q["G"] * q["W"].T, q["G"] * q["V"].T
            amp = q["sigma"] * np.sqrt(dt / 0.001) if noise else 0 * q["sigma"]
        hE = q["c_EE"] * E - q["c_EI"] * I + q["P"] + E @ WT + uE[k]
        hE[:, vs] += q["g_DA"] * r[k]
        hI = q["c_IE"] * E - q["c_II"] * I + E @ VT + uI[k]
        E = E + kE * (-E + (1 - E) * S(hE, q["a_E"], q["th_E"]))
        if noise:
            E = E + amp * rng.standard_normal((n, N))
        I = I + kI * (-I + (1 - I) * S(hI, q["a_I"], q["th_I"]))
        np.clip(E, 0, 1, out=E)
        np.clip(I, 0, 1, out=I)
        if k % record_every == record_every - 1:
            j = k // record_every
            Er[j], Ir[j] = E, I
    t = (np.arange(samples) + 1) * record_every * dt
    return t, Er, Ir


def steady(p, proto=None, T=3.0, init=None):
    """Noise-free state reached after a protocol (default: T seconds with no input)."""
    proto = proto or Protocol(T)
    _, E, I = simulate(p, proto, n=1, noise=False, record_every=int(round(proto.T / p["dt"])), init=init)
    return E[-1, 0], I[-1, 0]


def balloon(z, dt, kappa=0.65, gamma=0.41, tau=0.98, alpha=0.32, rho=0.34, V0=0.02):
    """Balloon-Windkessel BOLD signal (Friston et al., 2000) for activity z of shape (time, ...)."""
    s = np.zeros(z.shape[1:])
    f, v, q = np.ones_like(s), np.ones_like(s), np.ones_like(s)
    k1, k2, k3 = 7 * rho, 2.0, 2 * rho - 0.2
    y = np.zeros_like(z)
    for i in range(z.shape[0]):
        ds = z[i] - kappa * s - gamma * (f - 1)
        df = s
        dv = (f - v ** (1 / alpha)) / tau
        dq = (f * (1 - (1 - rho) ** (1 / f)) / rho - v ** (1 / alpha) * q / v) / tau
        s, f, v, q = s + dt * ds, f + dt * df, v + dt * dv, q + dt * dq
        y[i] = V0 * (k1 * (1 - q) + k2 * (1 - q / v) + k3 * (1 - v))
    return y


def bold(t, E, burn=20.0, stop=None, tr=1.0):
    """BOLD series per trial, sampled every TR between burn and stop and linearly detrended. Shape (scans, n, 8).

    The hemodynamic model always runs from the start of the simulation, so its state is settled at `burn`.
    """
    dt = t[1] - t[0]
    last = None if stop is None else int(round(stop / dt))
    y = balloon(E, dt)[int(round(burn / dt)):last:int(round(tr / dt))]
    x = np.arange(len(y)) - (len(y) - 1) / 2
    slope = np.tensordot(x, y, axes=(0, 0)) / (x ** 2).sum()
    return y - y.mean(axis=0) - x[:, None, None] * slope


def fc(y):
    """Functional connectivity per trial: Pearson correlation between regions' BOLD series."""
    return np.array([np.corrcoef(y[:, i, :].T) for i in range(y.shape[1])])


def fisher_mean(fcs):
    """Mean of correlation matrices through Fisher's z."""
    z = np.arctanh(np.clip(fcs, -0.999, 0.999))
    return np.tanh(z.mean(axis=0))


# ---------------------------------------------------------------- standard probes
EVENT = 1.5      # negative event: amygdala input for 0.5 s
REWARD = 0.8     # reward input r(t) to the ventral striatum for 0.5 s
TASK = 0.65      # task input to dlPFC for 2 s
UP = 0.15        # a region counts as active, and the network as in its negative state, above this level


def event(proto, t0, amp=EVENT):
    return proto.pulse("AMY", t0, t0 + 0.5, amp)


def window(t, E, t0, t1, region):
    """Mean activity of one region between t0 and t1, per trial."""
    return E[(t >= t0) & (t < t1)][:, :, IDX[region]].mean(axis=0)


def persistence(p, n=40, seed=0, amp=EVENT, wait=8.0):
    """Share of trials in which the ACC is still active `wait` seconds after a negative event."""
    proto = event(Protocol(1.5 + wait + 1.0), 1.0, amp)
    t, E, _ = simulate(p, proto, n=n, seed=seed, record_every=40)
    return float((window(t, E, 1.5 + wait, 2.5 + wait, "ACC") > UP).mean())


def reward_response(p, n=40, seed=0, amp=REWARD):
    """Mean rise of ventral striatum activity during a 0.5 s reward input."""
    t, E, _ = simulate(p, Protocol(2.0).pulse("VS", 1.0, 1.5, amp, "r"), n=n, seed=seed)
    return float((window(t, E, 1.2, 1.5, "VS") - window(t, E, 0.2, 1.0, "VS")).mean())


def task_response(p, n=40, seed=0, amp=TASK):
    """Mean rise of dlPFC activity during a 2 s task input."""
    t, E, _ = simulate(p, Protocol(3.5).pulse("dlPFC", 1.0, 3.0, amp), n=n, seed=seed)
    return float((window(t, E, 1.0, 3.0, "dlPFC") - window(t, E, 0.2, 1.0, "dlPFC")).mean())


def negative_state(p, n, seed=0, settle=9.0):
    """Put n trials through a negative event and return (E, I) of those that are in the negative state."""
    proto = event(Protocol(1.5 + settle), 1.0)
    t, E, I = simulate(p, proto, n=n, seed=seed, record_every=40)
    keep = window(t, E, settle, 1.5 + settle, "ACC") > UP
    return E[-1][keep], I[-1][keep]


def node_band(c_EE, drives=np.arange(-3.0, 3.0001, 0.01), T=1.0):
    """Range of constant drive over which one isolated region is bistable (noise-free), or None.

    The drive is stepped up and then down, each time starting from the previous steady state (hysteresis).
    """
    p = healthy()
    kE, kI = p["dt"] / p["tau_E"], p["dt"] / p["tau_I"]
    sweeps = []
    for order in (drives, drives[::-1]):
        E, I, ends = 0.0, 0.0, []
        for drive in order:
            for _ in range(int(T / p["dt"])):
                hE = c_EE * E - p["c_EI"] * I + drive
                hI = p["c_IE"] * E - p["c_II"] * I
                E, I = (E + kE * (-E + (1 - E) * S(hE, p["a_E"], p["th_E"])),
                        I + kI * (-I + (1 - I) * S(hI, p["a_I"], p["th_I"])))
            ends.append(E)
        sweeps.append(np.array(ends))
    both = drives[np.abs(sweeps[1][::-1] - sweeps[0]) > 0.1]
    return [float(both.min()), float(both.max())] if len(both) else None
