"""Eight-region Wilson-Cowan network model of anxiety disorder.

Built like the MDD model (../../mdd/simulations/wc_mdd.py): every region X is an excitatory-inhibitory
pair (E_X, I_X),

    tau_E,X dE/dt = -E + (1 - E) S_E(h_E) + noise,    tau_I dI/dt = -I + (1 - I) S_I(h_I)

h_E collects local recurrence, tonic drive P, long-range projections onto E cells (W) and stimuli;
h_I collects local terms and projections onto I cells (V), which inhibit the target. Two additions
separate phasic fear from sustained anxiety: the central amygdala (CeA) has a slow adaptation current,
and the BNST integrates its input slowly (tau_E = 0.3 s). The dlPFC and the executive network are left
out. Time is in seconds. Activities are dimensionless.

All parameters are hand-set. No patient data have been fitted.
"""

import numpy as np

REGIONS = ["BLA", "CeA", "BNST", "AI", "dACC", "vmPFC", "HPC", "LC"]
IDX = {r: i for i, r in enumerate(REGIONS)}
N = len(REGIONS)

# (source, target, population reached, healthy weight). "E" excites the target; "I" reaches its
# interneurons and so inhibits it. Numbers in the comments refer to the interaction table of the
# research document (notes/anxiety-doc.md, section 2).
EDGES = [
    # amygdala and extended amygdala
    ("BLA", "CeA", "E", 1.0),      # 8: BLA to CeA
    ("BLA", "BNST", "E", 0.4),     # BLA to BNST (Kim et al. 2013)
    ("BLA", "dACC", "E", 0.6),     # 4: amygdala-dACC loop
    ("BLA", "vmPFC", "E", 0.4),    # BLA to infralimbic/vmPFC
    ("BLA", "HPC", "E", 0.4),      # 7: BLA to ventral hippocampus (anxiogenic)
    ("CeA", "BNST", "E", 0.6),     # 9: CRF from CeA turns fear into sustained anxiety
    ("CeA", "LC", "E", 0.8),       # CeA CRF to locus coeruleus
    ("BNST", "LC", "E", 0.5),      # BNST to locus coeruleus
    ("BNST", "AI", "E", 0.3),      # BNST to insula (interoceptive arousal)
    # salience network
    ("AI", "dACC", "E", 0.5),      # 5: insula-dACC
    ("AI", "BLA", "E", 0.4),       # 6: insula to amygdala
    ("AI", "BNST", "E", 0.8),      # 6: insula to BNST (uncertainty)
    ("AI", "vmPFC", "I", 1.0),     # salience suppression of the default network
    ("dACC", "AI", "E", 0.4),      # 5
    ("dACC", "BLA", "E", 0.5),     # 4: aversive amplification
    ("dACC", "BNST", "E", 0.3),    # prelimbic/dmPFC to BNST
    # default mode and memory
    ("vmPFC", "CeA", "I", 0.9),    # 3: safety and extinction signal through intercalated cells
    ("vmPFC", "BLA", "I", 0.4),    # 3
    ("vmPFC", "BNST", "I", 0.4),   # infralimbic to BNST
    ("vmPFC", "HPC", "E", 0.2),    # 2
    ("HPC", "vmPFC", "E", 0.8),    # 2: context to vmPFC
    ("HPC", "BLA", "E", 0.3),      # 7: context to amygdala
    ("HPC", "BNST", "E", 0.3),     # ventral subiculum to BNST
    # arousal
    ("LC", "BLA", "E", 0.5),       # 10: noradrenaline on BLA
    ("LC", "AI", "E", 0.3),        # noradrenergic arousal of insula
    ("LC", "dACC", "E", 0.3),      # noradrenergic arousal of dACC
]


def _matrices():
    W, V = np.zeros((N, N)), np.zeros((N, N))
    for src, tgt, onto, w in EDGES:
        (W if onto == "E" else V)[IDX[tgt], IDX[src]] = w
    return W, V


def _vec(d):
    return np.array([d[r] for r in REGIONS], float)


def healthy():
    """Healthy baseline parameters."""
    W, V = _matrices()
    return dict(
        tau_E=_vec(dict(BLA=0.010, CeA=0.010, BNST=0.300, AI=0.010, dACC=0.010, vmPFC=0.010, HPC=0.010,
                        LC=0.010)),
        tau_I=0.020, a_E=1.3, th_E=4.0, a_I=2.0, th_I=3.7,
        c_EE=_vec(dict(BLA=12, CeA=8, BNST=10, AI=10, dACC=10, vmPFC=10, HPC=10, LC=6)),
        c_EI=np.full(N, 10.0), c_IE=8.0, c_II=3.0,
        P=_vec(dict(BLA=0.50, CeA=1.30, BNST=1.00, AI=1.00, dACC=1.00, vmPFC=1.65, HPC=1.00, LC=1.60)),
        W=W, V=V, sigma=np.full(N, 0.012),
        # input gain of each region: scales long-range and external input onto its E cells (treatments)
        gain=np.ones(N),
        # CeA adaptation: tau_a da/dt = E_CeA - a, subtracted from h_E of CeA with gain gamma
        tau_a=1.5, gamma=1.5,
        dt=0.001,
    )


def copy(p):
    return {k: (v.copy() if isinstance(v, np.ndarray) else v) for k, v in p.items()}


# ---------------------------------------------------------------- anxiety changes
# Each takes the parameter set and a scale lam in [0, 1]: a weight factor f becomes 1 + lam (f - 1)
# and an additive change d becomes lam d.
def _mul(p, key, tgt, src, f, lam):
    p[key][IDX[tgt], IDX[src]] *= 1 + lam * (f - 1)


def _bla(p, lam):
    p["P"][IDX["BLA"]] += 0.2 * lam


def _bnst(p, lam):
    p["c_EE"][IDX["BNST"]] += 2 * lam
    p["P"][IDX["BNST"]] -= 0.35 * lam
    _mul(p, "W", "BNST", "CeA", 1.5, lam)


def _insula(p, lam):
    p["P"][IDX["AI"]] += 0.15 * lam
    _mul(p, "W", "BLA", "AI", 1.3, lam)
    _mul(p, "W", "BNST", "AI", 1.3, lam)


def _dacc(p, lam):
    _mul(p, "W", "BLA", "dACC", 1.3, lam)
    _mul(p, "W", "dACC", "BLA", 1.3, lam)


def _vmpfc(p, lam):
    _mul(p, "V", "CeA", "vmPFC", 0.6, lam)
    _mul(p, "V", "BLA", "vmPFC", 0.6, lam)
    _mul(p, "V", "BNST", "vmPFC", 0.6, lam)
    p["P"][IDX["vmPFC"]] -= 0.15 * lam


def _hpc(p, lam):
    _mul(p, "W", "vmPFC", "HPC", 0.7, lam)


def _lc(p, lam):
    p["P"][IDX["LC"]] += 0.3 * lam


CHANGES = {  # key: (label, function)
    "bla": ("BLA excitability", _bla),
    "bnst": ("BNST sensitisation", _bnst),
    "insula": ("Insula gain", _insula),
    "dacc": ("dACC-amygdala coupling", _dacc),
    "vmpfc": ("Weak vmPFC brake", _vmpfc),
    "hpc": ("Hippocampal context", _hpc),
    "lc": ("Noradrenergic tone", _lc),
}


def anxiety(lam=1.0, **switches):
    """Healthy parameters with the anxiety changes applied at scale lam. Pass key=False to leave one out."""
    p = healthy()
    for key, (_, change) in CHANGES.items():
        if switches.get(key, True):
            change(p, lam)
    return p


# The slow layer (Simulation 6) moves two groups of changes separately: threat sensitisation x acts on
# the limbic changes, and regulatory loss y on the vmPFC and hippocampal changes.
LIMBIC = ("bla", "bnst", "insula", "dacc", "lc")
REGULATORY = ("vmpfc", "hpc")


def anxiety_xy(x, y):
    """Healthy parameters with the limbic changes at scale x and the regulatory changes at scale y."""
    p = healthy()
    for key, (_, change) in CHANGES.items():
        change(p, x if key in LIMBIC else y)
    return p


def only(key, lam=1.0):
    """Healthy parameters with a single anxiety change."""
    p = healthy()
    CHANGES[key][1](p, lam)
    return p


def S(x, a, th):
    return 1.0 / (1.0 + np.exp(-a * (x - th)))


class Protocol:
    """Stimuli for one simulation. pulse(region, t0, t1, amp, pop): a square input to the E cells ("E")
    or I cells ("I") of a region."""

    def __init__(self, T):
        self.T = T
        self.pulses = []

    def pulse(self, region, t0, t1, amp, pop="E"):
        self.pulses.append((region, t0, t1, amp, pop))
        return self


def _stack(ps, n):
    """Stack parameter sets into per-trial arrays: each set gets n trials."""
    B = len(ps) * n
    rep = lambda key: np.repeat(np.array([np.broadcast_to(q[key], (N,)) for q in ps], float), n, axis=0)
    st = dict(tau_E=rep("tau_E"), c_EE=rep("c_EE"), c_EI=rep("c_EI"), P=rep("P"), sigma=rep("sigma"),
              gain=rep("gain"))
    st["W"] = np.repeat(np.array([q["W"] for q in ps]), n, axis=0)
    st["V"] = np.repeat(np.array([q["V"] for q in ps]), n, axis=0)
    for key in ("tau_I", "a_E", "th_E", "a_I", "th_I", "c_IE", "c_II", "tau_a", "gamma", "dt"):
        vals = {float(q[key]) for q in ps}
        assert len(vals) == 1, f"{key} must be shared across stacked parameter sets"
        st[key] = vals.pop()
    st["gamma_vec"] = np.repeat(np.array([float(q["gamma"]) for q in ps]), n)
    return st, B


def simulate(ps, proto, n=1, seed=0, record_every=10, noise=True, init=None, extra=None):
    """Euler-Maruyama integration of n noisy trials for each parameter set in ps (a dict or a list).

    Noise: sigma * sqrt(dt / 1 ms) * sqrt(10 ms / tau_E) * xi is added to E each step, so every region has
    the same stationary noise as a 10 ms region. E and I are clipped to [0, 1].
    extra(k, E) may return an additional input to E cells at step k (shape (B, 8)), for closed-loop protocols.
    Returns (t, E, I) with E and I of shape (samples, B, 8), B = len(ps) * n.
    """
    if isinstance(ps, dict):
        ps = [ps]
    q, B = _stack(ps, n)
    rng = np.random.default_rng(seed)
    dt = q["dt"]
    steps = int(round(proto.T / dt))
    uE, uI = np.zeros((steps, N)), np.zeros((steps, N))
    for region, t0, t1, amp, pop in proto.pulses:
        sl = slice(int(round(t0 / dt)), int(round(t1 / dt)))
        (uE if pop == "E" else uI)[sl, IDX[region]] += amp
    E = np.zeros((B, N)) if init is None else np.array(init[0], float).copy()
    I = np.zeros((B, N)) if init is None else np.array(init[1], float).copy()
    a = np.zeros(B) if init is None or len(init) < 3 else np.array(init[2], float).copy()
    kE, kI, ka = dt / q["tau_E"], dt / q["tau_I"], dt / q["tau_a"]
    amp = q["sigma"] * np.sqrt(dt / 0.001) * np.sqrt(0.010 / q["tau_E"]) if noise else None
    W, V = q["W"], q["V"]
    ce = IDX["CeA"]
    samples = steps // record_every
    Er, Ir = np.zeros((samples, B, N)), np.zeros((samples, B, N))
    for k in range(steps):
        inp = np.einsum("bij,bj->bi", W, E) + uE[k]
        if extra is not None:
            inp = inp + extra(k, E)
        hE = q["c_EE"] * E - q["c_EI"] * I + q["P"] + q["gain"] * inp
        hE[:, ce] -= q["gamma_vec"] * a
        hI = q["c_IE"] * E - q["c_II"] * I + np.einsum("bij,bj->bi", V, E) + uI[k]
        E = E + kE * (-E + (1 - E) * S(hE, q["a_E"], q["th_E"]))
        if noise:
            E = E + amp * rng.standard_normal((B, N))
        I = I + kI * (-I + (1 - I) * S(hI, q["a_I"], q["th_I"]))
        a = a + ka * (E[:, ce] - a)
        np.clip(E, 0, 1, out=E)
        np.clip(I, 0, 1, out=I)
        if k % record_every == record_every - 1:
            j = k // record_every
            Er[j], Ir[j] = E, I
    t = (np.arange(samples) + 1) * record_every * dt
    return t, Er, Ir


def steady(p, T=5.0):
    """Noise-free resting state of one parameter set."""
    _, E, I = simulate(p, Protocol(T), n=1, noise=False, record_every=int(round(T / p["dt"])))
    return E[-1, 0], I[-1, 0]


# ---------------------------------------------------------------- haemodynamics
def balloon(z, dt, kappa=0.65, gamma=0.41, tau=0.98, alpha=0.32, rho=0.34, V0=0.02):
    """Balloon-Windkessel BOLD signal (Friston et al., 2000) for activity z of shape (time, ...)."""
    s = np.zeros(z.shape[1:])
    f, v, qq = np.ones_like(s), np.ones_like(s), np.ones_like(s)
    k1, k2, k3 = 7 * rho, 2.0, 2 * rho - 0.2
    y = np.zeros_like(z)
    for i in range(z.shape[0]):
        ds = z[i] - kappa * s - gamma * (f - 1)
        df = s
        dv = (f - v ** (1 / alpha)) / tau
        dq = (f * (1 - (1 - rho) ** (1 / f)) / rho - v ** (1 / alpha) * qq / v) / tau
        s, f, v, qq = s + dt * ds, f + dt * df, v + dt * dv, qq + dt * dq
        y[i] = V0 * (k1 * (1 - qq) + k2 * (1 - qq / v) + k3 * (1 - v))
    return y


def bold(t, E, burn=20.0, stop=None, tr=1.0):
    """BOLD series per trial, sampled every TR between burn and stop and linearly detrended."""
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
    z = np.arctanh(np.clip(fcs, -0.999, 0.999))
    return np.tanh(np.nanmean(z, axis=0))


# ---------------------------------------------------------------- standard probes
CUE = 1.5          # predictable threat: cue input to BLA for 1 s
UNCERTAIN = 0.8    # unpredictable threat: input to anterior insula for 20 s
CONTEXT = 0.6      # threat context: input to hippocampus during unpredictable threat
UP = 0.15          # a region counts as active above this level; the network is in the anxious state
                   # while BNST activity is above it


def cue(proto, t0, amp=CUE, dur=1.0):
    return proto.pulse("BLA", t0, t0 + dur, amp)


def uncertain(proto, t0, dur=20.0, amp=UNCERTAIN, ctx=CONTEXT):
    proto.pulse("AI", t0, t0 + dur, amp)
    if ctx:
        proto.pulse("HPC", t0, t0 + dur, ctx)
    return proto


def window(t, E, t0, t1, region):
    """Mean activity of one region between t0 and t1, per trial."""
    return E[(t >= t0) & (t < t1)][:, :, IDX[region]].mean(axis=0)
