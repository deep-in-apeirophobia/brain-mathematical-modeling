"""Model 7: a low-rank rate network with a collicular latch (re-implementation).

The design document (notes/decision-doc.md, Section 5.2) gives the equations; its code was not available.

    tau dx/dt   = -x + m1 k1 + K m2 (gR - gL) + (1 - gR - gL) m1 sum_k eps_k delta(t - t_k) + sigma xi
    k1          = n1.x / N
    tau_g dgR/dt = -gR + S(beta (k1 - theta) + 8 gR - 6 gL - 4) + sigma_g xi_R     (gL with -k1)
    r_i         = 8 log(1 + exp(b_i + x_i))  Hz

n1 = m1 and m1, m2 are orthogonal with |m|^2 = N, so the m1 direction is a line attractor (k1 integrates the gated
clicks) and the m2 direction only relaxes to K (gR - gL). A click moves k1 by eps_k = +-a (1 + sigma_s eta) while the
latch is open. The latch ignites when one trigger unit crosses 0.5; the response follows after a motor delay.
"""

from dataclasses import dataclass, field

import numpy as np

DT = 1e-3  # s


@dataclass(frozen=True)
class Params:
    N: int = 200
    tau: float = 0.02        # s, network rate time constant
    tau_g: float = 0.02      # s, trigger units
    K: float = 2.5           # drive of the commitment mode by the latch
    a: float = 0.18          # k1 jump per click
    sigma_s: float = 1.5     # multiplicative sensory noise per click
    sigma: float = 1.0       # isotropic network noise
    theta: float = 1.3       # latch threshold on |k1|
    beta: float = 12.0       # latch sharpness
    sigma_g: float = 0.15    # trigger-unit noise
    t_motor: float = 0.12    # s, latch to response
    total_rate: float = 40.0  # Hz, left + right clicks
    t_max: float = 2.0       # s, stimulus stops; no latch by then = no response
    b_mean: float = -0.8     # baseline input of the read-out neurons
    b_sd: float = 0.3
    seed_net: int = 7


def sig(u):
    return 1.0 / (1.0 + np.exp(-u))


@dataclass
class Network:
    p: Params
    m1: np.ndarray = field(init=False)
    m2: np.ndarray = field(init=False)
    b: np.ndarray = field(init=False)

    def __post_init__(self):
        rng = np.random.default_rng(self.p.seed_net)
        N = self.p.N
        m1 = rng.standard_normal(N)
        m2 = rng.standard_normal(N)
        m1 *= np.sqrt(N) / np.linalg.norm(m1)
        m2 -= (m2 @ m1) / N * m1                    # Gram-Schmidt: m2 orthogonal to m1 (and to n1 = m1)
        m2 *= np.sqrt(N) / np.linalg.norm(m2)
        self.m1, self.m2 = m1, m2
        self.b = self.p.b_mean + self.p.b_sd * rng.standard_normal(N)

    def rates(self, x):
        return 8.0 * np.logaddexp(0.0, self.b + x)


def make_clicks(gammas, p, rng):
    """Poisson click trains. gamma = log(rR / rL), rR + rL = total_rate. Returns (n_trials, n_steps) signed counts."""
    gammas = np.asarray(gammas, float)
    n_steps = int(round(p.t_max / DT))
    rR = p.total_rate / (1 + np.exp(-gammas))
    rL = p.total_rate - rR
    R = rng.poisson(rR[:, None] * DT, (len(gammas), n_steps))
    L = rng.poisson(rL[:, None] * DT, (len(gammas), n_steps))
    return R, L


def simulate(gammas, p=Params(), seed=0, net=None, record=None, rec_every=5, clicks=None, bias=(0.0, 0.0),
             extra_time=0.42):
    """Run trials in parallel.

    record: None, 'latent' (k1, k2, gR, gL every rec_every steps) or 'full' (also population rates, float32).
    bias: constant extra input (right, left) to the trigger units (a perturbation of one SC side).
    Trials without a latch by t_max get the sign of k1 at t_max as a forced choice (forced=True).
    Returns a dict of per-trial arrays plus recordings.
    """
    rng = np.random.default_rng(seed)
    net = net or Network(p)
    gammas = np.asarray(gammas, float)
    n = len(gammas)
    if clicks is None:
        R, L = make_clicks(gammas, p, rng)
    else:
        R, L = clicks
    n_steps = R.shape[1]
    # signed click input with multiplicative sensory noise per click (sum of independent noisy clicks)
    eps = p.a * ((R - L) + p.sigma_s * np.sqrt(R + L) * rng.standard_normal(R.shape))

    N = p.N
    x = np.zeros((n, N))
    gR = np.zeros(n)
    gL = np.zeros(n)
    t_latch = np.full(n, np.nan)
    choice = np.zeros(n, int)            # +1 right, -1 left, 0 none
    k1_latch = np.full(n, np.nan)
    a_dt, ag_dt = DT / p.tau, DT / p.tau_g
    nsd, gsd = p.sigma * np.sqrt(DT / p.tau), p.sigma_g * np.sqrt(DT / p.tau_g)
    extra = int(round(extra_time / DT))  # keep simulating after the stimulus window for post-latch activity
    total = n_steps + extra if record else n_steps
    n_rec = total // rec_every
    rec = {}
    if record:
        rec = {k: np.zeros((n, n_rec), np.float32) for k in ("k1", "k2", "gR", "gL")}
        if record == "full":
            rec["r"] = np.zeros((n, n_rec, N), np.float32)
    m1, m2 = net.m1, net.m2
    for t in range(total):
        k1 = x @ m1 / N
        drive = np.outer(k1, m1) + p.K * np.outer(gR - gL, m2)
        x += a_dt * (drive - x) + nsd * rng.standard_normal((n, N))
        if t < n_steps:
            gate = np.clip(1.0 - gR - gL, 0.0, 1.0)
            x += np.outer(gate * eps[:, t], m1)
        uR = p.beta * (k1 - p.theta) + 8 * gR - 6 * gL - 4 + bias[0]
        uL = p.beta * (-k1 - p.theta) + 8 * gL - 6 * gR - 4 + bias[1]
        gR = np.clip(gR + ag_dt * (sig(uR) - gR) + gsd * rng.standard_normal(n), 0, 1)
        gL = np.clip(gL + ag_dt * (sig(uL) - gL) + gsd * rng.standard_normal(n), 0, 1)
        newly = np.isnan(t_latch) & ((gR > 0.5) | (gL > 0.5)) & (t < n_steps)
        if newly.any():
            t_latch[newly] = (t + 1) * DT
            choice[newly] = np.where(gR[newly] > gL[newly], 1, -1)
            k1_latch[newly] = k1[newly]
        if record and t % rec_every == 0 and t // rec_every < n_rec:
            j = t // rec_every
            rec["k1"][:, j] = k1
            rec["k2"][:, j] = x @ m2 / N
            rec["gR"][:, j], rec["gL"][:, j] = gR, gL
            if record == "full":
                rec["r"][:, j] = net.rates(x)
        if t == n_steps - 1:
            k1_end = k1.copy()
        if not record and not np.isnan(t_latch).any():
            k1_end = k1.copy()
            break
    rt = t_latch + p.t_motor
    forced = choice == 0
    choice_forced = np.where(forced, np.where(k1_end >= 0, 1, -1), choice)
    out = dict(gamma=gammas, choice=choice, t_latch=t_latch, rt=rt, k1_latch=k1_latch, R=R, L=L, eps=eps,
               forced=forced, choice_forced=choice_forced, k1_end=k1_end)
    out.update(rec)
    out["rec_dt"] = rec_every * DT
    out["net"] = net
    return out


GAMMAS = np.array([-3.0, -1.5, -0.5, 0.5, 1.5, 3.0])


def behaviour(res):
    """P(right) and mean RT per click-rate ratio (responded trials)."""
    g = res["gamma"]
    rows = []
    for v in np.unique(g):
        s = (g == v) & (res["choice"] != 0)
        rows.append(dict(gamma=float(v), p_right=float(np.mean(res["choice"][s] == 1)),
                         rt=float(np.mean(res["rt"][s])), n=int(s.sum()),
                         no_resp=float(np.mean(res["choice"][g == v] == 0))))
    return rows
