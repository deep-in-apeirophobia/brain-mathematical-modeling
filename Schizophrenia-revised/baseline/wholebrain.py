"""Whole-brain dynamic mean field model on the human connectome (Deco et al., 2013, 2014).

Each of 114 regions has an excitatory (NMDA) and an inhibitory (GABA) pool:

    I_E = W_E I0 + w_i J_N S_E + G J_N sum_j C_ij S_E,j - J_i S_I
    I_I = W_I I0 + lam J_N S_E - S_I
    dS_E/dt = -S_E / tau_E + (1 - S_E) gamma r_E(I_E) + noise
    dS_I/dt = -S_I / tau_I + r_I(I_I) + noise

J_i is set once, in the healthy network, so that every region fires near 3 Hz. Disease parameters are then changed
without re-tuning J_i. BOLD is far slower than the synapses, so connectivity is read from the zero-frequency
covariance of the linearised system, Q = A^-1 A^-T, which needs one matrix inverse instead of a long simulation.
"""

from functools import lru_cache

import numpy as np

import common as C

P = dict(I0=0.382, JN=0.15, WE=1.0, WI=0.7, aE=310.0, bE=125.0, dE=0.16, aI=615.0, bI=177.0, dI=0.087,
         tE=0.1, tI=0.01, gam=0.641, sigma=0.01)


def H(I, a, b, d):
    y = a * I - b
    y = np.where(np.abs(y) < 1e-9, 1e-9, y)
    e = np.exp(-np.clip(d * y, -500, 500))
    return y / (1 - e)


def dH(I, a, b, d, h=1e-6):
    return (H(I + h, a, b, d) - H(I - h, a, b, d)) / (2 * h)


def homotopic():
    """1 for each pair of mirror regions (same network, closest centroid after reflection), else 0."""
    c = C.connectome()
    x, n = c["centroid"], c["names"]
    M = np.zeros((114, 114))
    for i in range(114):
        if i < 100:
            ok = (c["block"] == c["block"][i]) & (np.sign(x[:, 0]) != np.sign(x[i, 0]))
        else:
            ok = np.array([m[1:] == n[i][1:] and m != n[i] for m in n])
        d = np.where(ok, np.linalg.norm(x * [-1, 1, 1] - x[i], axis=1), np.inf)
        M[i, d.argmin()] = 1
    return np.maximum(M, M.T)


@lru_cache
def sc_norm(h=4.0):
    """Structural connectome, completed and normalised.

    Tractography misses many callosal fibres, so h times the median weight is added between mirror regions. Weights
    are divided by the square root of both regions' total strength, which stops a few hubs from dominating.
    """
    W = C.connectome()["sc"]
    W = W + h * np.median(W[W > 0]) * homotopic()
    s = W.sum(1)
    return W / np.sqrt(s[:, None] * s)


def hierarchy():
    """Position of each region on the sensory-to-association axis, 0 to 1 (first component of HCP connectivity)."""
    c = C.connectome()
    F = c["fc_hcp"][:100, :100].copy()
    np.fill_diagonal(F, 0)
    F[F < np.percentile(F, 90, axis=1)[:, None]] = 0
    n = F / np.linalg.norm(F, axis=1, keepdims=True)
    w, v = np.linalg.eigh(np.corrcoef(n @ n.T))
    g = v[:, -1]
    net = c["nets"][:100]
    g = g * np.sign(g[net == "Default"].mean() - g[(net == "SomMot") | (net == "Vis")].mean())
    r = (np.argsort(np.argsort(g))) / 99
    return np.concatenate([r, np.full(14, 0.5)])       # deep structures get the mid value


class Model:
    def __init__(self, G, w0, w1, kappa=0.0, h=4.0):
        self.W = sc_norm(h).copy()
        self.kappa = kappa
        self.N = len(self.W)
        self.G, self.lam = G, np.ones(self.N)
        self.w = w0 + w1 * hierarchy()
        self.JN = np.full(self.N, P["JN"])
        self.noise = np.ones(self.N)
        self._tune()

    def _tune(self):
        """Feedback inhibition control: solve for J_i that gives I_E = (b_E - 0.026 a_E) / a_E, i.e. r_E near 3 Hz."""
        IE = (P["bE"]) / P["aE"] - 0.026
        r = H(IE, P["aE"], P["bE"], P["dE"])
        s = P["tE"] * P["gam"] * r
        SE = np.full(self.N, s / (1 + s))
        lo, hi = np.zeros(self.N), np.full(self.N, 1.0)
        for _ in range(60):
            m = (lo + hi) / 2
            f = P["tI"] * H(P["WI"] * P["I0"] + P["JN"] * SE - m, P["aI"], P["bI"], P["dI"]) - m
            lo, hi = np.where(f > 0, m, lo), np.where(f > 0, hi, m)
        SI = (lo + hi) / 2
        self.J = (P["WE"] * P["I0"] + self.w * P["JN"] * SE + self.G * P["JN"] * self.W @ SE - IE) / SI
        self.x0 = np.concatenate([SE, SI])

    def currents(self, SE, SI):
        IE = P["WE"] * P["I0"] + self.JN * (self.w * SE + self.G * (SE @ self.W.T)) - self.J * SI
        II = P["WI"] * P["I0"] + self.JN * self.lam * SE - SI
        return IE, II

    def drift(self, SE, SI):
        IE, II = self.currents(SE, SI)
        rE, rI = H(IE, P["aE"], P["bE"], P["dE"]), H(II, P["aI"], P["bI"], P["dI"])
        return -SE / P["tE"] + (1 - SE) * P["gam"] * rE, -SI / P["tI"] + rI, rE

    def jacobian(self, SE, SI):
        IE, II = self.currents(SE, SI)
        rE = H(IE, P["aE"], P["bE"], P["dE"])
        gE, gI = dH(IE, P["aE"], P["bE"], P["dE"]), dH(II, P["aI"], P["bI"], P["dI"])
        k = (1 - SE) * P["gam"] * gE
        EE = (k * self.JN)[:, None] * (np.diag(self.w) + self.G * self.W) - np.diag(1 / P["tE"] + P["gam"] * rE)
        EI = np.diag(-k * self.J)
        IEm = np.diag(gI * self.JN * self.lam)
        II_ = np.diag(-1 / P["tI"] - gI)
        return np.block([[EE, EI], [IEm, II_]])

    def fixed_point(self):
        """Newton from the healthy state. Returns None if the low-activity state no longer exists or is unstable."""
        x, N = self.x0.copy(), self.N
        for _ in range(60):
            a, b, _ = self.drift(x[:N], x[N:])
            step = np.linalg.solve(self.jacobian(x[:N], x[N:]), np.concatenate([a, b]))
            step *= min(1, 0.05 / (np.abs(step).max() + 1e-12))
            x = x - step
            if np.abs(step).max() < 1e-10:
                break
        else:
            return None
        self.slowest = np.linalg.eigvals(self.jacobian(x[:N], x[N:])).real.max()
        return None if self.slowest > 0 else x

    def rates(self):
        x = self.fixed_point()
        return None if x is None else self.drift(x[:self.N], x[self.N:])[2]

    def cov(self):
        """Zero-frequency covariance of S_E (slow fluctuations), up to the common factor sigma^2.

        Besides independent noise, every excitatory pool receives a shared slow drive of variance kappa (arousal and
        other brain-wide signals), without which no version of the model reaches the measured mean connectivity.
        """
        x = self.fixed_point()
        if x is None:
            return None
        Ai = np.linalg.inv(self.jacobian(x[:self.N], x[self.N:]))[:self.N]
        s = np.concatenate([self.noise, self.noise])
        shared = Ai[:, :self.N].sum(1)
        return (Ai * s ** 2) @ Ai.T + self.kappa * np.outer(shared, shared)

    def fc(self, eta=0.0):
        """Correlation matrix. eta: measurement noise variance as a share of the mean regional signal variance."""
        Q = self.cov()
        return None if Q is None else to_corr(Q, eta)

    def simulate(self, T, dt=0.001, seed=0, n=1, every=100):
        """Euler-Maruyama integration of the full nonlinear model. Returns S_E of shape (samples, n, regions)."""
        rng = np.random.default_rng(seed)
        SE, SI = np.tile(self.x0[:self.N], (n, 1)), np.tile(self.x0[self.N:], (n, 1))
        out, rate = [], []
        amp = P["sigma"] * np.sqrt(dt) * self.noise
        common = P["sigma"] * np.sqrt(dt * self.kappa)
        for k in range(int(T / dt)):
            a, b, rE = self.drift(SE, SI)
            SE = np.clip(SE + dt * a + amp * rng.standard_normal(SE.shape)
                         + common * rng.standard_normal((n, 1)), 0, 1)
            SI = np.clip(SI + dt * b + amp * rng.standard_normal(SI.shape), 0, 1)
            if k % every == every - 1:
                out.append(SE)
                rate.append(rE)
        return np.array(out), np.array(rate)


def to_corr(Q, eta=0.0):
    Q = Q + eta * np.mean(np.diag(Q)) * np.eye(len(Q))
    d = np.sqrt(np.diag(Q))
    return Q / d / d[:, None]
