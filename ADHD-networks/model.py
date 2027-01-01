"""Region-level population dynamics on the wiring of network.py.

Every region i has an excitatory pool E_i and an inhibitory pool I_i (Wilson & Cowan 1972), both in (0, 1):

    tauE dE_i/dt = -E_i + S( g_i [ wEE E_i - wEI I_i + exc_i - inh_i + u_i(t) + bE_i ] )
    tauI dI_i/dt = -I_i + S( g_i [ wIE E_i - wII I_i + lam_i exc_i + kappa (D E)_i + bI_i ] )

    exc = G (C_ctx E) + w_sub (C_thal + w_cs C_cs + C_other) E + w_cb (C_cb E)      long-range excitation
    inh = w_sub (C_inh E)                      striatum onto pallidum, pallidum onto thalamus (GABAergic projections)
    S(x) = 1 / (1 + exp(-x))

Meaning of the parts
  lam    feedforward inhibition: the share of long-range excitation that lands on the target's interneurons.
         For the thalamus the inhibitory pool is the reticular nucleus, with its own lam_thal ("reticular gating").
  kappa  targeted suppression of the default network by dorsal attention, salience and control cortex (matrix D).
  g      gain, the slope of the input-output curve. g multiplies every region (noradrenaline, Servan-Schreiber
         et al. 1990); g_str multiplies the striatal regions as well (dopamine on medium spiny neurons).
  u      task input, entering the excitatory pool of the driven regions.
  bE, bI biases chosen once, in the reference (control) state, so that every region rests at E0, I0 without input
         (the same idea as feedback inhibition control in Deco et al. 2014). They are NOT re-tuned when a parameter
         is changed to model ADHD, so a changed parameter also shifts the resting state.

The map the simulator predicts can be read two ways: fast, as the difference between the fixed points with and
without input (steady_map), or in full, by integrating through the task's event timing, passing E through the
balloon model and running the same regression used on scans (hemo.py). tests/ checks that the two agree.
"""

from dataclasses import dataclass, replace

import numpy as np

import network as net

FITTED = ("G", "lam", "kappa", "A", "w_sub", "w_cb")
BOUNDS = dict(G=(0.0, 10.0), lam=(0.0, 2.0), kappa=(0.0, 30.0), A=(0.3, 8.0), w_sub=(0.0, 8.0), w_cb=(0.0, 4.0))


@dataclass(frozen=True)
class Params:
    # fitted on training tasks
    G: float = 1.0          # cortico-cortical coupling
    lam: float = 0.5        # feedforward inhibition
    kappa: float = 1.0      # default-network suppression
    A: float = 2.0          # input amplitude
    w_sub: float = 1.0      # coupling of the deep structures
    w_cb: float = 0.5       # coupling of the cerebellar loop
    # set to their neutral value in controls, changed to model ADHD
    g: float = 1.0          # global gain (noradrenaline)
    g_str: float = 1.0      # striatal gain (dopamine)
    w_cs: float = 1.0       # cortico-striatal coupling
    lam_thal: float = -1.0  # reticular gating; negative means "same as lam"
    # hand-set local circuit, not fitted
    wEE: float = 3.0
    wEI: float = 3.0
    wIE: float = 3.0
    wII: float = 0.5
    E0: float = 0.15        # resting activity of excitatory pools
    I0: float = 0.15
    E0_pal: float = 0.50    # pallidum is tonically active
    E0_str: float = 0.05    # striatal projection neurons are nearly silent at rest
    tauE: float = 0.05      # seconds
    tauI: float = 0.025

    def vector(self):
        return np.array([getattr(self, k) for k in FITTED])

    def with_vector(self, v):
        return replace(self, **{k: float(np.clip(x, *BOUNDS[k])) for k, x in zip(FITTED, v)})


def S(x):
    return 1.0 / (1.0 + np.exp(-np.clip(x, -60, 60)))


def logit(p):
    return np.log(p / (1 - p))


class Network:
    """The coupled system for one parameter set. `ref` fixes the resting state (defaults to the same parameters)."""

    def __init__(self, p: Params, ref: Params | None = None, ablate=()):
        self.p, self.ablate = p, tuple(ablate)
        self.r = net.regions()
        self.Cexc, self.Cinh, self.D, self.lam, self.gain = self._couplings(p)
        self.rest_E = np.full(net.N, p.E0)
        self.rest_E[self.r["kind"] == "pallidum"] = p.E0_pal
        self.rest_E[self.r["kind"] == "striatum"] = p.E0_str
        self.rest_I = np.full(net.N, p.I0)
        self.own_rest = ref is None
        self.bE, self.bI = (Network(ref, None, ablate) if ref is not None else self)._bias()

    def _couplings(self, p):
        s = net.structure()
        ab = self.ablate
        sub = 0.0 if "no_subcortex" in ab else p.w_sub
        cb = 0.0 if ("no_subcortex" in ab or "no_cerebellum" in ab) else p.w_cb
        Cexc = p.G * s["ee_ctx"] + sub * (s["ee_thal"] + p.w_cs * s["ee_cs"] + s["ee_other"]) + cb * s["cb"]
        Cinh = sub * s["inh"]
        lam = np.full(net.N, 0.0 if "excitatory_only" in ab else p.lam)
        if p.lam_thal >= 0 and "excitatory_only" not in ab:
            lam[self.r["kind"] == "thalamus"] = p.lam_thal
        kappa = 0.0 if ("excitatory_only" in ab or "no_dmn_suppression" in ab) else p.kappa
        gain = np.full(net.N, p.g)
        gain[self.r["kind"] == "striatum"] *= p.g_str
        return Cexc, Cinh, kappa * s["D"], lam, gain

    def _bias(self):
        """Biases that make (rest_E, rest_I) a fixed point of this network without input."""
        p, E, I = self.p, self.rest_E, self.rest_I
        exc, inh = self.Cexc @ E, self.Cinh @ E
        bE = logit(E) / self.gain - (p.wEE * E - p.wEI * I + exc - inh)
        bI = logit(I) / self.gain - (p.wIE * E - p.wII * I + self.lam * exc + self.D @ E)
        return bE, bI

    def deriv(self, E, I, u):
        """Time derivatives. E, I and u may carry leading batch dimensions (..., 128)."""
        p = self.p
        exc, inh = E @ self.Cexc.T, E @ self.Cinh.T
        xE = p.wEE * E - p.wEI * I + exc - inh + u + self.bE
        xI = p.wIE * E - p.wII * I + self.lam * exc + E @ self.D.T + self.bI
        return (-E + S(self.gain * xE)) / p.tauE, (-I + S(self.gain * xI)) / p.tauI

    def fixed_point(self, u, steps=800, dt=0.01, tol=1e-6):
        """Relax to the fixed point under constant input u (batch, 128). Returns E, I and whether it converged."""
        u = np.atleast_2d(u)
        E = np.tile(self.rest_E, (len(u), 1))
        I = np.tile(self.rest_I, (len(u), 1))
        ok = False
        for k in range(steps):
            dE, dI = self.deriv(E, I, u)
            E, I = E + dt * dE, I + dt * dI
            if k % 25 == 24 and max(np.abs(dE).max() * self.p.tauE, np.abs(dI).max() * self.p.tauI) < tol:
                ok = True
                break
        return E, I, ok

    def steady_map(self, seeds_value):
        """Predicted activation for constant drive: fixed point with input minus fixed point without.

        seeds_value: (batch, 128) non-negative drive pattern, zero outside the driven regions.
        """
        u = self.p.A * np.atleast_2d(seeds_value)
        if self.own_rest:                                 # resting state is known exactly
            E0, ok0 = self.rest_E[None], True
        else:
            E0, _, ok0 = self.fixed_point(np.zeros((1, net.N)))
        E1, _, ok1 = self.fixed_point(u)
        return E1 - E0, ok0 and ok1

    def run(self, drive, dt=0.005, out_dt=0.1, noise=0.0, seed=0):
        """Integrate through time. drive: function t -> (128,) input or array (steps, 128) sampled every out_dt.

        Returns E sampled every out_dt (the mean over each output bin), shape (bins, 128). Euler-Maruyama when noise > 0.
        """
        rng = np.random.default_rng(seed)
        per = int(round(out_dt / dt))
        E0, I0, _ = self.fixed_point(np.zeros((1, net.N)))
        E, I = E0[0].copy(), I0[0].copy()
        out = np.empty((len(drive), net.N))
        for b in range(len(drive)):
            u, acc = self.p.A * drive[b], 0.0
            for _ in range(per):
                dE, dI = self.deriv(E, I, u)
                E = E + dt * dE
                I = I + dt * dI
                if noise:
                    E = np.clip(E + noise * np.sqrt(dt) * rng.standard_normal(net.N), 0, 1)
                acc = acc + E
            out[b] = acc / per
        return out, E0[0]
