"""Model U1: one slow-fast model for chronic stress -> anxiety disorder -> MDD and bipolar mood alternation.

Specification: ../../proposals/synthesis.md, sections 3-4. Every parameter value is read from a JSON file
(frozen_params.json); its provenance is in PROVENANCE.md. Time unit of the slow layer: days.

Fast circuit (five effective rate populations in [0, 1], F(x) = 1 / (1 + exp(-beta (x - theta)))), solved
to its fixed point at every slow step by relaxation that starts from the previous step's fixed point (branch
tracking; the relaxation is Euler integration of tau dr/dt = -r + F(I) with step omega * tau):

    I_N = (1 + eta q) (w_NN N + k_u u + iota) - p w_NP P + th_N     threat output (amygdala/BNST channel)
    I_P = th_P - w_PN N                                              regulation (vmPFC/lPFC/hippocampus)
    I_S = w_SS S + w_SN N - p w_SP P - w_SD D + th_S                 sgACC/DMN negative affect (fold)
    I_V = (1 + kappa D) k_R R_e - w_VS S + th_V                      ventral striatum reward response
    I_D = w_DV V - w_DS S + m + th_D                                 VTA dopamine; m = tonic reward drive

    (opts["q_recurrence_only"]: the synthesis's literal form, I_N = w_NN (1 + eta q) N + k_u u + iota - ...)

Slow layer (Euler, step dt days; inputs u, R, xi piecewise constant per day):

    n      = [(N - N_0) / (N_std - N_0)]_+                  threat above baseline, in standard-stressor units
    v      = 1 / (1 + exp(c_v - k_v n)),  c_v = ln((1 - v_0) / v_0)        avoidance (v = v_0 at n = 0)
    R_e    = (1 - v) R,   E_e = (1 - v) E_safe                             reward and safety exposure
    F      = quasi-steady cortisol: rho_F' F^2 + (1 + rho_P p P) F = h_0 + H_r k_F (u + n)
    tau_q dq/dt = alpha_q (u + n) (1 - q) - (beta_q E_e p P + eps_q) q
    tau_p dp/dt = p_0 - p - chi_p [F - F_0]_+ p
    tau_m dm/dt = -m + g (D - D_0) - a + k_e (R_e - R_e0) + xi
    tau_a da/dt = k_a m - a
    ablation hpa_gr: dR_gr/dt = gamma [k_R0 - k_Rd R_gr - k_deg H(F) R_gr],  rho_F' = rho_F R_gr / R_gr,ref
    ablation slow_s: Model B's tau_s ds/dt = sigma(w_s s - theta_s - w_ms m) - s drives S (w_SS -> 0.35, +0.8 s)

N_0, F_0, N_std are population references (stress-free baseline at trait means); D_0, R_e0 are each subject's
own values at rest (everyday hassles at their mean, m = a = 0), so that m = 0 is each subject's equilibrium.
"""

from __future__ import annotations

import hashlib
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
TRAITS = ("g", "p0", "eta", "iota", "Hr", "kv")
POPS = ("N", "P", "S", "V", "D")

DEFAULT_OPTS = dict(
    freeze_q=False,          # q held at its initial (rest) value
    freeze_p=False,          # p held at its initial (rest) value
    avoid_off=False,         # v held at v_0
    hpa_gr=False,            # glucocorticoid-receptor loss loop (MDD report Model 4)
    slow_s=False,            # Model B's slow bistable s replaces the fast S fold
    q_feedback_off=False,    # "long decay" null: q driven by u only, extinction rate fixed at its rest value
    q_recurrence_only=False,  # synthesis's literal placement of q (on w_NN N only)
    tau_q_scale=1.0,         # time-scale multipliers of the two plasticity variables
    tau_p_scale=1.0,
    th_S_override=None,      # sensitivity: sgACC bias (fold placement) other than the frozen value
)


# ------------------------------------------------------------------ utilities
def F(x, beta, theta):
    return 1.0 / (1.0 + np.exp(-beta * (x - theta)))


def Finv(y, beta, theta):
    return theta + np.log(y / (1.0 - y)) / beta


def load_params(path=None):
    path = Path(path) if path else HERE / "frozen_params.json"
    return json.loads(path.read_text())


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def nominal_traits(P, B=1):
    return {k: np.full(B, float(P["traits"][k])) for k in TRAITS}


def sample_traits(P, B, rng):
    """Log-normal traits around their nominal values (median = nominal), independent, common sdlog."""
    sd = P["trait_sdlog"]
    return {k: float(P["traits"][k]) * np.exp(sd * rng.standard_normal(B)) for k in TRAITS}


def opts_with(**kw):
    o = dict(DEFAULT_OPTS)
    for k in kw:
        if k not in o and k not in ("clampN_from", "restoreR_from"):
            raise KeyError(k)
    o.update(kw)
    return o


# ------------------------------------------------------------------ fast circuit
class Fast:
    """Fast-circuit solver for B subjects (vectorised). Keeps per-subject constants."""

    def __init__(self, P, tr, opts):
        self.P, self.tr, self.o = P, tr, opts
        f = P["fast"]
        self.beta, self.theta = f["beta"], f["theta"]
        self.f = f
        self.B = len(tr["g"])
        self.N0, self.Nstd = P["refs"]["N0"], P["refs"]["Nstd"]
        self.inv_dn = 1.0 / (self.Nstd - self.N0)
        v0 = P["avoid"]["v0"]
        self.v0, self.c_v = v0, np.log((1 - v0) / v0)
        if opts["slow_s"]:
            sb = P["slow_s"]
            self.wSS, self.thS, self.w_s_in = sb["w_SS"], sb["th_S"], sb["w_in"]
        else:
            self.wSS, self.thS, self.w_s_in = f["w_SS"], f["th_S"], 0.0
            if opts.get("th_S_override") is not None:
                self.thS = float(opts["th_S_override"])

    def _args(self, q, p, m, s, u, R, clamp, Ncap, restore):
        f, tr = self.f, self.tr
        B = len(p)
        return dict(gq=1.0 + tr["eta"] * q, pP=p * f["w_NP"], pS=p * f["w_SP"], m=m, s=s, u=u, R=R,
                    iota=tr["iota"], kv=tr["kv"],
                    clamp=np.zeros(B, bool) if clamp is None else np.asarray(clamp, bool),
                    Ncap=np.ones(B) if Ncap is None else np.asarray(Ncap, float),
                    restore=np.zeros(B, bool) if restore is None else np.asarray(restore, bool))

    def _eval(self, r, a):
        """F(I(r)) and the algebraic avoidance/exposure terms at rates r (5, B)."""
        f, o = self.f, self.o
        N, Pp, S, V, D = r
        nraw = (N - self.N0) * self.inv_dn
        n = np.maximum(nraw, 0.0)
        if o["avoid_off"]:
            v = np.full_like(N, self.v0)
        else:
            v = 1.0 / (1.0 + np.exp(self.c_v - a["kv"] * n))
        Re = np.where(a["restore"], (1.0 - self.v0) * a["R"], (1.0 - v) * a["R"])
        I = np.empty_like(r)
        if o["q_recurrence_only"]:
            I[0] = f["w_NN"] * a["gq"] * N + f["k_u"] * a["u"] + a["iota"] - a["pP"] * Pp + f["th_N"]
        else:
            I[0] = a["gq"] * (f["w_NN"] * N + f["k_u"] * a["u"] + a["iota"]) - a["pP"] * Pp + f["th_N"]
        I[1] = f["th_P"] - f["w_PN"] * N
        I[2] = self.wSS * S + f["w_SN"] * N - a["pS"] * Pp - f["w_SD"] * D + self.thS + self.w_s_in * a["s"]
        I[3] = (1.0 + f["kappa"] * D) * f["k_R"] * Re - f["w_VS"] * S + f["th_V"]
        I[4] = f["w_DV"] * V - f["w_DS"] * S + a["m"] + f["th_D"]
        Fr = 1.0 / (1.0 + np.exp(-self.beta * (I - self.theta)))
        capped = a["clamp"] & (Fr[0] > a["Ncap"])
        Fr[0] = np.where(capped, a["Ncap"], Fr[0])
        return Fr, v, Re, n, nraw > 0, capped

    def _jac(self, r, Fr, v, Re, pos, capped, a):
        """Jacobian dF(I(r))/dr, shape (B, 5, 5)."""
        f = self.f
        B = r.shape[1]
        D = r[4]
        A = np.zeros((B, 5, 5))
        A[:, 0, 0] = f["w_NN"] * a["gq"]
        A[:, 0, 1] = -a["pP"]
        A[:, 1, 0] = -f["w_PN"]
        A[:, 2, 0] = f["w_SN"]
        A[:, 2, 1] = -a["pS"]
        A[:, 2, 2] = self.wSS
        A[:, 2, 4] = -f["w_SD"]
        if not self.o["avoid_off"]:
            dv = np.where(pos, v * (1 - v) * a["kv"] * self.inv_dn, 0.0)
            dRe = np.where(a["restore"], 0.0, -a["R"] * dv)
            A[:, 3, 0] = (1 + f["kappa"] * D) * f["k_R"] * dRe
        A[:, 3, 2] = -f["w_VS"]
        A[:, 3, 4] = f["kappa"] * f["k_R"] * Re
        A[:, 4, 2] = -f["w_DS"]
        A[:, 4, 3] = f["w_DV"]
        dF = self.beta * Fr * (1 - Fr)
        dF[0] = np.where(capped, 0.0, dF[0])
        return dF.T[:, :, None] * A

    @staticmethod
    def _subset(a, idx, B):
        return {k: (val[idx] if isinstance(val, np.ndarray) and val.shape == (B,) else val) for k, val in a.items()}

    def _newton(self, r, a, tol=1e-9, newton_it=8, max_jump=0.05):
        """Newton from r; ok marks subjects that reached a stable fixed point within max_jump of r."""
        x = r.copy()
        eye = np.eye(5)
        for _ in range(newton_it):
            Fr, v, Re, n, pos, capped = self._eval(x, a)
            G = Fr - x
            if np.max(np.abs(G)) < tol:
                break
            J = self._jac(x, Fr, v, Re, pos, capped, a) - eye
            try:
                dx = np.linalg.solve(J, -G.T[..., None])[..., 0].T
            except np.linalg.LinAlgError:
                dx = np.zeros_like(x)
            x = np.clip(x + np.nan_to_num(dx), 1e-12, 1 - 1e-12)
        Fr, v, Re, n, pos, capped = self._eval(x, a)
        err = np.max(np.abs(Fr - x), axis=0)
        lam = np.max(np.linalg.eigvals(self._jac(x, Fr, v, Re, pos, capped, a)).real, axis=1)
        ok = (err < 1e-7) & (lam < 1.0) & (np.max(np.abs(x - r), axis=0) < max_jump)
        return x, ok

    def _relax(self, r, a, maxit, omega):
        """Euler relaxation of the fast dynamics; once a subject is within 0.05 of a stable fixed point,
        Newton finishes the last part (the landing branch is decided by the relaxation)."""
        r = r.copy()
        B = r.shape[1]
        active = np.arange(B)
        it, block = 0, 20
        while active.size and it < maxit:
            sub = self._subset(a, active, B)
            x = r[:, active]
            for _ in range(block):
                x = x + omega * (self._eval(x, sub)[0] - x)
            it += block
            y, ok = self._newton(x, sub)
            x[:, ok] = y[:, ok]
            r[:, active] = x
            active = active[~ok]
            block = min(2 * block, 640)
        return r, it

    def solve(self, r, q, p, m, s, u, R, clamp=None, Ncap=None, restore=None, maxit=20000, omega=0.9, **_):
        """Fixed point of the fast circuit continued from the previous fixed point r (5, B).

        Newton from r is accepted for a subject only if it converges to a STABLE fixed point within 0.05 of r
        (same branch). Otherwise the subject's fast circuit is relaxed from r by Euler integration of
        tau dr/dt = -r + F(I) (step omega tau), i.e. it follows the actual fast dynamics, which decide the branch
        after a fold. Returns r, v, R_e, n, relaxation iterations used (0 if Newton sufficed).

        clamp: bool (B,) where N is capped at Ncap (excess threat output removed).
        restore: bool (B,) where reward exposure ignores avoidance (R_e = (1 - v_0) R).
        """
        a = self._args(q, p, m, s, u, R, clamp, Ncap, restore)
        B = r.shape[1]
        x, ok = self._newton(r, a)
        it = 0
        if not ok.all():
            bad = np.flatnonzero(~ok)
            x[:, bad], it = self._relax(r[:, bad], self._subset(a, bad, B), maxit, omega)
        Fr, v, Re, n, pos, capped = self._eval(x, a)
        return x, v, Re, n, it


def baseline_rates(P):
    f = P["fast"]
    return np.array([f["N_star"], f["P_star"], f["S_star"], f["V_star"], f["D_star"]])


# ------------------------------------------------------------------ HPA axis
def cortisol(P, u, n, p, Pr, Hr, gr_factor=1.0):
    """Quasi-steady daily-mean cortisol of a stable CRH -> ACTH -> cortisol loop with negative feedback."""
    h = P["hpa"]
    a = h["rho_F"] * gr_factor
    b = 1.0 + h["rho_P"] * p * Pr
    drive = h["h0"] + Hr * h["k_F"] * (u + n)
    return (-b + np.sqrt(b * b + 4.0 * a * drive)) / (2.0 * a)


def gr_hill(P, Fc):
    g = P["gr"]
    x = (Fc * g["F_scale"]) ** 4
    return x / (g["K_F"] ** 4 + x)


# ------------------------------------------------------------------ slow layer
REC_DEFAULT = ("N", "P", "S", "V", "D", "q", "p", "m", "a", "F", "v", "s")


def _new_state(P, tr, opts, B):
    st = dict(r=np.tile(baseline_rates(P)[:, None], (1, B)), q=np.zeros(B), p=tr["p0"].copy(),
              m=np.zeros(B), a=np.zeros(B), Rgr=np.full(B, P["gr"]["R_ref"]),
              s=np.full(B, P["slow_s"]["s_rest"]))
    return st


def rest_state(P, tr, opts=None, days=3000.0, dt=0.5):
    """Each subject's rest state: everyday hassles at their mean, R = 1, xi = 0, m = a = 0 held.

    Returns (state, refs) with refs D0, Re0, Nrest per subject.
    """
    opts = dict(opts or DEFAULT_OPTS)
    # the rest state is the healthy plastic equilibrium; freezes and the feedback-cut null act only afterwards
    opts.update(freeze_q=False, freeze_p=False, q_feedback_off=False)
    B = len(tr["g"])
    fast = Fast(P, tr, opts)
    st = _new_state(P, tr, opts, B)
    u = np.full(B, P["inputs"]["hassle_mu"])
    R = np.ones(B)
    zero = np.zeros(B)
    for _ in range(int(days / dt)):
        st["r"], v, Re, n, _ = fast.solve(st["r"], st["q"], st["p"], zero, st["s"], u, R)
        _slow_update(P, tr, opts, st, st["r"], v, Re, n, u, zero, dt, refs=None, hold_ma=True)
    st["r"], v, Re, n, _ = fast.solve(st["r"], st["q"], st["p"], zero, st["s"], u, R)
    refs = dict(D0=st["r"][4].copy(), Re0=Re.copy(), Nrest=st["r"][0].copy())
    return st, refs


def _slow_update(P, tr, opts, st, r, v, Re, n, u, xi, dt, refs, hold_ma=False, Fc=None):
    sl = P["slow"]
    q, p = st["q"], st["p"]
    N, Pp, S, V, D = r
    gr_factor = st["Rgr"] / P["gr"]["R_ref"] if opts["hpa_gr"] else 1.0
    if Fc is None:
        Fc = cortisol(P, u, n, p, Pp, tr["Hr"], gr_factor)
    E_e = (1.0 - v) * P["avoid"]["E_safe"]
    tq = sl["tau_q"] * opts["tau_q_scale"]
    tp = sl["tau_p"] * opts["tau_p_scale"]
    if not opts["freeze_q"]:
        if opts["q_feedback_off"]:
            dq = sl["alpha_q"] * u * (1 - q) - st["lam_q_rest"] * q
        else:
            dq = sl["alpha_q"] * (u + n) * (1 - q) - (sl["beta_q"] * E_e * p * Pp + sl["eps_q"]) * q
        st["q"] = np.clip(q + dt * dq / tq, 0.0, 1.0)
    if not opts["freeze_p"]:
        dp = tr["p0"] - p - sl["chi_p"] * np.maximum(Fc - P["refs"]["F0"], 0.0) * p
        st["p"] = p + dt * dp / tp
    if opts["hpa_gr"]:
        g = P["gr"]
        dR = g["gamma"] * (g["k_R0"] - g["k_Rd"] * st["Rgr"] - g["k_deg"] * gr_hill(P, Fc) * st["Rgr"])
        st["Rgr"] = st["Rgr"] + dt * dR
    if opts["slow_s"]:
        sb = P["slow_s"]
        x = sb["w_s"] * st["s"] - sb["theta_s"] - sb["w_ms"] * st["m"]
        st["s"] = np.clip(st["s"] + dt * (1.0 / (1.0 + np.exp(-x)) - st["s"]) / sb["tau_s"], 0.0, 1.0)
    if not hold_ma:
        m, a = st["m"], st["a"]
        dm = (-m + tr["g"] * (D - refs["D0"]) - a + sl["k_e"] * (Re - refs["Re0"]) + xi) / sl["tau_m"]
        da = (sl["k_a"] * m - a) / sl["tau_a"]
        st["m"], st["a"] = m + dt * dm, a + dt * da
    return Fc


def simulate(P, tr, u, R, xi, opts=None, dt=0.1, state=None, refs=None, record=REC_DEFAULT,
             clampN_from=None, restoreR_from=None, dtype=np.float32, record_from=0):
    """Integrate B subjects over the days of the daily input arrays u, R, xi (B, days).

    state/refs: from rest_state (computed here if None). clampN_from / restoreR_from: (B,) day index from which
    the counterfactual is applied (np.inf: never). Returns dict of daily means (B, days - record_from) for the
    recorded variables, the final state, refs and solver diagnostics.
    """
    opts = opts or dict(DEFAULT_OPTS)
    B, days = u.shape
    if state is None or refs is None:
        state, refs = rest_state(P, tr, opts)
    st = {k: (v.copy() if isinstance(v, np.ndarray) else v) for k, v in state.items()}
    if opts["q_feedback_off"]:
        # extinction rate frozen at each subject's rest value
        N, Pp = st["r"][0], st["r"][1]
        n = np.maximum((N - P["refs"]["N0"]) / (P["refs"]["Nstd"] - P["refs"]["N0"]), 0.0)
        c_v = np.log((1 - P["avoid"]["v0"]) / P["avoid"]["v0"])
        v = 1.0 / (1.0 + np.exp(c_v - tr["kv"] * n))
        st["lam_q_rest"] = P["slow"]["beta_q"] * (1 - v) * P["avoid"]["E_safe"] * st["p"] * Pp + P["slow"]["eps_q"]
    fast = Fast(P, tr, opts)
    spd = int(round(1.0 / dt))
    ndays = days - record_from
    out = {k: np.zeros((B, ndays), dtype) for k in record}
    acc = {k: np.zeros(B) for k in record}
    clampN_from = np.full(B, np.inf) if clampN_from is None else np.asarray(clampN_from, float)
    restoreR_from = np.full(B, np.inf) if restoreR_from is None else np.asarray(restoreR_from, float)
    Ncap = refs["Nrest"]
    any_clamp, any_restore = np.isfinite(clampN_from).any(), np.isfinite(restoreR_from).any()
    max_it, n_slow = 0, 0
    for d in range(days):
        ud, Rd, xd = u[:, d], R[:, d], xi[:, d]
        clamp = (d >= clampN_from) if any_clamp else None
        restore = (d >= restoreR_from) if any_restore else None
        for k in acc:
            acc[k][:] = 0.0
        for _ in range(spd):
            st["r"], v, Re, n, it = fast.solve(st["r"], st["q"], st["p"], st["m"], st["s"], ud, Rd,
                                               clamp=clamp, Ncap=Ncap, restore=restore)
            max_it = max(max_it, it)
            n_slow += it >= 20000
            if d >= record_from:
                vals = dict(zip(POPS, st["r"]))
                vals.update(q=st["q"], p=st["p"], m=st["m"], a=st["a"], v=v, s=st["s"], Re=Re, n=n,
                            Rgr=st["Rgr"])
            Fc = _slow_update(P, tr, opts, st, st["r"], v, Re, n, ud, xd, dt, refs)
            if d >= record_from:
                vals["F"] = Fc
                for k in acc:
                    acc[k] += vals[k]
        if d >= record_from:
            for k in record:
                out[k][:, d - record_from] = acc[k] / spd
    return dict(rec=out, state=st, refs=refs, max_iter=max_it, n_unconverged=int(n_slow))


# ------------------------------------------------------------------ inputs
def ou(rng, B, days, mu, sd, tau, x0=None):
    """Daily-sampled Ornstein-Uhlenbeck process (exact discretisation), shape (B, days)."""
    a = np.exp(-1.0 / tau)
    b = sd * np.sqrt(1 - a * a)
    x = np.empty((B, days))
    cur = (mu + sd * rng.standard_normal(B)) if x0 is None else x0
    for d in range(days):
        x[:, d] = cur
        cur = mu + a * (cur - mu) + b * rng.standard_normal(B)
    return x


def make_inputs(P, B, days, rng, chronic=True, burn=0):
    """Hassles (OU, clipped at 0) + Poisson chronic-stress epochs (after `burn` days); R (OU); xi (OU).

    Returns u, R, xi (B, days) and chronic (B, days) = the chronic-epoch part of u.
    """
    I = P["inputs"]
    hass = np.maximum(ou(rng, B, days, I["hassle_mu"], I["hassle_sd"], I["hassle_tau"]), 0.0)
    R = np.maximum(ou(rng, B, days, 1.0, I["R_sd"], I["R_tau"]), 0.0)
    xi = ou(rng, B, days, 0.0, P["slow"]["xi_sigma"], P["slow"]["xi_tau"])
    chronic_u = np.zeros((B, days))
    if chronic:
        span = days - burn
        n_ep = rng.poisson(I["epoch_rate_per_year"] * span / 365.0, B)
        for b in range(B):
            for _ in range(n_ep[b]):
                t0 = burn + int(rng.integers(0, span))
                dur = int(round(I["epoch_dur_median"] * np.exp(I["epoch_dur_sdlog"] * rng.standard_normal())))
                amp = I["epoch_amp_median"] * np.exp(I["epoch_amp_sdlog"] * rng.standard_normal())
                chronic_u[b, t0:t0 + max(dur, 1)] += amp
    return hass + chronic_u, R, xi, chronic_u


# ------------------------------------------------------------------ readouts
def runs(mask):
    """Start indices and lengths of True runs in a 1-D boolean array."""
    m = np.concatenate(([0], mask.astype(np.int8), [0]))
    d = np.diff(m)
    s = np.flatnonzero(d == 1)
    e = np.flatnonzero(d == -1)
    return s, e - s


def readouts(P, rec, s_branch_var="S"):
    """Episodes per subject from daily means. Returns list of dicts with AD, MDE and manic episode lists.

    AD: N > theta_N on >= AD_days consecutive days (onset = first day of the run).
    MDE: S on its high branch (S > S_branch) on >= MDE_days consecutive days, mean V over the run < theta_V.
    Manic: D > theta_D and S on its low branch on >= MAN_days consecutive days.
    """
    ro = P["readout"]
    Sv = rec[s_branch_var]
    B = Sv.shape[0]
    res = []
    for b in range(B):
        s, L = runs(rec["N"][b] > ro["theta_N"])
        ad = [(int(a), int(l)) for a, l in zip(s, L) if l >= ro["AD_days"]]
        shigh = Sv[b] > ro["S_branch"]
        s, L = runs(shigh)
        mde = [(int(a), int(l)) for a, l in zip(s, L)
               if l >= ro["MDE_days"] and rec["V"][b, a:a + l].mean() < ro["theta_V"]]
        s, L = runs((rec["D"][b] > ro["theta_D"]) & ~shigh)
        man = [(int(a), int(l)) for a, l in zip(s, L) if l >= ro["MAN_days"]]
        res.append(dict(AD=ad, MDE=mde, MAN=man))
    return res


def first(ep):
    return ep[0][0] if ep else None
