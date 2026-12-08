"""Set every Model U1 parameter from non-target constraints and write frozen_params.json.

Each step implements one rule listed in PROVENANCE.md. No step reads or computes an onset order, a lag, a DSM
duration, an AD -> MDD conversion rate or a bipolar episode statistic. Inherited numbers are computed live from
Model B (../../../bpd/simulations/model_b.py) and the MDD Wilson-Cowan model (../../../mdd/simulations/wc_mdd.py),
both imported read-only.

Usage: nix-shell --run "python prototype/calibrate.py"   (from temp-bd-mdd-ad/simulations)
"""

import json
import os
import sys
import time
from multiprocessing import Pool
from pathlib import Path

sys.dont_write_bytecode = True
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
HERE = Path(__file__).resolve().parent
RESEARCH = HERE.parents[2]
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(RESEARCH / "bpd" / "simulations"))
sys.path.insert(0, str(RESEARCH / "mdd" / "simulations"))

import numpy as np  # noqa: E402
from scipy.optimize import least_squares, brentq  # noqa: E402

import model_u1 as u1  # noqa: E402
import model_b as mb  # noqa: E402
import wc_mdd as wc  # noqa: E402

BETA, THETA = 4.0, 0.5  # Model B's population transfer function F(x) = 1 / (1 + exp(-4 (x - 0.5)))
Fx = lambda x: u1.F(x, BETA, THETA)  # noqa: E731
Fi = lambda y: u1.Finv(y, BETA, THETA)  # noqa: E731


# ------------------------------------------------------------------ inherited healthy quantities
def inherited():
    r = mb.fixed_point(mb.HEALTHY, 0.0, 0.0)
    i = mb.IDX
    dm = 1e-4
    dvta = (mb.fixed_point(mb.HEALTHY, dm, 0.0)[i["VTA"]] - mb.fixed_point(mb.HEALTHY, -dm, 0.0)[i["VTA"]]) / (2 * dm)
    # Model B's slow s: fold positions in m (s* = sigma(w_s s - theta_s - w_ms m), stress = 0)
    pb = mb.HEALTHY
    sig = 0.5 + np.array([-1, 1]) * np.sqrt(0.25 - 1.0 / pb.w_s)  # where w_s s(1-s) = 1
    x = np.log(sig / (1 - sig))
    c = x - pb.w_s * sig  # input offset c = -theta_s - w_ms m at the folds
    m_fold = (-pb.theta_s - c) / pb.w_ms
    s_rest = brentq(lambda s: 1 / (1 + np.exp(-(pb.w_s * s - pb.theta_s))) - s, 0.0, 0.2)
    # MDD WC model: net static loop gain of the amygdala at the healthy fixed point
    q = wc.healthy()
    E0, I0 = wc.steady(q, T=3.0)
    a = wc.IDX["AMY"]
    d = 1e-3
    E1, _ = wc.steady(q, wc.Protocol(3.0).pulse("AMY", 0, 3.0, d), init=(E0[None], I0[None]))
    E2, _ = wc.steady(q, wc.Protocol(3.0).pulse("AMY", 0, 3.0, -d), init=(E0[None], I0[None]))
    g_full = (E1[a] - E2[a]) / (2 * d)
    hE = q["c_EE"] * E0 - q["c_EI"] * I0 + q["P"] + E0 @ (q["G"] * q["W"].T)
    Sv = wc.S(hE[a], q["a_E"], q["th_E"])
    g_open = q["a_E"] * Sv * (1 - Sv) / (1 + Sv) ** 2
    w = {(s_, t_, o_): w_ for s_, t_, o_, w_ in wc.EDGES}
    return dict(
        Amy=float(r[i["Amy"]]), HR=float(r[i["HR"]]), SG=float(r[i["SG"]]), VS=float(r[i["VS"]]),
        VTA=float(r[i["VTA"]]), dVTA_dm=float(dvta),
        m_on=float(min(m_fold)), m_off=float(max(m_fold)), s_rest=float(s_rest),
        L_amy=float(1 - g_open / g_full),
        wc_dlpfc_acc_over_amy_acc=float(w[("dlPFC", "ACC", "I")] / w[("AMY", "ACC", "E")]),
        modelB=dict(w_reg=pb.w_reg, w_SV=pb.w_SV, w_SD=pb.w_SD, kappa=pb.kappa, w_SA_amy_to_SG=0.35,
                    VS_lambda_inputs=0.25 + 0.25, w_SS=pb.w_SS, s_in=0.8, w_s=pb.w_s, theta_s=pb.theta_s,
                    w_ms=pb.w_ms, tau_s=pb.tau_s, tau_m=pb.tau_m, tau_a=pb.tau_a, k_a=pb.k_a, g=pb.g,
                    tau_xi=pb.tau_xi, sigma_xi=pb.sigma_xi),
    )


# ------------------------------------------------------------------ declared values (rules in PROVENANCE.md)
def declared(inh):
    return dict(
        version="U1",
        fast=dict(beta=BETA, theta=THETA,
                  N_star=inh["Amy"], P_star=inh["HR"], S_star=inh["SG"], V_star=inh["VS"], D_star=inh["VTA"],
                  w_NP=inh["modelB"]["w_reg"], w_PN=0.5, th_N=0.0,
                  w_SN=inh["modelB"]["w_SA_amy_to_SG"],
                  w_VS=inh["modelB"]["w_SV"], w_DS=inh["modelB"]["w_SD"], kappa=inh["modelB"]["kappa"],
                  k_R=inh["modelB"]["VS_lambda_inputs"], w_DV=0.0, N_std=0.5),
        avoid=dict(v0=0.05, E_safe=1.0),
        hpa=dict(rho_F=1.0, rho_P=0.5, F_std=2.0),
        slow=dict(tau_q=1.0, tau_p=7.0, tau_m=inh["modelB"]["tau_m"], tau_a=inh["modelB"]["tau_a"],
                  k_a=inh["modelB"]["k_a"], k_e=1.0, xi_tau=inh["modelB"]["tau_xi"],
                  xi_sigma=inh["modelB"]["sigma_xi"], eps_share=0.5),
        rodent=dict(q_t90_days=14.0, eta_q10=0.30, p_after_21d=0.80, q_retention_21d=0.70),
        traits=dict(g=inh["modelB"]["g"], p0=1.0, eta=None, iota=None, Hr=1.0, kv=None),
        trait_sdlog=0.2,
        inputs=dict(hassle_mu=0.05, hassle_sd=0.05, hassle_tau=2.0, R_sd=0.1, R_tau=10.0,
                    epoch_rate_per_year=0.2, epoch_dur_median=90.0, epoch_dur_sdlog=0.7,
                    epoch_amp_median=0.3, epoch_amp_sdlog=0.5),
        gr=dict(gamma=0.25 * 24, k_R0=0.06, k_Rd=0.02, k_deg=0.2, K_F=0.5, F_scale=0.15),
        slow_s=dict(tau_s=inh["modelB"]["tau_s"], w_s=inh["modelB"]["w_s"], theta_s=inh["modelB"]["theta_s"],
                    w_ms=inh["modelB"]["w_ms"], w_SS=inh["modelB"]["w_SS"], w_in=inh["modelB"]["s_in"],
                    s_rest=inh["s_rest"]),
        readout=dict(AD_days=180, MDE_days=14, MAN_days=7, S_branch=0.5, pct_hi=97.5, pct_lo=2.5),
        inherited=inh,
    )


# ------------------------------------------------------------------ step A: fast circuit (closed form + fold)
def fast_circuit(P):
    f, inh = P["fast"], P["inherited"]
    Ns, Ps, Ss, Vs, Ds = f["N_star"], f["P_star"], f["S_star"], f["V_star"], f["D_star"]
    Re = 1.0 - P["avoid"]["v0"]
    fN, fP = BETA * Ns * (1 - Ns), BETA * Ps * (1 - Ps)
    # w_NN: total loop gain of N at baseline equals the WC amygdala's net loop gain
    L_np = f["w_NP"] * f["w_PN"] * fN * fP
    f["w_NN"] = max((inh["L_amy"] - L_np) / fN, 0.0)
    f["L_np"] = L_np
    iota = Fi(Ns) - f["w_NN"] * Ns + f["w_NP"] * Ps - f["th_N"]  # all tonic excitation of N is BLA-relayed
    f["th_P"] = Fi(Ps) + f["w_PN"] * Ns
    f["w_SP"] = inh["wc_dlpfc_acc_over_amy_acc"] * f["w_SN"]
    f["th_V"] = Fi(Vs) - (1 + f["kappa"] * Ds) * f["k_R"] * Re + f["w_VS"] * Ss
    f["th_D"] = Fi(Ds) - f["w_DV"] * Vs + f["w_DS"] * Ss
    # k_u: the standard stressor (u = 1) drives N to N_std at baseline
    Pstd = Fx(f["th_P"] - f["w_PN"] * f["N_std"])
    f["k_u"] = Fi(f["N_std"]) - f["w_NN"] * f["N_std"] - iota + f["w_NP"] * Pstd - f["th_N"]
    f["P_std"] = float(Pstd)

    # S fold: (w_SS, w_SD, th_S) so that S* holds at m = 0 and the low/high branches end at Model B's m folds
    Sgrid = np.linspace(1e-4, 1 - 1e-4, 20001)

    def m_curve(wSS, wSD):
        thS = Fi(Ss) - wSS * Ss - f["w_SN"] * Ns + f["w_SP"] * Ps + wSD * Ds
        D = (wSS * Sgrid + f["w_SN"] * Ns - f["w_SP"] * Ps + thS - Fi(Sgrid)) / wSD
        ok = (D > 1e-9) & (D < 1 - 1e-9)
        Dc = np.clip(D, 1e-9, 1 - 1e-9)
        V = Fx((1 + f["kappa"] * Dc) * f["k_R"] * Re - f["w_VS"] * Sgrid + f["th_V"])
        m = Fi(Dc) - f["w_DV"] * V + f["w_DS"] * Sgrid - f["th_D"]
        m[~ok] = np.nan
        return thS, m

    def folds(wSS, wSD):
        _, m = m_curve(wSS, wSD)
        dm = np.diff(m)
        sgn = np.sign(dm)
        ch = np.flatnonzero((sgn[:-1] < 0) & (sgn[1:] > 0))  # local minimum of m(S): low-branch end
        cx = np.flatnonzero((sgn[:-1] > 0) & (sgn[1:] < 0))  # local maximum: high-branch end
        if len(ch) == 0 or len(cx) == 0:
            return np.nan, np.nan
        return m[ch[0] + 1], m[cx[cx > ch[0]][0] + 1] if (cx > ch[0]).any() else np.nan

    target = np.array([inh["m_on"], inh["m_off"]])

    def resid(x):
        a, b = folds(np.exp(x[0]), np.exp(x[1]))
        r = np.array([a, b]) - target
        return np.where(np.isfinite(r), r, 10.0)

    best = None
    for w0 in [(1.2, 1.0), (1.5, 2.0), (2.0, 1.5), (1.0, 3.0), (2.5, 3.0)]:
        sol = least_squares(resid, np.log(w0), xtol=1e-12, ftol=1e-12)
        if best is None or sol.cost < best.cost:
            best = sol
    f["w_SS"], f["w_SD"] = float(np.exp(best.x[0])), float(np.exp(best.x[1]))
    f["th_S"], _ = m_curve(f["w_SS"], f["w_SD"])
    f["th_S"] = float(f["th_S"])
    mo, mf = folds(f["w_SS"], f["w_SD"])
    f["fold_m_on"], f["fold_m_off"] = float(mo), float(mf)
    P["traits"]["iota"] = float(iota)
    P["traits"]["kv"] = float(np.log((1 - P["avoid"]["v0"]) / P["avoid"]["v0"]))  # v = 0.5 at n = 1
    # slow-s ablation: Model B's s drives S through w_in; S has Model B's SG self-weight (no fast fold)
    sb = P["slow_s"]
    sb["th_S"] = float(Fi(Ss) - sb["w_SS"] * Ss - f["w_SN"] * Ns + f["w_SP"] * Ps + f["w_SD"] * Ds
                       - sb["w_in"] * sb["s_rest"])
    return P


def hpa(P):
    h, f = P["hpa"], P["fast"]
    h["h0"] = h["rho_F"] * 1.0 + (1 + h["rho_P"] * f["P_star"]) * 1.0  # F = 1 at baseline
    Fs = h["F_std"]
    h["k_F"] = (h["rho_F"] * Fs ** 2 + (1 + h["rho_P"] * f["P_std"]) * Fs - h["h0"]) / 2.0  # u = 1, n = 1
    g = P["gr"]
    x = (1.0 * g["F_scale"]) ** 4
    g["R_ref"] = g["k_R0"] / (g["k_Rd"] + g["k_deg"] * x / (g["K_F"] ** 4 + x))
    return P


def refs(P):
    P["refs"] = dict(N0=P["fast"]["N_star"], Nstd=P["fast"]["N_std"], F0=1.0)
    return P


# ------------------------------------------------------------------ step B: rodent plasticity kinetics
def baseline_state(P, B=1):
    tr = u1.nominal_traits(P, B)
    st = u1._new_state(P, tr, u1.DEFAULT_OPTS, B)
    st["s"] = np.full(B, P["slow_s"]["s_rest"])
    f = P["fast"]
    refs_ = dict(D0=np.full(B, f["D_star"]), Re0=np.full(B, 1 - P["avoid"]["v0"]), Nrest=np.full(B, f["N_star"]))
    return tr, st, refs_


def rodent_protocol(P, stress_days, rest_days, dt=0.1, opts=None):
    tr, st, rf = baseline_state(P)
    days = stress_days + rest_days
    u = np.zeros((1, days))
    u[:, :stress_days] = 1.0
    R = np.ones((1, days))
    xi = np.zeros((1, days))
    out = u1.simulate(P, tr, u, R, xi, opts=opts, dt=dt, state=st, refs=rf, record=("q", "p", "N", "F"),
                      dtype=np.float64)
    return out["rec"]


def set_kinetics(P, x):
    a, eta, chi, lam = np.exp(x)
    sl = P["slow"]
    sl["alpha_q"], sl["chi_p"] = float(a), float(chi)
    P["traits"]["eta"] = float(eta)
    f = P["fast"]
    E_e = 1 - P["avoid"]["v0"]
    sl["lam_q"] = float(lam)
    sl["eps_q"] = float(sl["eps_share"] * lam)
    sl["beta_q"] = float((1 - sl["eps_share"]) * lam / (E_e * 1.0 * f["P_star"]))


def kinetics_resid(x, P):
    set_kinetics(P, x)
    rd = P["rodent"]
    r = rodent_protocol(P, 120, 0)  # continuous standard stress
    q = r["q"][0]
    qss = q[-1]
    t90 = np.interp(0.9 * qss, q, np.arange(1, len(q) + 1))  # daily means: day k is index k-1
    r10 = rodent_protocol(P, 10, 21)  # Vyas et al. 2004: 10 d stress, 21 d recovery
    q10 = r10["q"][0, 9]
    ret = r10["q"][0, -1] / q10
    r21 = rodent_protocol(P, 21, 0)  # Radley et al. 2005: 21 d stress
    p21 = r21["p"][0, 20]
    return np.array([(t90 - rd["q_t90_days"]) / 7.0, (P["traits"]["eta"] * q10 - rd["eta_q10"]) / 0.3,
                     (p21 - rd["p_after_21d"]) / 0.2, (ret - rd["q_retention_21d"]) / 0.3])


def kinetics(P):
    x0 = np.log([0.08, 0.35, 0.25, 0.017])
    sol = least_squares(kinetics_resid, x0, args=(P,), xtol=1e-10, ftol=1e-12, diff_step=1e-4)
    set_kinetics(P, sol.x)
    P["calibration_residuals_kinetics"] = sol.fun.tolist()
    return P


# ------------------------------------------------------------------ step B2: healthy population on the S low branch
def s_branches_at_rest(P, tr, st):
    """For each subject at rest (m = 0): (S from a low start, S from a high start)."""
    B = len(tr["g"])
    fast = u1.Fast(P, tr, u1.DEFAULT_OPTS)
    zero = np.zeros(B)
    u = np.full(B, P["inputs"]["hassle_mu"])
    lo = st["r"].copy()
    lo[2], lo[4] = P["fast"]["S_star"] * 0.5, P["fast"]["D_star"]
    hi = st["r"].copy()
    hi[2], hi[4] = 0.97, 0.02
    rl, *_ = fast.solve(lo, st["q"], st["p"], zero, st["s"], u, np.ones(B), maxit=200000)
    rh, *_ = fast.solve(hi, st["q"], st["p"], zero, st["s"], u, np.ones(B), maxit=200000)
    return rl[2], rh[2]


def healthy_branch_rule(P, n=2000, target=0.975):
    """H3: in the unstressed trait population the S low branch is the only rest state for >= 97.5 % of draws.
    theta_S is lowered by the smallest delta that achieves this (hysteresis width from Model B unchanged)."""
    rng = np.random.default_rng(31)
    tr = u1.sample_traits(P, n, rng)
    st, _ = u1.rest_state(P, tr)  # the threat side (q, p, N, P) does not depend on S
    th0 = P["fast"]["th_S"]

    def frac_unique(delta):
        P["fast"]["th_S"] = th0 - delta
        lo, hi = s_branches_at_rest(P, tr, st)
        return float(np.mean((lo < 0.5) & (hi < 0.5)))
    f0 = frac_unique(0.0)
    a, b = 0.0, 0.5
    if f0 < target:
        for _ in range(30):
            c = 0.5 * (a + b)
            a, b = (a, c) if frac_unique(c) >= target else (c, b)
        delta = b
    else:
        delta = 0.0
    fin = frac_unique(delta)
    P["fast"]["th_S"] = th0 - delta
    P["fast"]["th_S_modelB_geometry"] = th0
    P["fast"]["th_S_shift_H3"] = delta
    return P, dict(frac_unique_low_before=f0, frac_unique_low_after=fin, delta=delta, n=n)


def fold_positions_at_rest(P):
    """m at which the S low branch ends (m_on) and the high branch ends (m_off), trait-mean subject at rest."""
    tr = u1.nominal_traits(P, 1)
    st, _ = u1.rest_state(P, tr)
    fast = u1.Fast(P, tr, u1.DEFAULT_OPTS)
    u = np.full(1, P["inputs"]["hassle_mu"])
    r = st["r"].copy()
    m_on = m_off = None
    for mval in np.arange(0.0, -3.0, -0.001):
        r, *_ = fast.solve(r, st["q"], st["p"], np.full(1, mval), st["s"], u, np.ones(1), maxit=200000)
        if r[2, 0] > 0.5:
            m_on = float(mval)
            break
    if m_on is not None:
        for mval in np.arange(m_on, 3.0, 0.001):
            r, *_ = fast.solve(r, st["q"], st["p"], np.full(1, mval), st["s"], u, np.ones(1), maxit=200000)
            if r[2, 0] < 0.5:
                m_off = float(mval)
                break
    return dict(m_on=m_on, m_off=m_off)


# ------------------------------------------------------------------ step C: healthy population thresholds
def _healthy_chunk(args):
    P, seed, B, days, burn = args
    rng = np.random.default_rng(seed)
    tr = u1.sample_traits(P, B, rng)
    u, R, xi, _ = u1.make_inputs(P, B, days + burn, rng, chronic=False)
    out = u1.simulate(P, tr, u, R, xi, dt=0.2, record=("N", "V", "D", "S", "q", "p", "F", "m", "v"),
                      record_from=burn)
    return {k: v for k, v in out["rec"].items()}, out["n_unconverged"]


def thresholds(P, B=1000, years=15, burn=365, workers=10):
    chunks = [(P, 1000 + i, B // workers, years * 365, burn) for i in range(workers)]
    with Pool(workers) as pool:
        res = pool.map(_healthy_chunk, chunks)
    rec = {k: np.concatenate([r[0][k] for r in res]) for k in res[0][0]}
    ro = P["readout"]
    from scipy.ndimage import minimum_filter1d
    # episode statistic per subject: the highest level the variable stays above for the required duration
    ad_stat = minimum_filter1d(rec["N"].astype(float), ro["AD_days"], axis=1, mode="constant", cval=-np.inf).max(1)
    Dm = np.where(rec["S"] > ro["S_branch"], -np.inf, rec["D"].astype(float))
    man_stat = minimum_filter1d(Dm, ro["MAN_days"], axis=1, mode="constant", cval=-np.inf).max(1)
    ro["theta_N"] = float(np.percentile(ad_stat, ro["pct_hi"]))
    ro["theta_D"] = float(np.percentile(man_stat, ro["pct_hi"]))
    ro["theta_V"] = float(np.percentile(rec["V"], ro["pct_lo"]))
    ro["theta_rule"] = ("theta_N, theta_D: 97.5th percentile across reference subjects of the highest level held for the "
                        "episode duration (180 d; 7 d with S low) within 15 years; theta_V: 2.5th percentile of daily V")
    ro["theta_N_daily_pct97.5"] = float(np.percentile(rec["N"], ro["pct_hi"]))
    ro["theta_D_daily_pct97.5"] = float(np.percentile(rec["D"], ro["pct_hi"]))
    summ = {k: dict(mean=float(rec[k].mean()), sd=float(rec[k].std()), p2_5=float(np.percentile(rec[k], 2.5)),
                    p97_5=float(np.percentile(rec[k], 97.5))) for k in rec}
    eps = u1.readouts(P, rec)
    summ["readout_rates_in_reference_population"] = dict(
        AD=float(np.mean([len(e["AD"]) > 0 for e in eps])), MDE=float(np.mean([len(e["MDE"]) > 0 for e in eps])),
        MAN=float(np.mean([len(e["MAN"]) > 0 for e in eps])), S_high_frac=float(np.mean(rec["S"] > 0.5)))
    summ["n_unconverged_steps"] = int(sum(r[1] for r in res))
    return P, summ


# ------------------------------------------------------------------ step D: healthy checks
def checks(P):
    rep = {}
    f = P["fast"]
    # 1. unique fast fixed point at baseline (random starts)
    tr, st, rf = baseline_state(P, 200)
    rng = np.random.default_rng(7)
    fast = u1.Fast(P, tr, u1.DEFAULT_OPTS)
    r0 = rng.uniform(0, 1, (5, 200))
    zero = np.zeros(200)
    for uval in (0.0, P["inputs"]["hassle_mu"], 1.0):
        r, *_ = fast.solve(r0.copy(), zero, np.ones(200), zero, st["s"], np.full(200, uval), np.ones(200),
                           maxit=200000)
        rep[f"fast_fixed_point_spread_u{uval}"] = float(np.max(r.max(1) - r.min(1)))
    # with full sensitisation and reduced reserve (worst case the slow layer can reach): fast N-P uniqueness
    for qv, pv in [(1.0, 1.0), (1.0, 0.5), (0.0, 0.5)]:
        r, *_ = fast.solve(r0.copy(), np.full(200, qv), np.full(200, pv), zero, st["s"], zero, np.ones(200),
                           maxit=200000)
        rep[f"fast_NP_spread_q{qv}_p{pv}"] = float(np.max(r[:2].max(1) - r[:2].min(1)))
    # 2. Hopf point of the reward controller at trait means (rest state)
    trm = u1.nominal_traits(P, 1)
    st1, rf1 = u1.rest_state(P, trm)
    fast1 = u1.Fast(P, trm, u1.DEFAULT_OPTS)
    dm = 1e-5
    u_h = np.full(1, P["inputs"]["hassle_mu"])
    rp, *_ = fast1.solve(st1["r"].copy(), st1["q"], st1["p"], np.full(1, dm), st1["s"], u_h, np.ones(1))
    rm, *_ = fast1.solve(st1["r"].copy(), st1["q"], st1["p"], np.full(1, -dm), st1["s"], u_h, np.ones(1))
    dDdm = float((rp[4, 0] - rm[4, 0]) / (2 * dm))
    sl = P["slow"]
    P["derived"] = dict(dD_dm=dDdm, g_hopf=float((1 + sl["tau_m"] / sl["tau_a"]) / dDdm),
                        rest_q=float(st1["q"][0]), rest_p=float(st1["p"][0]),
                        rest_rates=st1["r"][:, 0].tolist(), rest_v=None)
    # 3. unique slow equilibrium at trait means (u = 0 and u = hassle mean): many starts, deterministic
    for uval in (0.0, P["inputs"]["hassle_mu"]):
        starts = [(q0, p0, m0, Shi) for q0 in (0.0, 0.5, 1.0) for p0 in (0.5, 1.0) for m0 in (-0.5, 0.0, 0.5)
                  for Shi in (False, True)]
        B = len(starts)
        trB = u1.nominal_traits(P, B)
        stB = u1._new_state(P, trB, u1.DEFAULT_OPTS, B)
        stB["q"] = np.array([s_[0] for s_ in starts])
        stB["p"] = np.array([s_[1] for s_ in starts])
        stB["m"] = np.array([s_[2] for s_ in starts])
        stB["r"][2] = np.where([s_[3] for s_ in starts], 0.95, f["S_star"])
        rfB = dict(D0=np.full(B, rf1["D0"][0]), Re0=np.full(B, rf1["Re0"][0]), Nrest=np.full(B, rf1["Nrest"][0]))
        days = 4000
        out = u1.simulate(P, trB, np.full((B, days), uval), np.ones((B, days)), np.zeros((B, days)), dt=0.25,
                          state=stB, refs=rfB, record=("N", "S", "q", "p", "m"), dtype=np.float64)
        fin = {k: v[:, -1] for k, v in out["rec"].items()}
        rep[f"slow_final_spread_u{uval}"] = {k: float(v.max() - v.min()) for k, v in fin.items()}
        rep[f"slow_final_mean_u{uval}"] = {k: float(v.mean()) for k, v in fin.items()}
    # 4. single 1-day standard stressor: threat output and cortisol return within 1-3 days
    days = 30
    u = np.full((1, days), P["inputs"]["hassle_mu"])
    u[0, 5] = 1.0
    out = u1.simulate(P, trm, u, np.ones((1, days)), np.zeros((1, days)), dt=0.1, state=st1, refs=rf1,
                      record=("N", "F", "q", "p"), dtype=np.float64)
    rec = {k: v[0] for k, v in out["rec"].items()}
    for k in ("N", "F"):
        base, peak = rec[k][4], rec[k][5]
        exc = (rec[k] - base) / (peak - base)
        rep[f"single_stressor_{k}_excursion_fraction_day+1..+3"] = exc[6:9].tolist()
        rep[f"single_stressor_{k}_residual_day+10"] = float(exc[15])
    rep["single_stressor_q_gain"] = float(rec["q"][6] - rec["q"][4])
    # 5. rodent protocols reproduced
    r10 = rodent_protocol(P, 10, 21)
    r21 = rodent_protocol(P, 21, 21)
    rc = rodent_protocol(P, 120, 0)
    rep["rodent"] = dict(
        q_after_10d=float(r10["q"][0, 9]), eta_q10=float(P["traits"]["eta"] * r10["q"][0, 9]),
        q_retention_after_21d_recovery=float(r10["q"][0, -1] / r10["q"][0, 9]),
        p_after_21d=float(r21["p"][0, 20]), p_after_21d_recovery=float(r21["p"][0, -1]),
        q_continuous_120d=float(rc["q"][0, -1]),
        N_after_10d_stress_and_21d_recovery=float(r10["N"][0, -1]),
        F_peak_during_stress=float(rc["F"][0].max()))
    return P, rep


def healthy_course_check(P, seeds=20, years=15):
    """Trait-mean subjects with everyday hassles only (no chronic stress): readouts over 15 years."""
    B = seeds
    tr = u1.nominal_traits(P, B)
    rng = np.random.default_rng(42)
    burn = 365
    u, R, xi, _ = u1.make_inputs(P, B, years * 365 + burn, rng, chronic=False)
    out = u1.simulate(P, tr, u, R, xi, dt=0.2, record=("N", "S", "V", "D", "m"), record_from=burn)
    eps = u1.readouts(P, out["rec"])
    return dict(n_subjects=B, any_AD=int(sum(len(e["AD"]) > 0 for e in eps)),
                any_MDE=int(sum(len(e["MDE"]) > 0 for e in eps)),
                any_MAN=int(sum(len(e["MAN"]) > 0 for e in eps)),
                S_high_days_frac=float(np.mean(out["rec"]["S"] > 0.5)),
                N_above_thr_frac=float(np.mean(out["rec"]["N"] > P["readout"]["theta_N"])),
                m_sd=float(out["rec"]["m"].std()), m_min=float(out["rec"]["m"].min()))


def main():
    t0 = time.time()
    inh = inherited()
    P = declared(inh)
    P = fast_circuit(P)
    P = hpa(P)
    P = refs(P)
    P = kinetics(P)
    P, h3 = healthy_branch_rule(P)
    P, rep = checks(P)
    rep["H3_healthy_population_branch"] = h3
    rep["S_fold_positions_at_rest_trait_mean"] = fold_positions_at_rest(P)
    P["derived"]["S_fold_at_rest"] = rep["S_fold_positions_at_rest_trait_mean"]
    P["calibration_notes"] = [
        "Pass 1 (w_DV = 0.25, daily-percentile thresholds, theta_S from Model B fold geometry) failed two healthy checks: "
        "20/20 trait-mean subjects met the manic readout in 15 years, and 38 % of unstressed sampled subjects had the S "
        "high branch at rest (p0 trait, via N and P). No outcome simulation had been run.",
        "Pass 2: w_DV = 0 (Model B has no VS -> VTA edge); H3 rule shifts theta_S; duration-aware thresholds over a "
        "5-year reference window. Check: 1/20 trait-mean healthy subjects met the manic readout in 15 years.",
        "Pass 3: reference window lengthened to 15 years (the analysis horizon), so the 2.5 % false-positive rate per "
        "subject applies to the 15-year runs."]
    P, summ = thresholds(P)
    rep["healthy_reference_population"] = summ
    rep["healthy_trait_mean_15y"] = healthy_course_check(P)
    rep["runtime_s"] = time.time() - t0
    (HERE / "frozen_params.json").write_text(json.dumps(P, indent=1, sort_keys=True))
    (HERE / "results" / "calibration_report.json").write_text(json.dumps(rep, indent=1))
    print(json.dumps({k: P[k] for k in ("fast", "hpa", "slow", "traits", "readout", "derived", "refs")}, indent=1))
    print(json.dumps(rep, indent=1))


if __name__ == "__main__":
    main()
