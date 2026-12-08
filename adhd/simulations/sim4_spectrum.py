"""Simulation 4: the EEG aperiodic exponent of a Wilson–Cowan circuit.

Field-potential proxy: the summed synaptic currents onto the excitatory population,
an AMPA-filtered copy of E plus a GABA_A-filtered copy of I (Mazzoni et al. 2008;
Gao et al. 2017). The spectrum is computed exactly for the circuit linearised around its
resting state, and checked against a nonlinear stochastic run.

The exponent chi is the slope of a straight-line fit to log10 power vs log10 frequency
over 2–40 Hz (specparam "fixed" mode; the regime is overdamped, so there is no peak).
The background drive is chosen so the control circuit (G = 1) has chi = 1.51, the
typically developing group mean of Robertson et al. (2019).
"""

import numpy as np
import matplotlib.pyplot as plt
from scipy.optimize import brentq
from scipy.signal import welch

import style
from style import ADHD, CONTROL, INK_2, MUTED, TREATED
from wc import WCParams, fixed_points, jacobian, sigmoid

SPEC = WCParams(w_EE=2.0, w_EI=2.5, w_IE=3.0, w_II=3.0, theta_I=2.0)
SIGMA = 0.05
AMPA = (0.1, 2.0)   # rise, decay (ms)
GABA = (0.5, 10.0)
F = np.linspace(1, 80, 800)
FIT = (2.0, 40.0)
CHI_TD, CHI_ADHD = 1.51, 1.67   # Robertson et al. 2019, 3-7-year-olds


def kernel(w, tr, td):
    return 1.0 / ((1 + 1j * w * tr) * (1 + 1j * w * td))


def lfp_spectrum(p, P):
    stable = [z for z, k in fixed_points(p, P=P) if k == "stable"]
    if len(stable) != 1:
        return None
    E, I = stable[0]
    J = jacobian(E, I, p, P)
    B = np.diag([SIGMA / np.sqrt(p.tau_E), SIGMA / np.sqrt(p.tau_I)])
    out = np.empty(len(F))
    for i, f in enumerate(F):
        w = 2 * np.pi * f / 1000.0
        M = np.linalg.inv(1j * w * np.eye(2) - J)
        c = np.array([p.w_EE * kernel(w, *AMPA), p.w_EI * kernel(w, *GABA)])
        out[i] = np.real(c @ M @ B @ B.T @ M.conj().T @ c.conj())
    return out


def exponent(S, f=F):
    m = (f >= FIT[0]) & (f <= FIT[1])
    slope, icpt = np.polyfit(np.log10(f[m]), np.log10(S[m]), 1)
    return -slope, icpt


def knee_fit(S, f=F, lo=1.0, hi=80.0):
    """specparam 'knee' mode: log10 P = b - log10(k + f^chi). Returns (chi, knee in Hz)."""
    from scipy.optimize import curve_fit
    m = (f >= lo) & (f <= hi)
    model = lambda x, b, k, c: b - np.log10(k + x ** c)
    (b, k, c), _ = curve_fit(model, f[m], np.log10(S[m]), p0=[0, 100, 2],
                             bounds=([-10, 0, 0.5], [10, 1e6, 6]), maxfev=20000)
    return float(c), float(k ** (1 / c))


def chi(G, g_inh, P):
    S = lfp_spectrum(SPEC.with_(G=G, w_EI=SPEC.w_EI * g_inh), P)
    return np.nan if S is None else exponent(S)[0]


def simulate_lfp(p, P, T=60000.0, n=16, dt=0.1, seed=3):
    """Nonlinear Euler–Maruyama run; synaptic currents as two first-order filters each."""
    rng = np.random.default_rng(seed)
    (E, I), _ = [(z, k) for z, k in fixed_points(p, P=P) if k == "stable"][0]
    E = np.full(n, E); I = np.full(n, I)
    xa = np.zeros((2, n)); xg = np.zeros((2, n))
    xa[:] = E; xg[:] = I
    every = 10  # record at 1 kHz
    steps = int(T / dt)
    rec = np.empty((steps // every, n))
    qE = SIGMA * np.sqrt(dt / p.tau_E); qI = SIGMA * np.sqrt(dt / p.tau_I)
    for k in range(steps):
        dE = (-E + sigmoid(p.w_EE * E - p.w_EI * I + P, p.a_E, p.theta_E, p.G)) / p.tau_E
        dI = (-I + sigmoid(p.w_IE * E - p.w_II * I, p.a_I, p.theta_I, p.G)) / p.tau_I
        E = E + dt * dE + qE * rng.standard_normal(n)
        I = I + dt * dI + qI * rng.standard_normal(n)
        xa[0] += dt * (E - xa[0]) / AMPA[0]; xa[1] += dt * (xa[0] - xa[1]) / AMPA[1]
        xg[0] += dt * (I - xg[0]) / GABA[0]; xg[1] += dt * (xg[0] - xg[1]) / GABA[1]
        if k % every == 0:
            rec[k // every] = p.w_EE * xa[1] + p.w_EI * xg[1]
    rec = rec[2000:]  # drop 2 s of transient
    f, Pxx = welch(rec, fs=1000.0, nperseg=4000, axis=0)
    return f, Pxx.mean(axis=1)


def main():
    # chi peaks near P = 2.2 (E at mid-sigmoid); calibrate on the rising branch
    P_rest = brentq(lambda P: chi(1.0, 1.0, P) - CHI_TD, 1.6, 2.0, xtol=1e-4)
    try:
        G_adhd_early = brentq(lambda G: chi(G, 1.0, P_rest) - CHI_ADHD, 1.0, 1.6, xtol=1e-4)
    except ValueError:
        G_adhd_early = None

    Gs = np.linspace(0.80, 1.25, 46)
    gs = np.linspace(0.6, 1.4, 41)
    grid = np.array([[chi(G, g, P_rest) for g in gs] for G in Gs])
    chi_vs_G = {f"{G:.2f}": float(chi(G, 1.0, P_rest)) for G in (0.8, 0.85, 0.9, 1.0, 1.1, 1.2)}
    span_g = float(np.nanmax(grid[np.argmin(abs(Gs - 1.0))]) - np.nanmin(grid[np.argmin(abs(Gs - 1.0))]))
    span_G = float(np.nanmax(grid[:, np.argmin(abs(gs - 1.0))]) - np.nanmin(grid[:, np.argmin(abs(gs - 1.0))]))

    fig, axes = plt.subplots(1, 2, figsize=(7.2, 2.8), constrained_layout=True)
    ax = axes[0]
    curves = [(0.85, ADHD, "G = 0.85"), (1.0, CONTROL, "G = 1.0"), (1.15, TREATED, "G = 1.15")]
    ref = None
    knees = {}
    for G, col, lab in curves:
        S = lfp_spectrum(SPEC.with_(G=G), P_rest)
        knees[f"{G:.2f}"] = dict(zip(("chi_knee_mode", "knee_hz"), knee_fit(S)))
        if ref is None:
            ref = S[np.argmin(abs(F - 2))]
        S = S / ref
        c, _ = exponent(S)
        ax.loglog(F, S, color=col, lw=1.6, label=f"{lab}  (χ = {c:.2f})")
    fsim, Psim = simulate_lfp(SPEC.with_(G=1.0), P_rest)
    keep = (fsim >= 1) & (fsim <= 80)
    S1 = lfp_spectrum(SPEC.with_(G=1.0), P_rest)
    scale = np.interp(10, F, S1) / np.interp(10, fsim, Psim) / ref
    chi_sim = exponent(Psim[keep], fsim[keep])[0]
    ax.loglog(fsim[keep], Psim[keep] * scale, color=INK_2, lw=0.6, alpha=0.8,
              label=f"nonlinear run, G = 1  (χ = {chi_sim:.2f})")
    ax.legend(loc="lower left", fontsize=6.8)
    ax.text(0.97, 0.97, "fit range 2–40 Hz (shaded)", color=INK_2, fontsize=6.5,
            transform=ax.transAxes, ha="right", va="top")
    ax.axvspan(*FIT, color=MUTED, alpha=0.08, lw=0)
    ax.set_xlim(1, 80)
    ax.set_xlabel("frequency (Hz)"); ax.set_ylabel("power (relative to 2 Hz)")
    ax.set_title("(a) Field-potential spectra", loc="left")

    ax = axes[1]
    im = ax.pcolormesh(gs, Gs, grid, cmap="Blues", shading="auto")
    cs = ax.contour(gs, Gs, grid, levels=[1.40, 1.45, CHI_TD, 1.60, CHI_ADHD, 1.75],
                    colors=[MUTED, MUTED, CONTROL, MUTED, ADHD, MUTED],
                    linewidths=[0.6, 0.6, 1.6, 0.6, 1.6, 0.6])
    ax.clabel(cs, fmt="%.2f", fontsize=6.5)
    ax.plot(1.0, 1.0, "o", ms=7, mfc=CONTROL, mec="white", mew=1.2)
    ax.text(1.03, 0.985, "control", color=INK_2, fontsize=7, va="top")
    ax.set_xlabel("inhibitory strength (× w_EI)"); ax.set_ylabel("neural gain G")
    ax.grid(False)
    cb = fig.colorbar(im, ax=ax, shrink=0.9)
    cb.set_label("aperiodic exponent χ (2–40 Hz)")
    cb.outline.set_visible(False)
    ax.set_title("(b) Exponent tracks gain, not inhibition", loc="left")
    style.save(fig, "sim4_spectrum")

    out = {"P_rest": P_rest, "chi_control": CHI_TD, "chi_adhd_robertson": CHI_ADHD,
           "G_for_chi_adhd": G_adhd_early, "chi_vs_G": chi_vs_G,
           "chi_nonlinear_sim_G1": float(chi_sim), "knee_mode": knees,
           "chi_range_over_inhibition_0.6_1.4_at_G1": span_g,
           "chi_range_over_G_0.8_1.25_at_g1": span_G,
           "settings": {"fit_hz": FIT, "sigma": SIGMA, "ampa_ms": AMPA, "gaba_ms": GABA}}
    style.save_results("sim4_spectrum", out)
    print(out)


if __name__ == "__main__":
    main()
