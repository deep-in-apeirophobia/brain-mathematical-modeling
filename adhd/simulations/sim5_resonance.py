"""Simulation 5: stochastic resonance and the moderate brain arousal model.

The bistable circuit of simulation 2 is used as a detector. On half the trials a weak
cue (below the deterministic ignition threshold at every gain tested) is applied for
50 ms; a "yes" response means the circuit ignited (E > 0.5 at 400 ms). External noise
enters with the input (an Ornstein–Uhlenbeck current, tau = 5 ms, SD sigma_ext), so it
passes through the gain-modulated sigmoid. Detection is scored as d'.

Sikström & Söderlund (2007) predict an inverted U in noise whose peak moves to higher
noise when gain is low, so that the same added noise helps a low-gain circuit and hurts
a high-gain one. Whether the circuit shows this depends on how gain is defined, so both
definitions are run.
"""

import numpy as np
import matplotlib.pyplot as plt
from scipy.stats import norm

import style
from style import ADHD, CONTROL, INK_2, MUTED
from wc import BISTABLE, sigmoid

SIGMA_INT = 0.03
TAU_N = 5.0
T_ON, T_DUR, T_END = 50.0, 50.0, 400.0
NOISE = np.round(np.linspace(0.0, 1.2, 25), 3)
N = 3000


def S_E(x, G, mode):
    """Excitatory sigmoid under the two definitions of gain.
    slope: G scales the slope around a fixed threshold (Wilson–Cowan's a_E), as in sims 1–4.
    input: G multiplies the input with the bias fixed (Servan-Schreiber et al. 1990;
           Sikström & Söderlund 2007), so the effective threshold theta/G rises as G falls."""
    p = BISTABLE
    if mode == "slope":
        return sigmoid(x, p.a_E, p.theta_E, G)
    return sigmoid(G * x, p.a_E, p.theta_E)


def S_I(x, G, mode):
    p = BISTABLE
    if mode == "slope":
        return sigmoid(x, p.a_I, p.theta_I, G)
    return sigmoid(G * x, p.a_I, p.theta_I)


def ignition_threshold(G, mode, dt=0.1):
    """Smallest 50 ms cue that ignites the noiseless circuit."""
    def ignites(A):
        E = I = 0.0
        p = BISTABLE
        for k in range(int(T_END / dt)):
            t = k * dt
            P = A if T_ON <= t < T_ON + T_DUR else 0.0
            dE = (-E + S_E(p.w_EE * E - p.w_EI * I + P, G, mode)) / p.tau_E
            dI = (-I + S_I(p.w_IE * E - p.w_II * I, G, mode)) / p.tau_I
            E += dt * dE; I += dt * dI
        return E > 0.5
    lo, hi = 0.0, 6.0
    for _ in range(30):
        mid = (lo + hi) / 2
        lo, hi = (lo, mid) if ignites(mid) else (mid, hi)
    return hi


def detect(G, A, sigma_ext, seed, mode, dt=0.5):
    """Returns (hit rate, false-alarm rate) over N signal and N noise-only trials."""
    rng = np.random.default_rng(seed)
    p = BISTABLE
    n = 2 * N
    amp = np.r_[np.full(N, A), np.zeros(N)]
    E = np.zeros(n); I = np.zeros(n); eta = sigma_ext * rng.standard_normal(n)
    qE = SIGMA_INT * np.sqrt(dt / p.tau_E); qI = SIGMA_INT * np.sqrt(dt / p.tau_I)
    a_n = np.exp(-dt / TAU_N); b_n = sigma_ext * np.sqrt(1 - a_n ** 2)
    for k in range(int(T_END / dt)):
        t = k * dt
        P = (amp if T_ON <= t < T_ON + T_DUR else 0.0) + eta
        dE = (-E + S_E(p.w_EE * E - p.w_EI * I + P, G, mode)) / p.tau_E
        dI = (-I + S_I(p.w_IE * E - p.w_II * I, G, mode)) / p.tau_I
        E = E + dt * dE + qE * rng.standard_normal(n)
        I = I + dt * dI + qI * rng.standard_normal(n)
        eta = a_n * eta + b_n * rng.standard_normal(n)
    yes = E > 0.5
    return yes[:N].mean(), yes[N:].mean()


def dprime(h, fa, n=N):
    h = np.clip(h, 0.5 / n, 1 - 0.5 / n); fa = np.clip(fa, 0.5 / n, 1 - 0.5 / n)
    return norm.ppf(h) - norm.ppf(fa)


MODES = {"slope": "(a) Gain as sigmoid slope (Wilson–Cowan)",
         "input": "(b) Gain on the input (Sikström & Söderlund)"}
GAINS = [(0.8, ADHD, "G = 0.8"), (1.0, CONTROL, "G = 1.0")]
AMBIENT, ADDED = 0.2, 0.3


def main():
    out = {"modes": {}, "ambient": AMBIENT, "added": ADDED,
           "settings": {"sigma_int": SIGMA_INT, "tau_noise_ms": TAU_N, "n_trials": N}}
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 2.7), constrained_layout=True, sharey=True)
    for ax, (mode, title) in zip(axes, MODES.items()):
        thr = {G: ignition_threshold(G, mode) for G, _, _ in GAINS}
        A = 0.8 * min(thr.values())
        res = {}
        for G, col, lab in GAINS:
            d = []
            for i, s_ in enumerate(NOISE):
                h, fa = detect(G, A, s_, seed=10 * i + int(100 * G), mode=mode)
                d.append(float(dprime(h, fa)))
            d = np.array(d)
            k = int(np.argmax(d))
            change = float(np.interp(AMBIENT + ADDED, NOISE, d) - np.interp(AMBIENT, NOISE, d))
            res[str(G)] = {"dprime": d.tolist(), "best_sigma": float(NOISE[k]),
                           "best_dprime": float(d[k]), "dprime_change_added_noise": change}
            ax.plot(NOISE, d, color=col, lw=2.0, label=f"{lab}  (Δd′ = {change:+.2f})")
            ax.plot(NOISE[k], d[k], "o", ms=6, mfc=col, mec="white", mew=1.2, zorder=5)
        for x in (AMBIENT, AMBIENT + ADDED):
            ax.axvline(x, color=MUTED, lw=0.8, ls="--")
        ax.text(AMBIENT + 0.03, 0.1, "ambient", color=INK_2, fontsize=6.5, rotation=90, va="bottom")
        ax.text(AMBIENT + ADDED + 0.03, 0.1, "+ added noise", color=INK_2, fontsize=6.5,
                rotation=90, va="bottom")
        ax.set_xlim(0, NOISE[-1])
        ax.legend(loc="upper right", fontsize=6.8, title="Δd′: ambient → + added", title_fontsize=6.5)
        ax.set_xlabel("external noise SD (input units)")
        ax.set_title(title, loc="left", fontsize=8.5)
        out["modes"][mode] = {"thresholds": {str(k): v for k, v in thr.items()}, "cue": A,
                              "results": res}
    axes[0].set_ylabel("detection d′")
    style.save(fig, "sim5_resonance")
    style.save_results("sim5_resonance", out)
    for m, v in out["modes"].items():
        print(m, v["thresholds"], {g: (r["best_sigma"], round(r["best_dprime"], 2),
                                       round(r["dprime_change_added_noise"], 2))
                                   for g, r in v["results"].items()})


if __name__ == "__main__":
    main()
