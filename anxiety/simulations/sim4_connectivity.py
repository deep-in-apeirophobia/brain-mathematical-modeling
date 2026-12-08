"""Simulation 4: BOLD functional connectivity at rest and inside the anxious state."""

import numpy as np

import style
import wc_anx as m
from sim3_safety import anxious_states

N = 40
T = 320.0          # 20 s burn-in for the haemodynamics, then 300 s of BOLD at TR = 1 s
PAIRS = [("BLA", "vmPFC"), ("AI", "BLA"), ("AI", "dACC"), ("BLA", "dACC"), ("BNST", "vmPFC"), ("AI", "BNST"),
         ("BNST", "LC")]


T_STATE = 80.0     # scans that start inside the anxious state: 20 s burn-in, then 60 s


def scan(p, seed, init=None, n=N, T=T):
    t, E, _ = m.simulate(p, m.Protocol(T), n=n, seed=seed, record_every=10, init=init)
    y = m.bold(t, E, burn=20.0)
    in_state = (E[t >= 20.0][:, :, m.IDX["BNST"]] > m.UP).mean(axis=0)
    return m.fc(y), in_state


def main():
    H, A = m.healthy(), m.anxiety()
    out = {"regions": m.REGIONS, "settings": {"trials": N, "seconds": T - 20.0, "state_seconds": T_STATE - 20.0}}
    fh, _ = scan(H, 1)
    fa, frac = scan(A, 1, n=2 * N)
    quiet = frac < 0.05                    # rest scans with less than 5% of the time in the anxious state
    E0, I0, a0 = anxious_states(A, 5 * N, 2)
    fs, frac_s = scan(A, 3, init=(E0, I0, a0), n=len(E0), T=T_STATE)
    stayed = frac_s > 0.9                  # scans that stay in the anxious state for 90% of the time
    out["rest_state_share"] = float(frac.mean())
    mats = {"healthy": m.fisher_mean(fh), "anxiety_rest": m.fisher_mean(fa[quiet]),
            "anxiety_state": m.fisher_mean(fs[stayed])}
    out["fc"] = {k: v.tolist() for k, v in mats.items()}
    out["counts"] = {"rest_quiet": int(quiet.sum()), "rest_total": 2 * N, "state_stayed": int(stayed.sum()),
                     "state_total": int(len(E0))}
    out["pairs"] = {f"{a}-{b}": {k: float(v[m.IDX[a], m.IDX[b]]) for k, v in mats.items()} for a, b in PAIRS}
    style.save_results("sim4_connectivity", out)
    figure(out)


def figure(out):
    plt = style.plt
    h = np.array(out["fc"]["healthy"])
    r = np.array(out["fc"]["anxiety_rest"]) - h
    s = np.array(out["fc"]["anxiety_state"]) - h
    fig, axes = plt.subplots(1, 3, figsize=(7.4, 2.9), layout="constrained")
    for ax, mat, vmax, letter, title in ((axes[0], h, 1.0, "a", "Healthy, rest"),
                                         (axes[1], r, 0.5, "b", "Anxiety minus healthy, rest"),
                                         (axes[2], s, 0.5, "c", "Anxious state minus healthy")):
        shown = mat.copy()
        np.fill_diagonal(shown, np.nan)
        im = ax.imshow(shown, cmap=style.DIVERGING, vmin=-vmax, vmax=vmax)
        ax.set_xticks(range(m.N), m.REGIONS, rotation=90)
        ax.set_yticks(range(m.N), m.REGIONS if letter == "a" else [""] * m.N)
        ax.grid(visible=False)
        style.panel_label(ax, letter, title)
        plt.colorbar(im, ax=ax, shrink=0.75)
    style.save(fig, "sim4_connectivity")


if __name__ == "__main__":
    main()
