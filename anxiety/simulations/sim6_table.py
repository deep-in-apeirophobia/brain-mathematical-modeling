"""Tabulate the fast circuit for the slow layer of Simulation 6.

For threat sensitisation x, regulatory loss y and the strength a of the day's threat, the table holds
the mean BNST activity from threat onset to 18 s after the threat (the BNST load) and the share of trials
that stay in the anxious state. Written to results/sim6_table.npz (several minutes).
"""

import numpy as np

import style
import wc_anx as m
from sim1_threat import STATE_T

XS = np.round(np.arange(0.0, 1.0001, 0.05), 2)
YS = np.round(np.arange(0.0, 1.0001, 0.25), 2)
AMPS = np.array([0.3, 0.4, 0.5, 0.6, 0.8, 1.0])
N = 30


def row(x, seed):
    """Load and persistence for one x over all (y, a)."""
    conds = [(y, a) for y in YS for a in AMPS]
    ps = [m.anxiety_xy(x, y) for y, _ in conds]
    amp = np.repeat([a for _, a in conds], N)
    u = np.zeros((len(amp), m.N))
    u[:, m.IDX["AI"]] = amp
    u[:, m.IDX["HPC"]] = amp * m.CONTEXT / m.UNCERTAIN
    dt = ps[0]["dt"]

    def extra(k, E):
        return u if 2.0 <= k * dt < 22.0 else 0.0

    t, E, _ = m.simulate(ps, m.Protocol(STATE_T), n=N, seed=seed, record_every=200, extra=extra)
    bn = E[:, :, m.IDX["BNST"]]
    load = bn[t >= 2.0].mean(axis=0).reshape(len(conds), N).mean(axis=1)
    pers = (bn[t >= STATE_T - 4.0].mean(axis=0) > m.UP).reshape(len(conds), N).mean(axis=1)
    return load.reshape(len(YS), len(AMPS)), pers.reshape(len(YS), len(AMPS))


def main():
    L = np.zeros((len(XS), len(YS), len(AMPS)))
    P = np.zeros_like(L)
    for i, x in enumerate(XS):
        L[i], P[i] = row(x, 100 + i)
        print(f"x = {x:.2f} done", flush=True)
    style.RES_DIR.mkdir(parents=True, exist_ok=True)
    np.savez(style.RES_DIR / "sim6_table.npz", xs=XS, ys=YS, amps=AMPS, load=L, persist=P, trials=N)


if __name__ == "__main__":
    main()
