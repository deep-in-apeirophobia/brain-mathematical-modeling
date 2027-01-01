"""Synthetic participants with a known generating model, in the format of data/private/cnp_betas.npz.

Maps are made by the simulator itself (known parameters) plus participant noise, so tests can check that the fitting
and scoring code recovers what was put in. Nothing here is real data.
"""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import cnp
import model as M
import network as net

TRUE = M.Params(G=5.0, lam=0.8, kappa=4.0, A=2.5, w_sub=3.0, w_cb=1.0)


def make(path, n=60, noise=0.6, seed=0, tasks=("stopsignal", "taskswitch", "bart", "scap", "pamret")):
    rng = np.random.default_rng(seed)
    r = net.regions()
    nw = M.Network(TRUE)
    beta = np.zeros((n, len(tasks), net.N), "f4")
    for k, _ in enumerate(tasks):
        s = np.zeros(net.N)
        pool = rng.permutation(np.where(r["kind"] == "cortex")[0])[:10]
        s[pool] = rng.uniform(0.5, 1.0, 10)
        m = nw.steady_map(s)[0][0]
        beta[:, k] = m / np.abs(m).max() + noise * rng.standard_normal((n, net.N))
    np.savez(path, beta=beta, participants=[f"syn-{i:03d}" for i in range(n)], diagnosis=["CONTROL"] * n,
             contrast_task=list(tasks), contrast_name=[cnp.main_contrast(t) for t in tasks], regions=r["names"])
    return path
