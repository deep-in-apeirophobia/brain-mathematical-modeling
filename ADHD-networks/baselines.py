"""The methods the simulator is compared with. Each takes the same input: the driven regions and their values.

group_mean      the average of other tasks' maps; uses no seed information
structural      seed values diffused along the structural connectome, (I - a W)^-1 s
distance        seed values spread with Euclidean distance, sum_i s_i exp(-d_ij / l); the smoothness control
actflow_seeds   activity flow restricted to the seeds: pred_j = sum_{i in seeds} a_i FC_ij
actflow_full    activity flow as published (Cole et al. 2016): pred_j = sum_{i != j} a_i FC_ij, with the whole
                training map as a. It sees the task's full map, so it is a reference, not a competitor.

FC is the HCP group resting connectivity of the ENIGMA Toolbox (114 regions, an independent sample; its negative
correlations were set to zero by the toolbox, which limits what activity flow can say about deactivation).
"""

from functools import lru_cache

import numpy as np

import network as net


@lru_cache
def fc():
    F = np.load(net.HERE / "data/connectome.npz")["fc_hcp"].astype(float).copy()
    np.fill_diagonal(F, 0)
    return F


@lru_cache
def structural_matrix():
    s = net.structure()
    W = s["ee_ctx"] + s["ee_thal"] + s["ee_cs"] + s["ee_other"] + s["inh"]
    W = np.maximum(W, W.T) + np.maximum(s["cb"], s["cb"].T)          # undirected, unsigned
    return W, float(np.abs(np.linalg.eigvals(W)).max())


def structural(seed_value, a):
    W, rho = structural_matrix()
    return np.linalg.solve(np.eye(net.N) - a / rho * W, seed_value)


def distance(seed_value, length):
    c = net.regions()["centroid"]
    d = np.linalg.norm(c[:, None] - c[None], axis=2)
    return np.exp(-d / length) @ seed_value


def actflow_seeds(seed_value):
    out = np.full(net.N, np.nan)
    out[:net.NS] = fc() @ seed_value[:net.NS]
    return out


def actflow_full(train_map):
    out = np.full(net.N, np.nan)
    a = np.nan_to_num(train_map[:net.NS])
    out[:net.NS] = fc() @ a                                          # diagonal is zero, so region j is left out
    return out


GRID = dict(structural=np.linspace(0.05, 0.95, 19), distance=np.array([4, 6, 8, 12, 16, 22, 30, 40, 60, 90.0]))
FUNC = dict(structural=structural, distance=distance)
