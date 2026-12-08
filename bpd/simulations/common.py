"""Shared pieces of the simulations: the reference two-year course and one representative day per state."""

from functools import lru_cache

import numpy as np

import model_b as mb

REF_SEED = 4      # the reference course (the design document also showed seed 4)
SCAN_SIGMA = 0.05  # rate noise of the fast circuit during scans
LABEL = {"Amy": "Amygdala", "Hub": "vlPFC/OFC", "VS": "VS", "AI": "Insula", "SG": "sgACC", "HIP": "Hippocampus",
         "TH": "Thalamus", "VTA": "VTA"}


@lru_cache(maxsize=None)
def landscape(p):
    return mb.Landscape(p)


@lru_cache(maxsize=None)
def reference_course():
    return mb.simulate_course(mb.BD, seed=REF_SEED, land=landscape(mb.BD))


def representative_days():
    """For each state, the day of the reference course whose (m, s) is closest to that state's median."""
    c = reference_course()
    days = {}
    for k, name in enumerate(mb.STATE_NAMES):
        sel = np.flatnonzero(c["state"] == k)
        med = np.array([np.median(c["m"][sel]), np.median(c["s"][sel])])
        d = np.hypot(c["m"][sel] - med[0], c["s"][sel] - med[1])
        i = sel[np.argmin(d)]
        days[name] = {"day": float(c["t"][i]), "m": float(c["m"][i]), "s": float(c["s"][i])}
    return days


def healthy_regions():
    return mb.regions(mb.fixed_point(mb.HEALTHY, 0.0, 0.0))


def corr_pairs(y, pairs):
    """Correlations of BOLD y (T, regions) for named region pairs."""
    C = np.corrcoef(y.T)
    ri = mb.REGIONS.index
    return {f"{a}-{b}": float(C[ri(a), ri(b)]) for a, b in pairs}
