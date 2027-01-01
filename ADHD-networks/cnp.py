"""Access to the measured activation maps (UCLA CNP, regional averages of first-level contrasts).

Participant-level arrays live in data/private/ and never leave it. Everything this module returns to result files is
a group statistic.
"""

import json
import os
from functools import lru_cache

import numpy as np

import network as net

TASKS = ["stopsignal", "taskswitch", "bart", "scap", "pamret"]
PRIVATE = net.HERE / "data/private"


@lru_cache
def betas(path=None):
    d = np.load(path or os.environ.get("ADHDNET_BETAS") or PRIVATE / "cnp_betas.npz", allow_pickle=True)
    out = {k: d[k] for k in d.files}
    out["contrast_task"] = np.array([str(x) for x in out["contrast_task"]])
    out["contrast_name"] = np.array([str(x) for x in out["contrast_name"]])
    out["diagnosis"] = np.array([str(x) for x in out["diagnosis"]])
    out["participants"] = np.array([str(x) for x in out["participants"]])
    assert out["beta"].shape[2] == net.N
    return out


def main_contrast(task):
    c = json.loads((net.HERE / "data/contrasts.json").read_text())
    return c["chosen"][task][str(c["main"][task])]


def maps(task, contrast=None, group="CONTROL", path=None, units="raw"):
    """Participant ids and their regional values (participants, 128) for one contrast; rows with no data dropped.

    units "raw" is FEAT's contrast estimate in scanner units (no grand-mean scaling was applied upstream);
    "psc" is percent signal change, available for stopsignal, taskswitch and scap only."""
    d = betas(path)
    contrast = contrast or main_contrast(task)
    k = np.where((d["contrast_task"] == task) & (d["contrast_name"] == contrast))[0]
    assert len(k) == 1, (task, contrast, k)
    b = d["psc" if units == "psc" else "beta"][:, k[0], :].astype(float)
    keep = (d["diagnosis"] == group) & (np.isfinite(b).mean(1) > 0.5)
    return d["participants"][keep], b[keep]


def tmap(b, min_n=8):
    """One-sample t across participants per region, ignoring missing values. NaN where fewer than min_n values."""
    n = np.isfinite(b).sum(0)
    with np.errstate(invalid="ignore", divide="ignore"):
        m, s = np.nanmean(b, 0), np.nanstd(b, 0, ddof=1)
        t = m / (s / np.sqrt(n))
    t[n < min_n] = np.nan
    return t


def welch(a, b, min_n=8):
    """Welch t for the difference of means a - b per region."""
    na, nb = np.isfinite(a).sum(0), np.isfinite(b).sum(0)
    # Small permutation halves can have a single usable scan in a low-coverage parcel.
    # Exclude it before estimating a sample variance, which needs at least two scans.
    keep = (na >= max(2, min_n)) & (nb >= max(2, min_n))
    t = np.full(na.shape, np.nan)
    if not keep.any():
        return t
    if not keep.all():
        a, b = a[:, keep], b[:, keep]
    with np.errstate(invalid="ignore", divide="ignore"):
        t[keep] = (np.nanmean(a, 0) - np.nanmean(b, 0)) / np.sqrt(
            np.nanvar(a, 0, ddof=1) / na[keep] + np.nanvar(b, 0, ddof=1) / nb[keep])
    return t


def split(ids, seed=0):
    """Random half split of participant ids. Returns the set of training participant IDs."""
    u = np.unique(ids)
    rng = np.random.default_rng(seed)
    train = set(rng.permutation(u)[: len(u) // 2])
    return train


MAIN_EVENTS = dict(stopsignal=("trial_type", ("GO",)), bart=("trial_type", ("BALOON",)),
                   pamret=("trial_type", ("CORRECTLY", "INCORRECTLY")), scap=None, taskswitch=None)


def events(task):
    """Design timing of the main condition of a task: onsets, durations (s), number of scans, TR (s).

    The files in data/events hold the stimulus schedule of one control participant with all behaviour removed.
    """
    import csv
    rows = list(csv.DictReader((net.HERE / f"data/events/{task}.tsv").open(), delimiter="\t"))
    if MAIN_EVENTS[task]:
        col, keep = MAIN_EVENTS[task]
        rows = [r for r in rows if r[col] in keep]
    meta = json.loads((net.HERE / "data/events/timing.json").read_text())[task]
    on = np.array([float(r["onset"]) for r in rows])
    du = np.array([float(r["duration"]) for r in rows])
    return on, du, int(meta["n_scans"]), float(meta["tr"])
