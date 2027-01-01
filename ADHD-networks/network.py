"""The wiring of the simulator: 128 regions and who projects to whom, with what sign.

Regions
  0-99     cortex, Schaefer 2018 100 parcels, Yeo 7 networks (Vis, SomMot, DorsAttn, SalVentAttn, Limbic, Cont, Default)
  100-113  deep structures per hemisphere: accumbens, amygdala, caudate, hippocampus, pallidum, putamen, thalamus
  114-127  cerebellum, one node per cortical network per hemisphere (Buckner et al. 2011)

Measured: the 114 x 114 structural connectome (HCP group tractography, ENIGMA Toolbox). Tractography gives an
undirected weight, so direction and sign are imposed from anatomy (hand-set rules, sources in the README):

  cortex <-> cortex                      excitatory, both ways
  cortex <-> thalamus                    excitatory, both ways
  cortex, thalamus, amygdala, hippocampus -> striatum     excitatory; striatum sends nothing back to cortex
  striatum -> pallidum                   inhibitory (medium spiny neurons are GABAergic)
  pallidum -> thalamus                   inhibitory (pallidal output is GABAergic and tonically active)
  amygdala, hippocampus <-> cortex, thalamus, each other  excitatory

Not measured, hand-set: cerebellar nodes are tied to the cortical parcels of their network in the opposite
hemisphere (the cortico-ponto-cerebellar loop is crossed and polysynaptic and is not in the tractography matrix).
"""

from functools import lru_cache
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
NET7 = ["Vis", "SomMot", "DorsAttn", "SalVentAttn", "Limbic", "Cont", "Default"]
SCTX = [h + s for h in "LR" for s in ["accumb", "amyg", "caud", "hippo", "pal", "put", "thal"]]
CEREB = [f"{h}cereb_{n}" for h in "LR" for n in NET7]
KIND_OF = dict(accumb="striatum", caud="striatum", put="striatum", pal="pallidum", thal="thalamus",
               amyg="amygdala", hippo="hippocampus")
N, NC, NS = 128, 100, 114
TASK_POSITIVE = ("SalVentAttn", "DorsAttn", "Cont")     # networks whose activity suppresses the default network


@lru_cache
def regions():
    """Names, network, kind, hemisphere and centroid (MNI mm) of the 128 regions."""
    c = np.load(HERE / "data/connectome.npz")
    names = [str(n) for n in c["names"][:NS]] + CEREB
    assert names[NC:NS] == SCTX, names[NC:NS]
    net = [str(n) for n in c["nets"][:NC]] + ["Subcortex"] * 14 + [n.split("_")[1] for n in CEREB]
    kind = ["cortex"] * NC + [KIND_OF[n[1:]] for n in SCTX] + ["cerebellum"] * 14
    hemi = ["L" if "_LH_" in n else "R" for n in names[:NC]] + [n[0] for n in names[NC:]]
    cen = np.zeros((N, 3))
    cen[:NS] = c["centroid"][:NS]
    atlas = HERE / "data/atlas.npz"
    if atlas.exists():                                   # centroids of the atlas actually used for the fMRI maps
        a = np.load(atlas, allow_pickle=True)
        key = next((k for k in ("centroid", "centroids", "centroid_mm") if k in a.files), None)
        if key is not None and a[key].shape == (N, 3) and np.isfinite(a[key]).all():
            cen = np.asarray(a[key], float)
    if not cen[NS:].any():                               # fallback: rough cerebellar positions
        for i, n in enumerate(CEREB):
            cen[NS + i] = [(-25 if n[0] == "L" else 25), -62 - 2 * (i % 7), -35]
    return dict(names=names, net=np.array(net), kind=np.array(kind), hemi=np.array(hemi), centroid=cen)


def _homotopic(r):
    """1 between each region and its mirror image in the other hemisphere (same network or same structure)."""
    x, M = r["centroid"][:NS], np.zeros((NS, NS))
    for i in range(NS):
        if i < NC:
            ok = (r["net"][:NS] == r["net"][i]) & (r["hemi"][:NS] != r["hemi"][i]) & (r["kind"][:NS] == "cortex")
        else:
            ok = np.array([n[1:] == r["names"][i][1:] and n != r["names"][i] for n in r["names"][:NS]])
        d = np.where(ok, np.linalg.norm(x * [-1, 1, 1] - x[i], axis=1), np.inf)
        M[i, d.argmin()] = 1
    return np.maximum(M, M.T)


@lru_cache
def structure(h=4.0):
    """Signed, directed coupling blocks. Entry [i, j] is the weight of the projection from j onto i.

    The tractography weights are completed with h times the median weight between mirror regions (tractography
    misses callosal fibres) and divided by the square root of both regions' strengths so hubs do not dominate.
    """
    r = regions()
    sc = np.load(HERE / "data/connectome.npz")["sc"].astype(float)
    sc = np.maximum(sc, 0)                               # 5 pairs have log-weights below zero (under one streamline)
    sc = sc + h * np.median(sc[sc > 0]) * _homotopic(r)
    np.fill_diagonal(sc, 0)
    s = sc.sum(1)
    W = np.zeros((N, N))
    W[:NS, :NS] = sc / np.sqrt(s[:, None] * s)
    k = r["kind"]
    tgt, src = k[:, None], k[None, :]

    def block(targets, sources):
        return np.isin(tgt, targets) & np.isin(src, sources)

    limbic = ["amygdala", "hippocampus"]
    ee_ctx = W * block(["cortex"], ["cortex"])
    ee_thal = W * (block(["cortex"], ["thalamus"]) | block(["thalamus"], ["cortex"]))
    ee_cs = W * block(["striatum"], ["cortex"])                                   # corticostriatal
    ee_other = W * (block(["striatum"], ["thalamus"] + limbic) | block(["cortex", "thalamus"], limbic)
                    | block(limbic, ["cortex", "thalamus"] + limbic))
    inh = W * (block(["pallidum"], ["striatum"]) | block(["thalamus"], ["pallidum"]))

    cb = np.zeros((N, N))
    for i in range(NS, N):
        other = "R" if r["hemi"][i] == "L" else "L"
        members = np.where((r["kind"] == "cortex") & (r["net"] == r["net"][i]) & (r["hemi"] == other))[0]
        cb[i, members] = 1.0 / len(members)              # cerebellar node receives the mean of its cortical network
        cb[members, i] = 0.25                            # and projects back to each member (via thalamus, lumped)

    dmn = (r["net"] == "Default") & (r["kind"] == "cortex")
    tp = np.isin(r["net"], TASK_POSITIVE) & (r["kind"] == "cortex")
    D = W * (dmn[:, None] & tp[None, :])                 # task-positive cortex onto default-network interneurons
    return dict(ee_ctx=ee_ctx, ee_thal=ee_thal, ee_cs=ee_cs, ee_other=ee_other, inh=inh, cb=cb, D=D, W114=W[:NS, :NS])


def index(kind=None, net=None):
    r = regions()
    m = np.ones(N, bool)
    if kind is not None:
        m &= np.isin(r["kind"], kind)
    if net is not None:
        m &= np.isin(r["net"], net)
    return np.where(m)[0]
