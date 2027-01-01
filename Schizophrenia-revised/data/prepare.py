"""Turn the public downloads into the small files that the simulations read.

Run once: python prepare.py DOWNLOADS
DOWNLOADS holds cobre/ (figshare 4197885), enigma/ (CSV files of the ENIGMA Toolbox) and atlas/ (Schaefer-100
from CBIG, Neuromorphometrics labels from SPM). See README.md in this folder for sources and licences.

Output
  cobre_ts.npz    regional BOLD series, 146 subjects x 150 frames x 116 regions, confounds already removed
  subjects.csv    age, sex, diagnosis, motion and the inclusion flag
  connectome.npz  HCP group structural connectome (114 regions) in the same order, region names, networks, centroids
  enigma.npz      schizophrenia effect sizes (68 cortical areas, 14 deep structures), Desikan-Killiany connectome
  surface.npz     fsaverage5 surfaces with both parcellations, for the brain maps
"""

import json
import sys
from pathlib import Path

import nibabel as nib
import numpy as np
import pandas as pd
from nilearn import datasets
from nilearn.image import resample_to_img

HERE = Path(__file__).resolve().parent
SRC = Path(sys.argv[1])
SCTX = ["Laccumb", "Lamyg", "Lcaud", "Lhippo", "Lpal", "Lput", "Lthal",
        "Raccumb", "Ramyg", "Rcaud", "Rhippo", "Rpal", "Rput", "Rthal"]
NMM = dict(zip(SCTX + ["Lcereb", "Rcereb"], [30, 32, 37, 48, 56, 58, 60, 23, 31, 36, 47, 55, 57, 59, 39, 38]))
NET7 = ["Vis", "SomMot", "DorsAttn", "SalVentAttn", "Limbic", "Cont", "Default"]


def labels(name):
    return (SRC / "enigma" / name).read_text().strip().split(",")


def region_masks(ref):
    """Boolean masks on the 6 mm grid. Each region is the set of voxels it fills best (nearest label after smoothing)."""
    ctx = nib.load(SRC / "atlas/schaefer_2018/Schaefer2018_100Parcels_7Networks_order_FSLMNI152_2mm.nii.gz")
    deep = nib.load(SRC / "atlas/nmm.nii")
    frac = []
    for img, codes in [(ctx, range(1, 101)), (deep, NMM.values())]:
        vol = np.asarray(img.dataobj).squeeze()
        for c in codes:
            m = nib.Nifti1Image((vol == c).astype("f4"), img.affine)
            frac.append(nib.Nifti1Image(np.asarray(m.dataobj), m.affine))
    from nilearn.image import smooth_img
    f = np.stack([resample_to_img(smooth_img(m, 6), ref, interpolation="linear", force_resample=True,
                                  copy_header=True).get_fdata() for m in frac])
    best = f.argmax(0)
    masks = [(best == i) & (f[i] > 0.25 * f[i].max()) for i in range(len(f))]
    return masks


def clean(y, conf, keep):
    """Regress slow drifts, 6 motion parameters, white-matter and ventricle signals, using kept frames only."""
    cols = [c for c in conf.columns if c.startswith(("motion", "slow_drift")) or c in ("wm_avg", "vent_avg")]
    X = conf[cols].to_numpy(float)
    X = np.column_stack([np.ones(len(X)), (X - X.mean(0)) / (X.std(0) + 1e-9)])
    beta = np.linalg.lstsq(X[keep], y[keep], rcond=None)[0]
    r = y - X @ beta
    return r


def main():
    ph = pd.read_csv(SRC / "cobre/phenotypic_data.tsv.gz", sep="\t")
    ph = ph[ph["Subject Type"].isin(["Control", "Patient"])].reset_index(drop=True)
    masks, series, used = None, [], []
    for sid in ph["ID"]:
        stem = SRC / f"cobre/fmri_{int(sid):07d}"
        img = nib.load(f"{stem}.nii.gz")
        if masks is None:
            masks = region_masks(nib.Nifti1Image(img.dataobj[..., 0], img.affine))
            print("voxels per region: min", min(m.sum() for m in masks), "max", max(m.sum() for m in masks))
        vol = img.get_fdata(dtype="f4")
        y = np.stack([vol[m].mean(0) for m in masks], 1)
        conf = pd.read_csv(f"{stem}.tsv.gz", sep="\t")
        keep = conf["scrub"].to_numpy() == 0
        r = clean(y, conf, keep)
        r = (r - r[keep].mean(0)) / r[keep].std(0)
        r[~keep] = np.nan
        pad = np.full((150, r.shape[1]), np.nan)  # a few scans are shorter than 150 frames
        pad[:len(r)] = r[:150]
        series.append(pad.astype("f2"))
        used.append(int(keep.sum()))
    ts = np.stack(series)
    diag = ph["Diagnosis"].fillna("none").astype(str).replace("None", "none")
    is_pat = ph["Subject Type"] == "Patient"
    ok = np.where(is_pat, diag.str.startswith("295"), diag == "none")
    sub = pd.DataFrame(dict(id=ph["ID"].astype(int), age=ph["Current Age"], sex=ph["Gender"], group=ph["Subject Type"],
                            dsm4=diag, frames=used, fd=ph["FD Scrubbed"], fd_raw=ph["FD"]))
    sub["include"] = (ok & (sub["frames"] >= 60)).astype(int)
    sub.to_csv(HERE / "subjects.csv", index=False)
    print(sub.groupby(["group", "include"]).size())

    ctx = labels("strucLabels_ctx_schaefer_100.csv")
    sc = np.genfromtxt(SRC / "enigma/strucMatrix_with_sctx_schaefer_100.csv", delimiter=",")
    assert labels("strucLabels_with_sctx_schaefer_100.csv") == ctx + SCTX and sc.shape == (114, 114)
    atlas_names = [l.split("\t")[1] for l in (SRC / "atlas/schaefer_2018/Schaefer2018_100Parcels_7Networks_order.txt")
                   .read_text().strip().splitlines()]
    print("label order equal:", atlas_names == ctx, [(a, b) for a, b in zip(atlas_names, ctx) if a != b][:5])
    fc = np.genfromtxt(SRC / "enigma/funcMatrix_with_ctx_schaefer_100.csv", delimiter=",")
    names = ctx + SCTX + ["Lcereb", "Rcereb"]
    nets = [n.split("_")[2] for n in ctx] + [n[1:] for n in names[100:]]
    cen = np.array([nib.affines.apply_affine(REF_AFF, np.argwhere(m).mean(0)) for m in masks])
    np.savez_compressed(HERE / "cobre_ts.npz", ts=ts)
    np.savez_compressed(HERE / "connectome.npz", sc=sc, fc_hcp=fc, names=names, nets=nets, centroid=cen)

    th = pd.read_csv(SRC / "enigma/Schizophrenia_case-controls_CortThick.csv", sep=";")
    th = th[th["Structure"].notna()]
    dk = labels("strucLabels_ctx.csv")
    eff = {s.replace("_asy_thick.csv", ""): float(d) for s, d in zip(th["Structure"], th["d_icv"])}
    vol = pd.read_csv(SRC / "enigma/Schizophrenia_case-control_SubVol.csv", sep=";")
    print(list(eff.items())[:3], len(eff), dk[:3]); print(vol.iloc[:, :6])
    np.savez_compressed(HERE / "enigma.npz", dk=dk, d_thick=np.array([eff[k] for k in dk]),
                        sctx=SCTX, d_vol=np.array([float(vol.loc[vol.Structure == s, "d_icv"].iloc[0]) for s in SCTX]),
                        d_vent=vol.loc[vol.Structure.isin(["LLatVent", "RLatVent"]), "d_icv"].to_numpy(float),
                        sc=np.genfromtxt(SRC / "enigma/strucMatrix_with_sctx.csv", delimiter=","),
                        fc=np.genfromtxt(SRC / "enigma/funcMatrix_with_sctx.csv", delimiter=","))

    fs = datasets.fetch_surf_fsaverage("fsaverage5")
    surf = {}
    for side in ("left", "right"):
        p, t = nib.load(fs[f"pial_{side}"]).agg_data()
        surf[f"{side}_xyz"], surf[f"{side}_tri"] = p.astype("f4"), t.astype("i4")
        surf[f"{side}_infl"] = nib.load(fs[f"infl_{side}"]).agg_data()[0].astype("f4")
        surf[f"{side}_sphere"] = nib.load(fs[f"sphere_{side}"]).agg_data()[0].astype("f4")
        surf[f"{side}_sulc"] = nib.load(fs[f"sulc_{side}"]).agg_data().astype("f4")
    for k in ("schaefer_100", "aparc"):
        surf[k] = np.loadtxt(SRC / f"enigma/{k}_fsa5.csv").astype("i2")
    print("aparc codes", np.unique(surf["aparc"]), "schaefer", np.unique(surf["schaefer_100"]).size)
    np.savez_compressed(HERE / "surface.npz", **surf)


if __name__ == "__main__":
    REF_AFF = nib.load(next((SRC / "cobre").glob("fmri_*.nii.gz"))).affine
    main()
