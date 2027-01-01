"""Parcellate every downloaded cope map into the 128 regions of atlas.npz.
Mean cope over region voxels that lie inside the participant's FEAT mask (and are non-zero/finite);
NaN where the cope is missing or region coverage < 50 %. `beta` is in raw FEAT cope units (FEAT ran with
filtering_yn=0, so no grand-mean scaling: units are scanner BOLD intensity). `psc` is percent signal change the way
FSL featquery defines it, 100 * cope * PPheight / mean_func, using region means, where that run's mean_func.nii.gz
and design.con were downloaded; NaN otherwise. Also checks that contrast names agree across participants.
Writes private/cnp_betas.npz and private/subjects.csv.
Run: uv run --no-project --with nibabel --with numpy python -I pipeline/05_parcellate.py"""
import os, sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))  # -I drops the script dir
from s3util import *
import csv, json, numpy as np, nibabel as nib

PRIV = os.path.join(DATA, "private")
at = np.load(os.path.join(DATA, "atlas.npz"))
lab = at["labels"].ravel().astype(int)
nvox = at["n_voxels"].astype(float)
con = json.load(open(os.path.join(DATA, "contrasts.json")))
feat = json.load(open(os.path.join(RAW, "meta", "feat_tasks.json")))
rows = [r for r in csv.DictReader(open(os.path.join(RAW, "meta", "participants.tsv")), delimiter="\t")
        if r["diagnosis"] in ("CONTROL", "ADHD")]
subs = [r["participant_id"] for r in rows]
contrasts = [(t, int(c), n) for t in con["chosen"] for c, n in con["chosen"][t].items()]
beta = np.full((len(subs), len(contrasts), 128), np.nan, np.float32)
cov = np.full_like(beta, np.nan)
psc = np.full_like(beta, np.nan)
import re
name_mismatch, n_con_checked = [], 0
def read_con(p):
    txt = open(p).read()
    names = {int(a): b.strip() for a, b in re.findall(r"/ContrastName(\d+)\s+(.*)", txt)}
    pp = [float(v) for v in re.search(r"/PPheights\s+(.*)", txt).group(1).split()]
    return names, pp

def load(p):
    return np.asarray(nib.load(p).dataobj, dtype=np.float32).ravel()

bad = []
for i, s in enumerate(subs):
    masks, mf, cons = {}, {}, {}
    for j, (t, c, n) in enumerate(contrasts):
        d = os.path.join(RAW, "task", s, t)
        p = os.path.join(d, f"cope{c}.nii.gz")
        if not os.path.exists(p):
            continue
        try:
            x = load(p)
            if t not in masks:
                mp = os.path.join(d, "mask.nii.gz")
                masks[t] = load(mp) > 0 if os.path.exists(mp) else None
            assert x.size == lab.size
        except Exception as e:
            bad.append((p, repr(e)[:80])); continue
        ok = np.isfinite(x) & (x != 0)
        if masks[t] is not None:
            ok &= masks[t]
        n_ok = np.bincount(lab[ok], minlength=129)[1:]
        sm = np.bincount(lab[ok], weights=x[ok], minlength=129)[1:]
        cv = n_ok / nvox
        b = np.where(n_ok > 0, sm / np.maximum(n_ok, 1), np.nan)
        b[cv < 0.5] = np.nan
        beta[i, j], cov[i, j] = b, cv
        if t not in cons:
            cp, mp = os.path.join(d, "design.con"), os.path.join(d, "mean_func.nii.gz")
            cons[t] = read_con(cp) if os.path.exists(cp) else None
            if cons[t]:
                n_con_checked += 1
                if any(cons[t][0].get(int(k)) != v for k, v in con["all"][t].items()) or len(cons[t][0]) != len(con["all"][t]):
                    name_mismatch.append((s, t))
            try:
                mf[t] = load(mp) if os.path.exists(mp) else None
            except Exception as e:
                bad.append((mp, repr(e)[:80])); mf[t] = None
        if cons[t] and mf[t] is not None:
            msum = np.bincount(lab[ok], weights=mf[t][ok], minlength=129)[1:]
            mmean = np.where(n_ok > 0, msum / np.maximum(n_ok, 1), np.nan)
            psc[i, j] = np.where(mmean > 0, 100.0 * b * cons[t][1][c - 1] / mmean, np.nan)

# mean framewise displacement per task from MRIQC (group BOLD table)
fd = {}
q = os.path.join(RAW, "meta", "funcMRIQC.csv")
if os.path.exists(q):
    for r in csv.DictReader(open(q)):
        fd[(r["subject_id"], r["run_id"].replace("task-", ""))] = r["fd_mean"]
tasks = list(con["chosen"])
main_idx = {t: [j for j, (tt, c, n) in enumerate(contrasts) if tt == t and c == con["main"][t]][0] for t in tasks}
with open(os.path.join(PRIV, "subjects.csv"), "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["participant_id", "diagnosis", "age", "gender"] + [f"feat_{t}" for t in tasks]
               + [f"parcellated_{t}" for t in tasks] + [f"fd_mean_{t}" for t in tasks])
    for i, r in enumerate(rows):
        s = r["participant_id"]
        w.writerow([s, r["diagnosis"], r["age"], r["gender"]] + [int(t in feat.get(s, [])) for t in tasks]
                   + [int(np.isfinite(beta[i, main_idx[t]]).any()) for t in tasks] + [fd.get((s, t), "") for t in tasks])
dx = np.array([r["diagnosis"] for r in rows])
np.savez_compressed(os.path.join(PRIV, "cnp_betas.npz"), beta=beta, coverage=cov, psc=psc,
                    psc_units="percent signal change, 100*cope*PPheight/mean_func (featquery definition), region means", participants=np.array(subs),
                    diagnosis=dx, age=np.array([float(r["age"]) for r in rows]), gender=np.array([r["gender"] for r in rows]),
                    contrast_task=np.array([t for t, c, n in contrasts]), contrast_name=np.array([n for t, c, n in contrasts]),
                    contrast_cope=np.array([c for t, c, n in contrasts]),
                    contrast_is_main=np.array([c == con["main"][t] for t, c, n in contrasts]),
                    regions=at["regions"], network=at["network"], units="raw FEAT cope (not percent signal change)")
print("participants per group with data, per contrast:")
for j, (t, c, n) in enumerate(contrasts):
    have = np.isfinite(beta[:, j]).any(1)
    hp = np.isfinite(psc[:, j]).any(1)
    print(f"  {t:11s} cope{c:<3d} {n:16s} CONTROL {int((have & (dx == 'CONTROL')).sum()):3d}  ADHD {int((have & (dx == 'ADHD')).sum()):3d}"
          f"   with PSC: CONTROL {int((hp & (dx == 'CONTROL')).sum()):3d}  ADHD {int((hp & (dx == 'ADHD')).sum()):3d}")
print(f"design.con checked for {n_con_checked} runs; contrast-name mismatches: {name_mismatch}")
print("regions with >10% of available maps below 50% coverage:",
      [(str(at["regions"][k]), round(float(np.mean(cov[..., k][np.isfinite(cov[..., k])] < 0.5)), 2)) for k in range(128)
       if np.isfinite(cov[..., k]).any() and np.mean(cov[..., k][np.isfinite(cov[..., k])] < 0.5) > 0.1])
print("unreadable files:", bad)
