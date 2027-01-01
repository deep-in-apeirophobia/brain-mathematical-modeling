"""UCLA CNP (OpenNeuro ds000030) resting fMRI -> regional series in the COBRE layout.

Sub-commands, run in this order. Sources, licence and every difference from the COBRE pipeline: README_ucla.md.

  python -I prepare_ucla.py cohort      participants.tsv + S3 listing -> ucla/cohort.csv (who has resting derivatives)
  python -I prepare_ucla.py download [N] [reverse]   confounds + fsaverage5 GIFTI, SCHZ then CONTROL -> ucla/raw/sub-X/
  python -I prepare_ucla.py build       parcellate, denoise, scrub -> ucla/ucla_ts.npz, ucla/ucla_subjects.csv
  python -I prepare_ucla.py check       quality control of the output (no outcome is computed)
  python -I prepare_ucla.py download_mni HH:MM   optional: 100 MB MNI volumes until that UTC time -> ucla/raw_mni/
  python -I prepare_ucla.py build_deep  optional: 16 deep structures from those volumes -> ucla/ucla_deep_ts.npz

`cohort` and `download` need only the standard library. `build` needs numpy, pandas, nibabel:
  uv run --no-project --with nibabel,numpy,pandas python -I prepare_ucla.py build
The downloads are untrusted data: this script lives outside ucla/raw and Python runs with -I.
"""

import csv
import os
import re
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

HERE = Path(__file__).resolve().parent
OUT = HERE / "ucla"
RAW = OUT / "raw"
BUCKET = "https://s3.amazonaws.com/openneuro"
PREFIX = "ds000030/ds000030_R1.0.5/uncompressed/derivatives/fmriprep"
PARTICIPANTS = "https://raw.githubusercontent.com/OpenNeuroDatasets/ds000030/1.0.0/participants.tsv"
SUFFIX = {"confounds": "_task-rest_bold_confounds.tsv",
          "L": "_task-rest_bold_space-fsaverage5.L.func.gii",
          "R": "_task-rest_bold_space-fsaverage5.R.func.gii"}
MNI = "_task-rest_bold_space-MNI152NLin2009cAsym_preproc.nii.gz"
N_FRAMES, TR = 152, 2.0
FD_MAX, BEFORE, AFTER, MIN_FRAMES = 0.5, 1, 2, 60   # NIAK scrubbing rule used for COBRE


def fetch(url, dest=None, tries=8, timeout=60):
    """GET with retries. Returns bytes, or writes dest atomically. 404 raises at once; other errors are retried."""
    last = None
    for k in range(tries):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers={"User-Agent": "python-urllib"}),
                                        timeout=timeout) as r:
                if dest is None:
                    return r.read()
                want = int(r.headers.get("Content-Length", -1))
                part = dest.with_name(f"{dest.name}.{os.getpid()}.part")   # two downloaders may run at once
                n = 0
                with open(part, "wb") as f:
                    while chunk := r.read(1 << 16):
                        f.write(chunk)
                        n += len(chunk)
                if want >= 0 and n != want:
                    raise IOError(f"short read {n}/{want}")
                part.replace(dest)
                return n
        except urllib.error.HTTPError as e:
            if e.code == 404:
                raise
            last = e
        except Exception as e:  # timeouts, resets, short reads
            last = e
        time.sleep(min(30, 2 ** k))
    raise RuntimeError(f"gave up on {url}: {last}")


def list_func(sub):
    """Resting-state derivative files of one participant on S3: {file name: size}."""
    q = urllib.parse.urlencode({"list-type": 2, "prefix": f"{PREFIX}/{sub}/func/{sub}_task-rest"})
    xml = fetch(f"{BUCKET}/?{q}").decode()
    assert "<IsTruncated>false</IsTruncated>" in xml, sub
    return {k.rsplit("/", 1)[1]: int(s) for k, s in re.findall(r"<Key>([^<]+)</Key>.*?<Size>(\d+)</Size>", xml)}


def cohort():
    OUT.mkdir(exist_ok=True)
    tsv = OUT / "participants.tsv"
    if not tsv.exists():
        fetch(PARTICIPANTS, tsv)
    rows = [r for r in csv.DictReader(open(tsv), delimiter="\t") if r["diagnosis"] in ("SCHZ", "CONTROL")]
    with ThreadPoolExecutor(16) as ex:
        listing = dict(zip([r["participant_id"] for r in rows], ex.map(list_func, [r["participant_id"] for r in rows])))
    out = []
    for r in rows:
        sub, files = r["participant_id"], listing[r["participant_id"]]
        size = {k: files.get(sub + s, 0) for k, s in SUFFIX.items()}
        out.append(dict(id=sub, diagnosis=r["diagnosis"], age=r["age"], sex=r["gender"], rest=r["rest"],
                        scanner=r["ScannerSerialNumber"], ghost=r["ghost_NoGhost"],
                        has_deriv=int(all(size.values())), size_confounds=size["confounds"], size_L=size["L"],
                        size_R=size["R"], size_mni=files.get(sub + MNI, 0)))
    with open(OUT / "cohort.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(out[0]))
        w.writeheader()
        w.writerows(out)
    from collections import Counter
    print("SCHZ/CONTROL in participants.tsv:", Counter(r["diagnosis"] for r in out))
    print("rest flag x derivatives:", sorted(Counter((r["diagnosis"], r["rest"], r["has_deriv"]) for r in out).items()))
    ok = [r for r in out if r["has_deriv"]]
    print("with derivatives, by scanner:", sorted(Counter((r["diagnosis"], r["scanner"]) for r in ok).items()))
    print("with derivatives, by ghost:", sorted(Counter((r["diagnosis"], r["ghost"]) for r in ok).items()))


def order():
    """Download order: all confounds, then patients, then controls alternating between scanners."""
    rows = [r for r in csv.DictReader(open(OUT / "cohort.csv")) if r["has_deriv"] == "1"]
    pat = [r for r in rows if r["diagnosis"] == "SCHZ"]
    by = {}
    for r in rows:
        if r["diagnosis"] == "CONTROL":
            by.setdefault(r["scanner"], []).append(r)
    ctl = []
    while any(by.values()):
        for s in sorted(by):
            if by[s]:
                ctl.append(by[s].pop(0))
    return pat + ctl


def download(workers=16, reverse=False):
    """Fetch in priority order. A second process with reverse=True works from the other end of the list."""
    subs = order()[::-1] if reverse else order()
    jobs = [(r, "confounds") for r in subs] + [(r, h) for r in subs for h in ("L", "R")]
    todo = []
    for r, k in jobs:
        dest = RAW / r["id"] / (r["id"] + SUFFIX[k])
        if not (dest.exists() and dest.stat().st_size == int(r[f"size_{k}"])):
            todo.append((r, k, dest))
    print(f"{len(jobs)} files, {len(todo)} to fetch, {sum(int(r[f'size_{k}']) for r, k, _ in todo) / 1e6:.0f} MB", flush=True)

    def one(job):
        r, k, dest = job
        if dest.exists() and dest.stat().st_size == int(r[f"size_{k}"]):   # the other downloader got there first
            return 0
        dest.parent.mkdir(parents=True, exist_ok=True)
        n = fetch(f"{BUCKET}/{PREFIX}/{r['id']}/func/{dest.name}", dest)
        if n != int(r[f"size_{k}"]):
            dest.unlink()
            raise IOError(f"{dest.name}: {n} bytes, listing says {r[f'size_{k}']}")
        return n

    t0, done, fail = time.time(), 0, []
    with ThreadPoolExecutor(workers) as ex:   # submission order = priority order
        fut = {ex.submit(one, j): j for j in todo}
        for i, f in enumerate(as_completed(fut), 1):
            try:
                done += f.result()
            except Exception as e:
                fail.append((fut[f][2].name, repr(e)))
            if i % 20 == 0 or i == len(todo):
                dt = time.time() - t0
                print(f"{i}/{len(todo)} files  {done / 1e6:.0f} MB  {done / 1e6 / dt:.2f} MB/s  {dt:.0f} s  fail {len(fail)}", flush=True)
    for name, err in fail:
        print("FAILED", name, err)

def dct_basis(n, tr=TR, cutoff_hz=0.01):
    """Discrete cosine regressors slower than cutoff_hz (no constant): cos(pi k (2t+1) / 2n), k = 1..floor(2 n tr f)."""
    import numpy as np
    k = np.arange(1, int(np.floor(2 * n * tr * cutoff_hz)) + 1)
    t = np.arange(n)[:, None]
    return np.cos(np.pi * k * (2 * t + 1) / (2 * n))


def scrub_mask(fd):
    """True = kept. A frame with FD > FD_MAX is dropped with BEFORE frames before and AFTER frames after it."""
    import numpy as np
    bad = np.nan_to_num(fd, nan=0.0) > FD_MAX          # the first frame has no FD: it counts as still
    drop = bad.copy()
    for i in np.flatnonzero(bad):
        drop[max(0, i - BEFORE):i + AFTER + 1] = True
    return ~drop


def denoise(y, conf):
    """Scrub, regress the confounds on kept frames, z-score over kept frames. Same steps as clean() in prepare.py."""
    import numpy as np
    n = len(conf)
    fd = conf["FramewiseDisplacement"].to_numpy(float)
    keep = scrub_mask(fd)
    cos = conf[[c for c in conf.columns if c.startswith("Cosine")]].to_numpy(float)
    if cos.shape[1] == 0:
        cos = dct_basis(n)
    csf = [c for c in conf.columns if c in ("CSF", "csf", "Ventricles")]
    X = np.column_stack([cos, conf[["X", "Y", "Z", "RotX", "RotY", "RotZ", "WhiteMatter"] + csf].to_numpy(float)])
    X = np.column_stack([np.ones(n), (X - X.mean(0)) / (X.std(0) + 1e-9)])   # same scaling as clean() in prepare.py
    g = conf["GlobalSignal"].to_numpy(float)
    if keep.sum() > X.shape[1] + 1:
        r = y - X @ np.linalg.lstsq(X[keep], y[keep], rcond=None)[0]
        r = (r - r[keep].mean(0)) / r[keep].std(0)
        g = (g - g[keep].mean()) / g[keep].std()
        r[~keep], g[~keep] = np.nan, np.nan
    else:                      # fewer kept frames than regressors: nothing to fit, the series stays empty (include = 0)
        r, g = np.full_like(y, np.nan), np.full_like(g, np.nan)
    return r, g, keep, fd, X, csf


def one_subject(job):
    """Regional series of one participant. Returns dict, or None when a download is missing or incomplete."""
    sub, size = job
    import nibabel as nib
    import numpy as np
    import pandas as pd
    d = RAW / sub
    paths = {k: d / (sub + s) for k, s in SUFFIX.items()}
    if not all(p.exists() and p.stat().st_size == size[k] for k, p in paths.items()):
        return None
    lab = np.load(HERE / "surface.npz")["schaefer_100"].astype(int)       # 10242 left then 10242 right, 0 = medial wall
    gii = {h: nib.load(paths[h]) for h in ("L", "R")}
    assert [gii[h].meta["AnatomicalStructurePrimary"] for h in ("L", "R")] == ["CortexLeft", "CortexRight"], sub
    step = {float(a.meta["TimeStep"]) for g in gii.values() for a in g.darrays}
    assert step == {1000 * TR}, (sub, step)
    v = np.concatenate([np.stack([a.data for a in gii[h].darrays]) for h in ("L", "R")], 1).astype("f8")
    assert v.shape[1] == lab.size, v.shape
    conf = pd.read_csv(paths["confounds"], sep="\t", na_values="n/a")
    n = len(conf)
    assert v.shape[0] == n, (sub, v.shape, n)
    good = np.isfinite(v).all(0) & (v.std(0) > 0)                       # vertices the volume actually covered
    y = np.stack([v[:, (lab == c) & good].mean(1) for c in range(1, 101)], 1)
    cover = np.array([good[lab == c].mean() for c in range(1, 101)])
    r, g, keep, fd, X, csf = denoise(y, conf)
    ts, gs = np.full((N_FRAMES, 100), np.nan, "f4"), np.full(N_FRAMES, np.nan, "f4")
    ts[:min(n, N_FRAMES)], gs[:min(n, N_FRAMES)] = r[:N_FRAMES], g[:N_FRAMES]
    return dict(id=sub, ts=ts, gs=gs, frames=int(keep[:N_FRAMES].sum()), fd=float(np.nanmean(fd[keep])),
                fd_raw=float(np.nanmean(fd)), n_frames_total=n, min_cover=float(cover.min()),
                flat_medial=int((~good & (lab == 0)).sum()), flat_parcel=int((~good & (lab > 0)).sum()),
                n_regressors=X.shape[1], csf_cols=",".join(csf), cosine_from="fmriprep" if "Cosine00" in conf else "dct")


def build(workers=4):
    import numpy as np
    import pandas as pd
    from concurrent.futures import ProcessPoolExecutor
    coh = pd.read_csv(OUT / "cohort.csv")
    coh = coh[coh.has_deriv == 1].sort_values("id").reset_index(drop=True)
    with ProcessPoolExecutor(workers) as ex:
        res = list(ex.map(one_subject, [(r.id, dict(confounds=r.size_confounds, L=r.size_L, R=r.size_R))
                                        for r in coh.itertuples()]))
    have = [r is not None for r in res]
    res, meta = [r for r in res if r is not None], coh[have].reset_index(drop=True)
    missing = coh.loc[~np.array(have), "id"].tolist()
    (OUT / "not_downloaded.txt").write_text("\n".join(missing) + ("\n" if missing else ""))
    q = pd.DataFrame([{k: v for k, v in r.items() if k not in ("ts", "gs")} for r in res])
    assert (q["id"] == meta["id"]).all()
    sub = pd.DataFrame(dict(
        id=meta["id"], age=meta["age"], sex=meta["sex"].map({"M": "Male", "F": "Female"}),
        group=meta["diagnosis"].map({"SCHZ": "Patient", "CONTROL": "Control"}), scanner=meta["scanner"].astype(int),
        ghost=(meta["ghost"] == "ghost").astype(int), frames=q["frames"], fd=q["fd"].round(5), fd_raw=q["fd_raw"].round(5)))
    sub["include"] = (sub["frames"] >= MIN_FRAMES).astype(int)
    sub["n_frames_total"] = q["n_frames_total"]
    sub.to_csv(OUT / "ucla_subjects.csv", index=False)
    q.to_csv(OUT / "build_qc.csv", index=False)
    np.savez_compressed(OUT / "ucla_ts.npz", ts=np.stack([r["ts"] for r in res]), gs=np.stack([r["gs"] for r in res]),
                        ids=sub["id"].to_numpy(str))
    print(f"{len(sub)} participants written, {len(missing)} not downloaded yet")
    print("vertices without signal: on the medial wall (1736 vertices) median", q["flat_medial"].median(), "min", q["flat_medial"].min(),
          "| inside parcels median", q["flat_parcel"].median(), "max", q["flat_parcel"].max())
    print("volumes:", q["n_frames_total"].value_counts().to_dict(), "| regressors:", sorted(set(q["n_regressors"])),
          "| CSF columns:", sorted(set(q["csf_cols"])), "| drifts:", sorted(set(q["cosine_from"])),
          "| worst parcel coverage:", round(q["min_cover"].min(), 3))
    print(sub.groupby(["group", "scanner", "include"]).size())


def check():
    """Quality control only: shapes, scaling, scrub mask, lag-1 autocorrelation pooled over everyone, motion by group.

    Lag-1 autocorrelation is printed pooled over both groups and never by group, because it is close to a forecasting
    outcome. The per-participant median goes to build_qc.csv so that an exclusion rule can be set blind to group.
    """
    import numpy as np
    import pandas as pd
    z = np.load(OUT / "ucla_ts.npz")
    ts, gs, sub = z["ts"], z["gs"], pd.read_csv(OUT / "ucla_subjects.csv")
    print("ts", ts.shape, ts.dtype, "gs", gs.shape, gs.dtype, "rows", len(sub), "order ok", (z["ids"] == sub["id"]).all())
    kept = np.isfinite(ts)
    print("frame is all-NaN or all-finite across regions:", bool((kept.all(2) | ~kept.any(2)).all()))
    empty = ~kept.any((1, 2))
    print("participants with an empty series (too few kept frames to fit):", sub["id"][empty].tolist(),
          "| any of them included:", bool(sub["include"][empty].any()))
    print("kept frames match csv:", bool((kept.all(2).sum(1) == sub["frames"])[~empty].all()),
          "| gs NaN pattern equals ts:", bool((np.isfinite(gs) == kept.all(2)).all()))
    print("regions with no data, among participants with a series:", int((~kept.any(1))[~empty].sum()))
    mask_ok = True
    for i, s in enumerate(sub["id"]):
        if empty[i]:
            continue
        fd = pd.read_csv(RAW / s / (s + SUFFIX["confounds"]), sep="\t", na_values="n/a")["FramewiseDisplacement"].to_numpy(float)
        k = scrub_mask(fd)[:N_FRAMES]
        mask_ok &= bool((kept[i, :len(k)].all(1) == k).all()) and not kept[i, len(k):].any()
    print("NaN frames sit exactly where the scrubbing rule puts them (time axis not compacted):", mask_ok)
    ts = ts[~empty]
    m, sd = np.nanmean(ts, 1), np.nanstd(ts, 1)
    print("mean over kept frames: max |m| = %.2g ; sd range %.4f .. %.4f" % (np.abs(m).max(), sd.min(), sd.max()))
    a, b = ts[:, :-1], ts[:, 1:]
    ok = np.isfinite(a) & np.isfinite(b)
    ac = np.where(ok, a * b, 0).sum(1) / ok.sum(1)               # per participant and region, adjacent kept pairs
    print("lag-1 autocorrelation, all participants pooled: median %.3f, 5%% %.3f, 95%% %.3f, region-median range %.3f .. %.3f"
          % (np.median(ac), *np.quantile(ac, [.05, .95]), np.median(ac, 0).min(), np.median(ac, 0).max()))
    inc = sub["include"].to_numpy()[~empty] == 1
    print("same, included participants only: median %.3f, 5%% %.3f, 95%% %.3f" % (np.median(ac[inc]), *np.quantile(ac[inc], [.05, .95])))
    pm = np.median(ac, 1)
    print("participant-median lag-1 among included: min %.3f max %.3f" % (pm[inc].min(), pm[inc].max()))
    print("included participants with median lag-1 below 0.2: %d of %d ; above 0.9: %d"
          % ((pm[inc] < .2).sum(), inc.sum(), (pm[inc] > .9).sum()))
    q = pd.read_csv(OUT / "build_qc.csv")                       # kept per participant, deliberately not split by group here
    q["lag1_median"] = np.nan
    q.loc[~empty, "lag1_median"] = pm.round(4)
    q.to_csv(OUT / "build_qc.csv", index=False)
    pd.set_option("display.width", 200, "display.max_columns", 30)
    print(sub.groupby(["group", "scanner"]).agg(n=("id", "size"), included=("include", "sum"), frames_med=("frames", "median"),
                                                frames_min=("frames", "min"), fd_raw=("fd_raw", "mean"), fd=("fd", "mean"),
                                                ghost=("ghost", "sum"), age=("age", "mean")).round(3))
    pd.set_option("display.width", 200, "display.max_columns", 30)
    print(sub.groupby(["group", "scanner", "include"]).size().unstack(fill_value=0))
    print(sub.groupby(["group", "scanner", "ghost"]).size().unstack(fill_value=0))
    print(sub[sub.include == 1].groupby(["group", "scanner"]).agg(n=("id", "size"), frames_med=("frames", "median"), fd=("fd", "mean"),
                                                                    age=("age", "mean"), male=("sex", lambda x: (x == "Male").sum())).round(3))

def mni_order():
    """Included patients, each followed by an included control from the same scanner, scanners alternating."""
    rows = [r for r in csv.DictReader(open(OUT / "ucla_subjects.csv")) if r["include"] == "1"]
    pool = {(g, s): [r["id"] for r in rows if r["group"] == g and r["scanner"] == s]
            for g in ("Patient", "Control") for s in ("35343", "35426")}
    out = []
    while pool["Patient", "35343"] or pool["Patient", "35426"]:
        for s in ("35426", "35343"):
            if pool["Patient", s]:
                out.append(pool["Patient", s].pop(0))
                if pool["Control", s]:
                    out.append(pool["Control", s].pop(0))
    return out


def download_mni(stop_at, files=2, conns=8):
    """Optional: 100 MB MNI volumes, each fetched as `conns` byte ranges. Starts no new file after stop_at (HH:MM UTC)."""
    size = {r["id"]: int(r["size_mni"]) for r in csv.DictReader(open(OUT / "cohort.csv"))}

    def piece(url, a, b, dest):
        for k in range(8):
            try:
                req = urllib.request.Request(url, headers={"Range": f"bytes={a}-{b}", "User-Agent": "python-urllib"})
                with urllib.request.urlopen(req, timeout=60) as r, open(dest, "wb") as f:
                    while chunk := r.read(1 << 16):
                        f.write(chunk)
                if dest.stat().st_size == b - a + 1:
                    return
            except Exception:
                pass
            time.sleep(min(30, 2 ** k))
        raise RuntimeError(f"gave up on {dest.name}")

    def one(sub):
        if time.strftime("%H:%M", time.gmtime()) >= stop_at:
            return None
        dest = OUT / "raw_mni" / sub / (sub + MNI)
        if dest.exists() and dest.stat().st_size == size[sub]:
            return sub
        dest.parent.mkdir(parents=True, exist_ok=True)
        cut = [size[sub] * i // conns for i in range(conns + 1)]
        parts = [dest.with_name(f"{dest.name}.{i}.part") for i in range(conns)]
        with ThreadPoolExecutor(conns) as ex:
            list(ex.map(lambda i: piece(f"{BUCKET}/{PREFIX}/{sub}/func/{dest.name}", cut[i], cut[i + 1] - 1, parts[i]), range(conns)))
        with open(dest.with_name(dest.name + ".join"), "wb") as f:
            for q in parts:
                f.write(q.read_bytes())
                q.unlink()
        dest.with_name(dest.name + ".join").replace(dest)
        assert dest.stat().st_size == size[sub]
        print(time.strftime("%H:%M:%S", time.gmtime()), "done", sub, flush=True)
        return sub

    with ThreadPoolExecutor(files) as ex:
        got = [s for s in ex.map(one, mni_order()) if s]
    print("complete:", got)

ASEG = dict(Laccumb=26, Lamyg=18, Lcaud=11, Lhippo=17, Lpal=13, Lput=12, Lthal=10,
            Raccumb=58, Ramyg=54, Rcaud=50, Rhippo=53, Rpal=52, Rput=51, Rthal=49, Lcereb=8, Rcereb=47)  # COBRE order
ATLAS = OUT / "atlas" / "tpl-MNI152NLin2009cAsym_res-02_seg-aseg_dseg.nii.gz"   # from templateflow.s3.amazonaws.com


def one_deep(sub):
    """Deep-structure series of one participant from the MNI volume. None when the volume is not on disk."""
    import nibabel as nib
    import numpy as np
    import pandas as pd
    f = OUT / "raw_mni" / sub / (sub + MNI)
    if not f.exists():
        return None
    img, atl = nib.load(f), nib.load(ATLAS)
    vol = np.asarray(img.dataobj, dtype="f4")
    lab = np.asarray(atl.dataobj).astype(int)
    # share of each BOLD voxel (3 x 3 x 4 mm) that every structure fills, from the 2 mm atlas voxels that fall in it
    ijk = np.argwhere(lab > 0)
    tgt = np.rint(nib.affines.apply_affine(np.linalg.inv(img.affine) @ atl.affine, ijk)).astype(int)
    inside = ((tgt >= 0) & (tgt < vol.shape[:3])).all(1)
    ijk, tgt = ijk[inside], tgt[inside]
    flat = np.ravel_multi_index(tgt.T, vol.shape[:3])
    total = np.bincount(np.ravel_multi_index(np.rint(nib.affines.apply_affine(
        np.linalg.inv(img.affine) @ atl.affine, np.argwhere(np.ones(lab.shape, bool)))).astype(int).clip(0, np.array(vol.shape[:3]) - 1).T,
        vol.shape[:3]), minlength=np.prod(vol.shape[:3]))
    v2 = vol.reshape(-1, vol.shape[3])
    live = v2.std(1) > 0
    y, nvox = [], []
    for code in ASEG.values():
        hit = np.bincount(flat[lab[tuple(ijk.T)] == code], minlength=len(total))
        m = (hit > 0.5 * np.maximum(total, 1)) & live          # voxels that the structure fills by more than half
        y.append(v2[m].mean(0))
        nvox.append(int(m.sum()))
    y = np.stack(y, 1).astype("f8")
    conf = pd.read_csv(RAW / sub / (sub + SUFFIX["confounds"]), sep="\t", na_values="n/a")
    assert len(conf) == len(y), sub
    r, g, keep, fd, X, csf = denoise(y, conf)
    ts = np.full((N_FRAMES, len(ASEG)), np.nan, "f4")
    ts[:min(len(y), N_FRAMES)] = r[:N_FRAMES]
    return dict(id=sub, ts=ts, nvox=nvox, zooms=[float(z) for z in img.header.get_zooms()], shape=list(vol.shape))


def build_deep(workers=2):
    import numpy as np
    from concurrent.futures import ProcessPoolExecutor
    subs = sorted(d.name for d in (OUT / "raw_mni").iterdir() if (d / (d.name + MNI)).exists())
    with ProcessPoolExecutor(workers) as ex:
        res = [r for r in ex.map(one_deep, subs) if r]
    np.savez_compressed(OUT / "ucla_deep_ts.npz", ts=np.stack([r["ts"] for r in res]), ids=np.array([r["id"] for r in res]),
                        names=np.array(list(ASEG)), nvox=np.array([r["nvox"] for r in res]))
    print(len(res), "participants:", [r["id"] for r in res])
    print("voxels per structure, min and max over participants:",
          dict(zip(ASEG, zip(np.min([r["nvox"] for r in res], 0).tolist(), np.max([r["nvox"] for r in res], 0).tolist()))))
    print("voxel sizes and TR:", {tuple(r["zooms"]) for r in res}, "shapes:", {tuple(r["shape"]) for r in res})


if __name__ == "__main__":
    cmd = sys.argv[1] if len(sys.argv) > 1 else ""
    if cmd == "cohort":
        cohort()
    elif cmd == "download":
        download(int(sys.argv[2]) if len(sys.argv) > 2 else 16, reverse="reverse" in sys.argv)
    elif cmd == "build":
        build()
    elif cmd == "download_mni":
        download_mni(sys.argv[2])
    elif cmd == "build_deep":
        build_deep()
    elif cmd == "check":
        check()
    else:
        sys.exit(__doc__)
