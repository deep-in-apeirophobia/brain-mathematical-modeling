#!/usr/bin/env python3
"""Build UCLA CNP (ds000030) parcellated resting-state series from the Bryant et al. Zenodo release.

Source: Zenodo record 10431855 (DOI 10.5281/zenodo.10431855), CC BY 4.0.
Nothing here computes connectivity, forecasting or group differences: it reshapes the
released series and writes quality-control summaries only.

Run from anywhere (raw downloads are data only, never executed):

  uv run --no-project --with requests,numpy,pandas,pyarrow \
      python -I -B prepare_ucla_zenodo.py list   # show the archive's members (range requests)
  ... python -I prepare_ucla_zenodo.py fetch     # pull only the members needed into raw/
  ... python -I prepare_ucla_zenodo.py confounds # fMRIPrep confounds (motion) + participants.tsv
  ... python -I prepare_ucla_zenodo.py build     # write ucla_zenodo_ts.npz, subjects csv, qc json
"""
import argparse
import concurrent.futures as cf
import json
import struct
import time
import zlib
from pathlib import Path

HERE = Path(__file__).resolve().parent
RAW = HERE / "raw"
RECORD = "10431855"
API = f"https://zenodo.org/api/records/{RECORD}"
PARTICIPANTS = "https://raw.githubusercontent.com/OpenNeuroDatasets/ds000030/1.0.0/participants.tsv"
CONFOUNDS = ("https://s3.amazonaws.com/openneuro/ds000030/ds000030_R1.0.5/uncompressed/derivatives/"
             "fmriprep/{s}/func/{s}_task-rest_bold_confounds.tsv")
# Members wanted from the archive, matched on the end of the member path.
WANT = ("input_data/UCLA_CNP_fMRI_TS.feather", "input_data/UCLA_CNP_sample_metadata.feather",
        "input_data/UCLA_CNP_Brain_Region_info.csv", "input_data/UCLA_CNP_Brain_Region_Lookup.feather",
        "movement_data/UCLA_CNP/UCLA_CNP_Mean_FD_Power.txt",
        "input_data/UCLA_CNP_participants_to_drop_lenient.txt")
GROUPS = {"SCHZ": "Patient", "CONTROL": "Control"}
TR = 2.0


_SESSION = None


def session():
    """requests session (certifi CA bundle) that retries Zenodo's intermittent 5xx answers."""
    global _SESSION
    if _SESSION is None:
        import requests
        from requests.adapters import HTTPAdapter
        from urllib3.util.retry import Retry
        _SESSION = requests.Session()
        _SESSION.headers["User-Agent"] = "research-script/1.0"
        retry = Retry(total=0)  # http_range paces its own retries
        _SESSION.mount("https://", HTTPAdapter(max_retries=retry, pool_maxsize=32))
    return _SESSION


def get(url, timeout=60):
    r = session().get(url, timeout=timeout)
    r.raise_for_status()
    return r.content


def record_files():
    cache = RAW / "zenodo_record.json"  # record metadata, kept so a Zenodo outage does not block a rerun
    if not cache.exists():
        RAW.mkdir(parents=True, exist_ok=True)
        cache.write_bytes(get(API))
    rec = json.loads(cache.read_text())
    return [(f["key"], f["size"], f["links"]["self"]) for f in rec["files"]]


def http_range(url, start, end, tries=400):
    """Bytes start..end inclusive, retried: Zenodo answered 500 to most requests when this was written."""
    want = end - start + 1
    for _ in range(tries):
        try:
            r = session().get(url, headers={"Range": f"bytes={start}-{end}"}, timeout=(20, 120))
            if r.status_code == 206 and len(r.content) == want:
                return r.content
        except Exception:
            pass
        time.sleep(3)
    raise RuntimeError(f"range {start}-{end} failed after {tries} tries")


def http_range_parallel(url, start, end, chunk=2500000, workers=16):
    """Fetch a byte range in chunks; finished chunks are kept in raw/_parts so a rerun resumes."""
    parts = RAW / "_parts"
    parts.mkdir(parents=True, exist_ok=True)

    def one(sp):
        f = parts / f"{sp[0]}-{sp[1]}.bin"
        if f.exists() and f.stat().st_size == sp[1] - sp[0] + 1:
            return f.read_bytes()
        b = http_range(url, *sp)
        f.write_bytes(b)
        return b

    spans = [(a, min(a + chunk - 1, end)) for a in range(start, end + 1, chunk)]
    with cf.ThreadPoolExecutor(workers) as ex:
        return b"".join(ex.map(one, spans))


def zip_directory(url, size):
    """Central directory of a remote zip from its last bytes only (no zip64 sizes expected or handled)."""
    cache = RAW / "zip_tail.bin"
    tail_len = min(size, 4 << 20)
    tail = cache.read_bytes() if cache.exists() else http_range(url, size - tail_len, size - 1)
    e = tail.rfind(b"PK\x05\x06")
    assert e >= 0, "no end-of-central-directory record"
    n, cd_size, cd_off = struct.unpack("<HII", tail[e + 10:e + 20])
    assert n != 0xFFFF and cd_off != 0xFFFFFFFF, "zip64 archive: not handled"
    if cd_off < size - len(tail):
        tail = http_range_parallel(url, cd_off, size - 1)
    if not cache.exists():
        cache.write_bytes(tail)
    cd = tail[cd_off - (size - len(tail)):]
    out, o = [], 0
    for _ in range(n):
        (sig, _vm, _vn, _fl, method, _t, _d, crc, csize, usize, fl, xl, cl, _dk, _ia, _ea,
         lho) = struct.unpack("<IHHHHHHIIIHHHHHII", cd[o:o + 46])
        assert sig == 0x02014B50
        out.append(dict(name=cd[o + 46:o + 46 + fl].decode("utf8", "replace"), method=method, crc=crc,
                        csize=csize, usize=usize, offset=lho))
        o += 46 + fl + xl + cl
    return out


def zip_member(url, m, size):
    """Local header and data in one range (header length guessed generously), then inflate and check."""
    guess = 30 + len(m["name"].encode()) + 512
    end = min(size - 1, m["offset"] + guess + m["csize"] - 1)
    blob = http_range_parallel(url, m["offset"], end)
    assert blob[:4] == b"PK\x03\x04"
    fl, xl = struct.unpack("<HH", blob[26:30])
    raw = blob[30 + fl + xl:30 + fl + xl + m["csize"]]
    assert len(raw) == m["csize"], "local header longer than guessed"
    data = zlib.decompress(raw, -15) if m["method"] == 8 else raw
    assert m["method"] in (0, 8) and len(data) == m["usize"] and zlib.crc32(data) == m["crc"], "bad member"
    return data


def cmd_list(_):
    for key, size, url in record_files():
        print(f"{size:>13,d}  {key}  {url}")
        if key.lower().endswith(".zip"):
            for m in zip_directory(url, size):
                print(f"    {m['usize']:>13,d} {m['csize']:>13,d}  {m['name']}")


def cmd_fetch(_):
    RAW.mkdir(parents=True, exist_ok=True)
    for key, size, url in record_files():
        if not key.lower().endswith(".zip"):
            continue
        todo = [m for m in zip_directory(url, size)
                if m["name"] in WANT and not (RAW / Path(m["name"]).name).exists()]
        todo.sort(key=lambda m: WANT.index(m["name"]))  # time series first

        def one(m):
            name = Path(m["name"]).name  # flat, fixed names: no path taken from the archive
            print(f"fetch {m['name']} ({m['csize']:,d} bytes compressed)", flush=True)
            (RAW / name).write_bytes(zip_member(url, m, size))
            print(f"done  {name}", flush=True)

        with cf.ThreadPoolExecutor(3) as ex:
            list(ex.map(one, todo))


def cmd_confounds(_):
    (RAW / "confounds").mkdir(parents=True, exist_ok=True)
    p = RAW / "participants.tsv"
    if not p.exists():
        p.write_bytes(get(PARTICIPANTS))
    ids = [l.split("\t")[0] for l in p.read_text().splitlines()[1:] if l.split("\t")[1] in GROUPS]

    def one(s):
        out = RAW / "confounds" / f"{s}_confounds.tsv"
        if out.exists():
            return s, "have"
        try:
            out.write_bytes(get(CONFOUNDS.format(s=s), timeout=120))
            return s, "ok"
        except Exception as e:  # 404 = no resting scan in the fMRIPrep derivatives
            return s, f"missing ({e})"

    with cf.ThreadPoolExecutor(8) as ex:
        for s, st in ex.map(one, ids):
            if st.startswith("missing"):
                print(s, st)


def mean_fd(path):
    import pandas as pd
    if not path.exists():
        return float("nan"), 0
    c = pd.read_csv(path, sep="\t", usecols=["FramewiseDisplacement"], na_values=["n/a"])
    v = c["FramewiseDisplacement"]
    return float(v.mean(skipna=True)), int(len(v))  # first frame is n/a by definition


def cmd_build(_):
    import numpy as np
    import pandas as pd

    part = pd.read_csv(RAW / "participants.tsv", sep="\t", na_values=["n/a"])
    part = part[part["diagnosis"].isin(GROUPS)].set_index("participant_id")

    ts = pd.read_feather(RAW / "UCLA_CNP_fMRI_TS.feather")
    print("feather columns:", list(ts.columns), "rows:", len(ts))
    print("Noise_Proc values:", ts["Noise_Proc"].unique().tolist() if "Noise_Proc" in ts else "n/a")
    released_ids = sorted(ts["Sample_ID"].unique())
    ts = ts[ts["Sample_ID"].isin(part.index)]

    lookup = RAW / "UCLA_CNP_Brain_Region_Lookup.feather"
    if lookup.exists():
        lk = pd.read_feather(lookup).sort_values("Index")
        names = [str(x).strip() for x in lk["Brain_Region"]]
        order_src = "release lookup table (Index order)"
    else:
        names = list(dict.fromkeys(str(x).strip() for x in ts["Brain_Region"]))
        order_src = "order of first appearance in the feather"
    ts = ts.assign(Brain_Region=ts["Brain_Region"].astype(str).str.strip())
    assert set(ts["Brain_Region"]) == set(names), "region names differ from lookup"

    ids = sorted(ts["Sample_ID"].unique())
    tps = sorted(ts["timepoint"].unique())
    cube = (ts.pivot_table(index=["Sample_ID", "timepoint"], columns="Brain_Region", values="values",
                           aggfunc="first").reindex(columns=names))
    cube = cube.reindex(pd.MultiIndex.from_product([ids, tps], names=["Sample_ID", "timepoint"]))
    arr = cube.to_numpy(dtype=np.float64).reshape(len(ids), len(tps), len(names))

    # Drop people whose released series are unusable (all zero / constant / NaN).
    sd = arr.std(axis=1)  # subjects x regions
    bad_nan = np.isnan(arr).any(axis=(1, 2))
    bad_const = (np.nan_to_num(sd) == 0).any(axis=1)
    dropped = {s: ("NaN" if bad_nan[i] else "constant region(s)") for i, s in enumerate(ids)
               if bad_nan[i] or bad_const[i]}
    keep = ~(bad_nan | bad_const)
    arr, ids = arr[keep], [s for s, k in zip(ids, keep) if k]

    rel_fd = {}
    f = RAW / "UCLA_CNP_Mean_FD_Power.txt"
    if f.exists():
        t = pd.read_csv(f, header=None, names=["id", "fd"])
        rel_fd = dict(zip(t["id"].astype(str).str.strip(), pd.to_numeric(t["fd"], errors="coerce")))
    # The release's own motion exclusion is mean FD (its estimate) > 0.55 mm; the list file says the same.
    rel_drop = {k for k, v in rel_fd.items() if v > 0.55}
    f = RAW / "UCLA_CNP_participants_to_drop_lenient.txt"
    if f.exists():
        rel_drop |= {l.strip() for l in f.read_text().splitlines() if l.strip()}

    rows = []
    for s in ids:
        fd, n_conf = mean_fd(RAW / "confounds" / f"{s}_confounds.tsv")
        rows.append(dict(
            id=s, group=GROUPS[part.loc[s, "diagnosis"]], age=part.loc[s, "age"],
            sex=part.loc[s, "gender"], scanner=str(int(part.loc[s, "ScannerSerialNumber"]))
            if pd.notna(part.loc[s, "ScannerSerialNumber"]) else "", frames=arr.shape[1], fd=fd,
            fd_source="fmriprep confounds FramewiseDisplacement (mean, Power)",
            fd_release=rel_fd.get(s, float("nan")),
            release_motion_exclusion=int(s in rel_drop)))
    sub = pd.DataFrame(rows)
    sub.to_csv(HERE / "ucla_zenodo_subjects.csv", index=False)
    np.savez_compressed(HERE / "ucla_zenodo_ts.npz", ts=arr.astype(np.float32),
                        names=np.array(names, dtype="U64"), ids=np.array(ids, dtype="U16"))

    # ---- quality control only (no connectivity, no forecasting, no group contrasts of signal) ----
    z = (arr - arr.mean(1, keepdims=True)) / arr.std(1, keepdims=True)
    ac1 = (z[:, 1:] * z[:, :-1]).mean(1)  # subjects x regions, pooled summary only
    idx = {n: i for i, n in enumerate(names)}
    # pooled power spectrum: where the signal power sits (tells whether a band-pass was applied)
    freqs = np.fft.rfftfreq(arr.shape[1], d=TR)
    pw = (np.abs(np.fft.rfft(z, axis=1)) ** 2).mean(axis=(0, 2))
    pw = pw[1:] / pw[1:].sum()
    fr = freqs[1:]
    sub_sd = np.median(arr.std(1), axis=1)  # one number per person: median regional SD
    both = sub[["fd", "fd_release"]].dropna()
    want = ["Left-Thalamus-Proper", "Right-Thalamus-Proper"] + [
        f"ctx-{h}-{r}" for r in ("precentral", "postcentral", "paracentral") for h in ("lh", "rh")]
    qc = dict(
        shape=list(arr.shape), dtype="float32", tr_seconds=TR, region_order=order_src,
        released_ids=len(released_ids), kept=len(ids), dropped_unusable=dropped,
        in_participants_not_in_release=sorted(set(part.index) - set(released_ids)),
        nan_count=int(np.isnan(arr).sum()), constant_regions=int((arr.std(1) == 0).sum()),
        per_subject_mean_abs=dict(min=float(np.abs(arr).mean((1, 2)).min()),
                                  max=float(np.abs(arr).mean((1, 2)).max())),
        region_sd=dict(min=float(arr.std(1).min()), median=float(np.median(arr.std(1))),
                       max=float(arr.std(1).max())),
        region_mean=dict(min=float(arr.mean(1).min()), median=float(np.median(arr.mean(1))),
                         max=float(arr.mean(1).max())),
        lag1_autocorr_pooled=dict(min=float(ac1.min()), p05=float(np.quantile(ac1, .05)),
                                  median=float(np.median(ac1)), p95=float(np.quantile(ac1, .95)),
                                  max=float(ac1.max())),
        power_fraction_pooled={"below_0.01Hz": float(pw[fr < 0.01].sum()),
                               "0.01_to_0.1Hz": float(pw[(fr >= 0.01) & (fr <= 0.1)].sum()),
                               "above_0.1Hz": float(pw[fr > 0.1].sum()), "nyquist_Hz": float(fr.max())},
        per_subject_median_region_sd=dict(min=float(sub_sd.min()), median=float(np.median(sub_sd)),
                                          p95=float(np.quantile(sub_sd, .95)), max=float(sub_sd.max())),
        subjects_with_a_region_sd_over_10=[ids[i] for i in np.where((arr.std(1) > 10).any(1))[0]],
        fd_vs_release_fd=dict(n=int(len(both)), pearson_r=float(both.corr().iloc[0, 1]),
                              median_ratio=float((both["fd"] / both["fd_release"]).median())),
        release_fd_over_055=sorted(rel_drop & set(part.index)),
        region_index_0based={n: idx.get(n) for n in want},
        counts_group_by_scanner=sub.groupby(["group", "scanner"]).size().unstack(fill_value=0).to_dict(),
        fd_by_group_scanner=sub.groupby(["group", "scanner"])["fd"].agg(["count", "mean", "median", "max"])
        .round(4).reset_index().to_dict("records"),
        fd_missing=sub.loc[sub["fd"].isna(), "id"].tolist(),
        fd_over_055=sub.loc[sub["fd"] > 0.55, "id"].tolist(),
        release_motion_exclusions_in_kept=sorted(rel_drop & set(ids)),
        names=names)
    (HERE / "ucla_zenodo_qc.json").write_text(json.dumps(qc, indent=1, default=str))
    print(json.dumps({k: v for k, v in qc.items() if k != "names"}, indent=1, default=str))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd", choices=["list", "fetch", "confounds", "build"])
    a = ap.parse_args()
    {"list": cmd_list, "fetch": cmd_fetch, "confounds": cmd_confounds, "build": cmd_build}[a.cmd](a)
