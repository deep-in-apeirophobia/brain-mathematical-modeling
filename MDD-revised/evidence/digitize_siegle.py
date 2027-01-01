#!/usr/bin/env python3
"""Digitize group-mean amygdala time courses from Siegle et al. 2002 and 2007.

Run:  uv run --no-project --with pymupdf --with pillow --with numpy python -I digitize_siegle.py

Downloads the two PDFs into .cache/ (gitignored), pulls the embedded figure
images, converts curve pixels to % signal change with calibration.json, and
writes targets/negative_recovery_targets.json and .csv. Only published group
means are read; no participant-level data are touched.
"""
import csv
import hashlib
import io
import json
import subprocess
import sys
from pathlib import Path

import pymupdf
import numpy as np
from PIL import Image

HERE = Path(__file__).resolve().parent
CACHE = HERE / ".cache"
OUT = HERE / "targets"
CAL = json.loads((HERE / "calibration.json").read_text())
OVERLAY = []  # digitized vertices in pixel space, for the optional visual check


def fetch(key):
    c = CAL[key]
    path = CACHE / f"{key}.pdf"
    if not path.exists():
        CACHE.mkdir(exist_ok=True)
        subprocess.run(["curl", "-sSfL", "--retry", "4", "--retry-delay", "20", "-A", "Mozilla/5.0 figure-digitizer",
                        "-o", str(path), c["pdf_url"]], check=True)
    sha = hashlib.sha256(path.read_bytes()).hexdigest()
    if sha != c["pdf_sha256"]:
        sys.exit(f"{key}: PDF sha256 {sha} differs from the calibrated file; recheck calibration.json")
    return path


def figure_image(pdf, size):
    doc = pymupdf.open(pdf)
    for page in doc:
        for info in page.get_images(full=True):
            d = doc.extract_image(info[0])
            if [d["width"], d["height"]] == size:
                return np.asarray(Image.open(io.BytesIO(d["image"])).convert("RGB")).astype(int)
    sys.exit(f"{pdf}: no embedded image of size {size}")


def colour_mask(img, colour):
    r, g, b = img[..., 0], img[..., 1], img[..., 2]
    if colour == "green":
        return (g > r + 40) & (g > b + 40)
    if colour == "blue":
        return (b > r + 40) & (b > g + 40)
    return (r > g + 40) & (r > b + 40)


def trace_polyline(mask, box, n=8):
    """Return y pixel (and a digitization sd in px) of a piecewise-linear curve at n equally spaced x."""
    x0, x1, y0, y1 = box
    xs = [x0 + (x1 - x0) * k / (n - 1) for k in range(n)]
    sub = np.zeros_like(mask)
    sub[y0 - 3 : y1 + 4, x0 : x1 + 1] = mask[y0 - 3 : y1 + 4, x0 : x1 + 1]
    cols = {}
    for x in range(x0, x1 + 1):
        ys = np.nonzero(sub[:, x])[0]
        if len(ys):
            cols[x] = float(np.median(ys))
    est = [[] for _ in range(n)]
    for k in range(n - 1):
        a, b = xs[k], xs[k + 1]
        pts = [(x, y) for x, y in cols.items() if a + 0.2 * (b - a) <= x <= b - 0.2 * (b - a)]
        if len(pts) < 3:
            continue
        px, py = np.array(pts).T
        slope, icpt = np.polyfit(px, py, 1)
        est[k].append(slope * a + icpt)
        est[k + 1].append(slope * b + icpt)
    ys, sds = [], []
    for k in range(n):
        if est[k]:
            ys.append(float(np.mean(est[k])))
            sds.append(max(0.75, float(np.ptp(est[k])) / 2) if len(est[k]) > 1 else 1.5)
        else:  # occluded on both sides: fall back to ink nearest the vertex column
            near = [cols[x] for x in cols if abs(x - xs[k]) <= 2]
            ys.append(float(np.median(near)) if near else float("nan"))
            sds.append(3.0)
    return ys, sds, xs


def digitize_2002():
    c = CAL["siegle2002"]
    img = figure_image(fetch("siegle2002"), c["image_size"])
    out = {}
    for name, p in c["panels"].items():
        scale_rel = 0.02 if p["y_cal"] == "ticks" else 0.05
        for label, colour in p["curves"].items():
            ys, sds, xs = trace_polyline(colour_mask(img, colour), p["box"])
            if np.isnan(ys[0]):  # scan 1 hidden under another curve: it is the baseline, 0 by definition
                ys[0] = p["y0_px"]
            OVERLAY.extend(zip(xs, ys))
            vals = [(p["y0_px"] - y) / p["px_per_unit"] for y in ys]
            # digitization sd: vertex fit + 1 px zero offset, plus relative scale error
            dsd = [float(np.hypot(np.hypot(s, 1.0) / p["px_per_unit"], scale_rel * abs(v))) for s, v in zip(sds, vals)]
            out[(name, label)] = (vals, dsd)
    if "--overlay" in sys.argv:  # writes a local, gitignored PNG with the vertices marked
        from PIL import ImageDraw
        pic = Image.fromarray(img.astype("uint8")).resize((img.shape[1] * 3, img.shape[0] * 3), Image.LANCZOS)
        draw = ImageDraw.Draw(pic)
        for x, y in OVERLAY:
            draw.ellipse([3 * x - 5, 3 * y - 5, 3 * x + 5, 3 * y + 5], outline=(255, 0, 255), width=2)
        pic.save(CACHE / "overlay_siegle2002.png")
    return out


def digitize_2007():
    c = CAL["siegle2007"]
    img = figure_image(fetch("siegle2007"), c["image_size"])
    grey = img.mean(axis=2)
    out = {}
    for side, p in c["panels"].items():
        for group, verts in p["vertices_px"].items():
            vals, dsd = [], []
            for x, y in verts:
                xi, yi = int(round(x)), int(round(y))
                if grey[yi - 4 : yi + 5, xi - 4 : xi + 5].min() > 110:
                    sys.exit(f"siegle2007 {side} {group}: no ink near vertex {(x, y)}")
                v = (p["y0_px"] - y) / p["px_per_unit"]
                vals.append(v)
                # +-2 px reading error, 5 % scale error (scale from tick labels)
                dsd.append(float(np.hypot(2.0 / p["px_per_unit"], 0.05 * abs(v))))
            out[(side, group)] = (vals, dsd)
    return out


def roughness_sd(v):
    """Noise heuristic: sd of second differences / sqrt(6) (white-noise identity)."""
    d2 = np.diff(np.asarray(v), 2)
    return float(np.sqrt(np.mean(d2**2) / 6))


def main():
    d02, d07 = digitize_2002(), digitize_2007()
    series = []

    # --- Siegle 2007: calibration set -------------------------------------------------
    # Reported window statistics (Table 2, row 1) give the sampling uncertainty.
    rep07 = {
        "left": {"window_s": [6.0, 9.0], "t": -2.18, "df": 38, "D": -0.06, "d": -0.69},
        "right": {"window_s": [4.5, 10.5], "t": -2.73, "df": 38, "D": -0.10, "d": -0.86},
    }
    n07 = {"depressed": 19, "control": 21}
    for (side, group), (vals, dsd) in d07.items():
        r = rep07[side]
        pooled_sd = abs(r["D"] / r["d"])
        series.append({
            "id": f"siegle2007_amygdala_{side}_{group}_negative",
            "role": "calibration",
            "study": "siegle2007", "region": f"{side} amygdala (traced)", "group": group, "n": n07[group],
            "condition": "negative words", "units": "% BOLD change from scan 1 of the trial",
            "scan_index": list(range(1, 9)),
            "scan_start_s": [1.5 * k for k in range(8)], "scan_end_s": [1.5 * (k + 1) for k in range(8)],
            "stimulus_onset_s": 1.0,
            "value": [round(v, 4) for v in vals],
            "digitization_sd": [round(s, 4) for s in dsd],
            "sem_window_mean": round(pooled_sd / n07[group] ** 0.5, 4),
            "sem_source": f"pooled SD = |D/d| = {pooled_sd:.3f} from Table 2 ({r['window_s']} s window); lower bound for single scans",
        })

    # --- Siegle 2002: held-out, delayed test ------------------------------------------
    n02 = {"depressed": 7, "control": 10}
    for (panel, label), (vals, dsd) in d02.items():
        side, grp = panel.split("_")
        if grp == "overall":
            group, cond, sid = label, "all valences (overall mean)", f"siegle2002_amygdala_{side}_{label}_overall"
        else:
            group, cond, sid = grp, f"{label} words", f"siegle2002_amygdala_{side}_{grp}_{label}"
        series.append({
            "id": sid, "role": "heldout_delayed_test",
            "study": "siegle2002", "region": f"{side} amygdala (traced)", "group": group, "n": n02[group],
            "condition": cond, "units": "% MR signal change from scan 1 of the trial pair",
            "scan_index": list(range(1, 9)),
            "scan_start_s": [4.0 * k for k in range(8)], "scan_end_s": [4.0 * (k + 1) for k in range(8)],
            "stimulus_onset_s": 3.0,
            "value": [round(v, 4) for v in vals],
            "digitization_sd": [round(s, 4) for s in dsd],
            "sem_window_mean": None,
            "noise_sd_heuristic": round(roughness_sd(vals), 4),
            "sem_source": "no error bars or SDs published; noise_sd_heuristic = rms second difference / sqrt(6)",
        })
    by_id = {s["id"]: s for s in series}

    # --- checks -----------------------------------------------------------------------
    checks = []
    for side in ("left", "right"):
        r = rep07[side]
        dep, ctl = by_id[f"siegle2007_amygdala_{side}_depressed_negative"], by_id[f"siegle2007_amygdala_{side}_control_negative"]
        idx = [k for k in range(8) if r["window_s"][0] <= dep["scan_end_s"][k] <= r["window_s"][1]]
        diff = float(np.mean([ctl["value"][k] - dep["value"][k] for k in idx]))
        checks.append({"check": f"2007 {side}: digitized control-minus-depressed mean over {r['window_s']} s vs reported D",
                       "digitized": round(diff, 3), "reported": r["D"], "se_reported": round(abs(r["D"] / r["t"]), 3)})
    for side in ("left", "right"):
        for g in ("depressed", "control"):
            m = np.mean([by_id[f"siegle2002_amygdala_{side}_{g}_{v}"]["value"] for v in ("negative", "positive", "neutral")], axis=0)
            o = np.array(by_id[f"siegle2002_amygdala_{side}_{g}_overall"]["value"])
            checks.append({"check": f"2002 {side} {g}: mean of three valence curves vs 'overall mean' panel",
                           "rms_difference": round(float(np.sqrt(np.mean((m - o) ** 2))), 4),
                           "max_abs_difference": round(float(np.max(np.abs(m - o))), 4)})

    # --- summary targets for model comparison ------------------------------------------
    def late(sid, idx):
        return round(float(np.mean([by_id[sid]["value"][k] for k in idx])), 4)

    targets = []
    for side in ("left", "right"):
        for g in ("depressed", "control"):
            neg, neu, pos = (f"siegle2002_amygdala_{side}_{g}_{v}" for v in ("negative", "neutral", "positive"))
            v = by_id[neg]["value"]
            targets.append({
                "study": "siegle2002", "region": f"{side} amygdala", "group": g,
                "early_mean_scans_2_4_negative": late(neg, [1, 2, 3]),
                "late_mean_scans_6_8_negative": late(neg, [5, 6, 7]),
                "late_minus_early_negative": round(late(neg, [5, 6, 7]) - late(neg, [1, 2, 3]), 4),
                "late_negative_minus_positive": round(late(neg, [5, 6, 7]) - late(pos, [5, 6, 7]), 4),
                "late_negative_minus_neutral": round(late(neg, [5, 6, 7]) - late(neu, [5, 6, 7]), 4),
                "peak_scan_negative": int(np.argmax(v)) + 1,
            })

    doc = {
        "schema": "negative-recovery-targets/1",
        "generated_by": "digitize_siegle.py",
        "sources": {k: {"pdf_url": CAL[k]["pdf_url"], "pdf_sha256": CAL[k]["pdf_sha256"], "figure": CAL[k]["figure"]} for k in CAL if not k.startswith("_")},
        "design": json.loads((HERE / "design.json").read_text()),
        "series": series,
        "summary_targets_2002": targets,
        "checks": checks,
    }
    OUT.mkdir(exist_ok=True)
    (OUT / "negative_recovery_targets.json").write_text(json.dumps(doc, indent=1) + "\n")
    with open(OUT / "negative_recovery_targets.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["series_id", "role", "study", "region", "group", "n", "condition", "scan", "scan_start_s", "scan_end_s",
                    "s_after_stimulus_onset_at_scan_mid", "value_pct", "digitization_sd", "sem_window_mean", "noise_sd_heuristic"])
        for s in series:
            for k in range(8):
                mid = (s["scan_start_s"][k] + s["scan_end_s"][k]) / 2 - s["stimulus_onset_s"]
                w.writerow([s["id"], s["role"], s["study"], s["region"], s["group"], s["n"], s["condition"], k + 1,
                            s["scan_start_s"][k], s["scan_end_s"][k], mid, s["value"][k], s["digitization_sd"][k],
                            s.get("sem_window_mean") or "", s.get("noise_sd_heuristic", "")])
    for c in checks:
        print(c)
    for t in targets:
        print(t)
    for s in series:
        print(s["id"], s["value"])


if __name__ == "__main__":
    main()
