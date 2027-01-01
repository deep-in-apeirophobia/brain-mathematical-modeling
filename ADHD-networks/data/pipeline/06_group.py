"""Group-level region summaries (no participant-level values): mean, SD, n, one-sample t per region for
CONTROL and ADHD, and Welch t for ADHD minus CONTROL, per contrast. Writes DATA/group_maps.npz and prints
mean t by network for the main contrasts.
Run: uv run --no-project --with numpy python -I pipeline/06_group.py"""
import os, sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))  # -I drops the script dir
from s3util import *
import numpy as np, warnings
warnings.simplefilter("ignore")
d = np.load(os.path.join(DATA, "private", "cnp_betas.npz"))
at = np.load(os.path.join(DATA, "atlas.npz"))
dx = d["diagnosis"]
MIN_N = 5  # never publish a statistic that rests on fewer participants than this
def stats(beta, pre):
    out = {}
    for g in ("control", "adhd"):
        b = beta[dx == g.upper()]
        n = np.isfinite(b).sum(0)
        m, sd = np.nanmean(b, 0), np.nanstd(b, 0, ddof=1)
        t = m / (sd / np.sqrt(n))
        for a in (m, sd, t):
            a[n < MIN_N] = np.nan
        out.update({f"{pre}{g}_mean": m, f"{pre}{g}_sd": sd, f"{pre}{g}_n": n, f"{pre}{g}_t": t})
    va, vc = out[pre + "adhd_sd"] ** 2 / out[pre + "adhd_n"], out[pre + "control_sd"] ** 2 / out[pre + "control_n"]
    out[pre + "welch_t_adhd_minus_control"] = (out[pre + "adhd_mean"] - out[pre + "control_mean"]) / np.sqrt(va + vc)
    out[pre + "welch_df"] = (va + vc) ** 2 / (va ** 2 / (out[pre + "adhd_n"] - 1) + vc ** 2 / (out[pre + "control_n"] - 1))
    return out
out = stats(d["beta"].astype(float), "")          # raw FEAT cope units
out.update(stats(d["psc"].astype(float), "psc_"))  # percent signal change, where available
np.savez_compressed(os.path.join(DATA, "group_maps.npz"), **{k: v.astype(np.float32) if v.dtype.kind == "f" else v for k, v in out.items()},
                    contrast_task=d["contrast_task"], contrast_name=d["contrast_name"], contrast_cope=d["contrast_cope"],
                    contrast_is_main=d["contrast_is_main"], regions=d["regions"], network=at["network"], group=at["group"],
                    units=str(d["units"]), psc_units=str(d["psc_units"]), min_n=MIN_N)
net, grp = at["network"], at["group"]
cols = [("Vis", (net == "Vis") & (grp == "cortex")), ("SomMot", (net == "SomMot") & (grp == "cortex")),
        ("DorsAttn", (net == "DorsAttn") & (grp == "cortex")), ("SalVentAttn", (net == "SalVentAttn") & (grp == "cortex")),
        ("Limbic", (net == "Limbic") & (grp == "cortex")), ("Cont", (net == "Cont") & (grp == "cortex")),
        ("Default", (net == "Default") & (grp == "cortex")), ("subcortex", grp == "subcortex"), ("cerebellum", grp == "cerebellum")]
print("mean one-sample t by network (C = CONTROL, A = ADHD), main contrasts, raw cope units")
print(f"{'contrast':24s} grp   n " + " ".join(f"{c[0][:8]:>8s}" for c in cols))
for j in np.where(d["contrast_is_main"])[0]:
    for g in ("control", "adhd"):
        n = int(np.nanmax(out[f"{g}_n"][j]))
        print(f"{d['contrast_task'][j] + ' ' + d['contrast_name'][j]:24s} {g[0].upper()} {n:4d} "
              + " ".join(f"{np.nanmean(out[g + '_t'][j][m]):8.2f}" for _, m in cols))
print("same, percent signal change (where mean_func was available)")
for j in np.where(d["contrast_is_main"])[0]:
    for g in ("control", "adhd"):
        n = int(np.nanmax(out[f"psc_{g}_n"][j]))
        if n >= MIN_N:
            print(f"{d['contrast_task'][j] + ' ' + d['contrast_name'][j]:24s} {g[0].upper()} {n:4d} "
                  + " ".join(f"{np.nanmean(out['psc_' + g + '_t'][j][m]):8.2f}" for _, m in cols))
