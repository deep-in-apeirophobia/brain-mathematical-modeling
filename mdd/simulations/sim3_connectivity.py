"""Simulation 3: simulated BOLD functional connectivity at rest and inside the negative state."""

import numpy as np

import style
import wc_mdd as m

N = 12            # simulated scans per condition
SCAN = 300.0      # seconds of BOLD after a 20 s burn-in
PAIRS = [("ACC", "mPFC"), ("dlPFC", "ACC"), ("dlPFC", "mPFC"), ("HPC", "mPFC"), ("AMY", "ACC"), ("AI", "ACC"),
         ("VS", "mPFC")]


def scan(p, seed, with_event, n=N):
    """BOLD connectivity per simulated scan, and the share of each scan the ACC spends active."""
    proto = m.Protocol(20.0 + SCAN)
    if with_event:
        m.event(proto, 1.0)
    t, E, _ = m.simulate(p, proto, n=n, seed=seed)
    acc = E[t > 20.0][:, :, m.IDX["ACC"]]
    width = int(round(1.0 / (t[1] - t[0])))
    acc = np.apply_along_axis(lambda v: np.convolve(v, np.ones(width) / width, "valid"), 0, acc)   # 1 s mean
    return m.fc(m.bold(t, E)), (acc > m.UP).mean(axis=0)


def main():
    fc_h, up_h = scan(m.healthy(), 20, False)
    fc_r, up_r = scan(m.mdd(), 21, False, n=3 * N)
    fc_n, up_n = scan(m.mdd(), 22, True, n=2 * N)
    quiet, inside = up_r == 0, up_n == 1
    conditions = [("Healthy, rest", fc_h, style.HEALTHY), ("MDD, rest, quiet scans", fc_r[quiet], style.MDD),
                  ("MDD, rest, all scans", fc_r, style.AMBER), ("MDD, negative state", fc_n[inside], style.RED)]
    out, mats = {}, {}
    for name, fcs, _ in conditions:
        mean = m.fisher_mean(fcs)
        mats[name] = mean
        out[name] = {"scans": int(len(fcs)),
                     "pairs": {f"{a}-{b}": float(mean[m.IDX[a], m.IDX[b]]) for a, b in PAIRS},
                     "matrix": mean.tolist()}
    off = ~np.eye(m.N, dtype=bool)
    rest_diff = np.abs(mats["MDD, rest, quiet scans"] - mats["Healthy, rest"])[off]
    scan_sd = np.arctanh(np.clip(fc_h, -0.999, 0.999)).std(axis=0)[off].mean()
    state = mats["MDD, negative state"][off]
    out["summary"] = {"rest_diff_max": float(rest_diff.max()), "rest_diff_mean": float(rest_diff.mean()),
                      "scan_sd": float(scan_sd), "state_mean": float(state.mean()), "state_min": float(state.min()),
                      "healthy_entered": float((up_h > 0).mean()), "mdd_entered": float((up_r > 0).mean()),
                      "mdd_rest_active_time": float(up_r.mean()), "state_stayed": float(inside.mean()),
                      "rest_scans": int(len(up_r)), "state_scans": int(len(up_n)), "healthy_scans": N,
                      "seconds": SCAN}
    style.save_results("sim3_connectivity", out)

    fig, axes = style.plt.subplot_mosaic([["a", "b", "c"], ["d", "d", "d"]], figsize=(7.4, 5.2),
                                         layout="constrained", height_ratios=[1.25, 1])
    for key, name in zip("abc", ("Healthy, rest", "MDD, rest, quiet scans", "MDD, negative state")):
        ax = axes[key]
        shown = np.where(np.eye(m.N, dtype=bool), np.nan, mats[name])
        im = ax.imshow(shown, cmap=style.DIVERGING, vmin=-1, vmax=1)
        ax.set_xticks(range(m.N), m.REGIONS, rotation=90, fontsize=6.5)
        ax.set_yticks(range(m.N), m.REGIONS, fontsize=6.5)
        ax.grid(visible=False)
        ax.set_xlabel(name)
        style.panel_label(ax, key)
    fig.colorbar(im, ax=[axes[k] for k in "abc"], shrink=0.8, label="BOLD correlation")

    d = axes["d"]
    x = np.arange(len(PAIRS))
    for k, (name, _, colour) in enumerate(conditions):
        vals = [out[name]["pairs"][f"{a}-{b}"] for a, b in PAIRS]
        d.bar(x + (k - 1.5) * 0.2, vals, width=0.19, color=colour, label=name)
    d.axhline(0, color=style.MUTED, lw=0.8)
    d.set_xticks(x, [f"{a}–{b}" for a, b in PAIRS])
    d.set(ylabel="BOLD correlation", ylim=(-0.25, 1.25))
    d.grid(axis="x", visible=False)
    d.legend(loc="upper left", ncols=4, handlelength=1.2, columnspacing=1.0)
    style.panel_label(d, "d")
    style.save(fig, "sim3_connectivity")


if __name__ == "__main__":
    main()
