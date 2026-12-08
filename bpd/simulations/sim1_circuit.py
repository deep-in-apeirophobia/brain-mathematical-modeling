"""Simulation 1: the fast circuit. Hub reallocation without an allocation rule, the VTA*(m, s) map that the
slow layer reads, and the steady activity of every region in each mood state."""

import numpy as np

import common
import model_b as mb
import style


def main():
    p = mb.BD
    ms = np.linspace(-0.6, 1.0, 81)
    r0 = mb.fixed_point(p, ms, 0.0)
    hr, hv, amy = r0[:, mb.IDX["HR"]], r0[:, mb.IDX["HV"]], r0[:, mb.IDX["Amy"]]
    i0, i6 = np.argmin(abs(ms)), np.argmin(abs(ms - 0.6))

    vta_s = {}
    for s in (0.0, 0.5, 1.0):
        vta_s[str(s)] = mb.fixed_point(p, ms, s)[:, mb.IDX["VTA"]].tolist()

    days = common.representative_days()
    rh = common.healthy_regions()
    states = {}
    for name, d in days.items():
        r = mb.regions(mb.fixed_point(p, d["m"], d["s"]))
        states[name] = {"m": d["m"], "s": d["s"], "day": d["day"],
                        "ratio": dict(zip(mb.REGIONS, (r / rh).tolist()))}
    bd_rest = mb.regions(mb.fixed_point(p, 0.0, 0.0))

    # the hub split: share of hub excitatory activity in the valuation pool
    share = hv / (hr + hv)
    data = {
        "m": ms.tolist(), "HR": hr.tolist(), "HV": hv.tolist(), "Amy": amy.tolist(), "vta": vta_s,
        "hr_drop": float(1 - hr[i6] / hr[i0]), "hv_rise": float(hv[i6] / hv[i0] - 1),
        "amy_rise": float(amy[i6] / amy[i0] - 1),
        "share0": float(share[i0]), "share6": float(share[i6]),
        "vta0_bd": float(vta_s["0.0"][i0]), "vta0_healthy": float(mb.fixed_point(mb.HEALTHY)[mb.IDX["VTA"]]),
        "vta_s1_at0": float(vta_s["1.0"][i0]),
        "states": states,
        "bd_rest_ratio": dict(zip(mb.REGIONS, (bd_rest / rh).tolist())),
    }
    style.save_results("sim1_circuit", data)
    figure(data)


def figure(d):
    plt = style.plt
    fig, ax = plt.subplots(1, 3, figsize=(7.2, 2.5), gridspec_kw={"width_ratios": [1, 1, 1.5]})
    m = np.array(d["m"])
    a = ax[0]
    a.plot(m, d["HR"], color=style.HEALTHY, label="HR (regulatory)")
    a.plot(m, d["HV"], color=style.BD, label="HV (valuation)")
    a.plot(m, d["Amy"], color=style.RED, ls="--", lw=1.1, label="Amygdala")
    a.set_xlabel("tonic reward drive $m$")
    a.set_ylabel("rate")
    a.legend(loc="upper left")
    style.panel_label(a, "a", "Hub pools")

    a = ax[1]
    for s, c in zip(("0.0", "0.5", "1.0"), (style.BD, style.MUTED, style.EXTRA)):
        a.plot(m, d["vta"][s], color=c, label=f"$s$ = {float(s):g}")
    a.axhline(d["vta0_healthy"], color=style.INK_2, lw=0.8, ls=":")
    a.text(1.0, d["vta0_healthy"] - 0.06, "healthy rest", fontsize=6.5, color=style.INK_2, ha="right")
    a.set_xlabel("tonic reward drive $m$")
    a.set_ylabel("VTA*")
    a.legend(loc="upper left")
    style.panel_label(a, "b", "VTA fixed point")

    a = ax[2]
    regs = ["VTA", "VS", "Hub", "Amy", "SG", "AI"]
    x = np.arange(len(regs))
    w = 0.26
    for j, name in enumerate(["euthymic", "manic", "depressed"]):
        vals = [d["states"][name]["ratio"][r] for r in regs]
        a.bar(x + (j - 1) * w, vals, w, color=style.STATE[name], label=name)
    a.axhline(1, color=style.INK_2, lw=0.8)
    a.set_yscale("log")
    a.set_ylim(0.1, 12)
    style.log_ticks(a)
    short = {"VTA": "VTA", "VS": "VS", "Hub": "vlPFC/\nOFC", "Amy": "Amy.", "SG": "sgACC", "AI": "Insula"}
    a.set_xticks(x, [short[r] for r in regs], fontsize=7)
    a.grid(axis="x", visible=False)
    a.set_ylabel("activity / healthy")
    a.legend(loc="upper left", ncol=3, fontsize=6.5, bbox_to_anchor=(0, 1.0))
    style.panel_label(a, "c", "Steady activity by state")
    fig.tight_layout()
    style.save(fig, "sim1_circuit")


if __name__ == "__main__":
    main()
