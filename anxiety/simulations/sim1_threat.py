"""Simulation 1: predictable (cue) and unpredictable (uncertain) threat, the healthy-to-anxiety path and rest."""

import numpy as np

import style
import wc_anx as m

N = 100
LAMBDAS = np.round(np.arange(0.0, 1.0001, 0.05), 2)
STATE_T = 40.0     # uncertain threat from 2 to 22 s; persistence is read at 36 to 40 s


def cue_run(p, seed):
    return m.simulate(p, m.cue(m.Protocol(16.0), 2.0), n=N, seed=seed, record_every=20)


def threat_run(ps, seed, n=N):
    return m.simulate(ps, m.uncertain(m.Protocol(STATE_T), 2.0), n=n, seed=seed, record_every=20)


def persistent(t, E, n_sets=1):
    """Share of trials, per parameter set, with BNST still active 14 to 18 s after the threat ended."""
    on = m.window(t, E, STATE_T - 4.0, STATE_T, "BNST") > m.UP
    return on.reshape(n_sets, -1).mean(axis=1)


def steady_after_threat(p):
    """Noise-free BNST activity 18 s after an uncertain threat."""
    _, E, _ = m.simulate(p, m.uncertain(m.Protocol(STATE_T), 2.0), n=1, noise=False, record_every=1000)
    return float(E[-1, 0, m.IDX["BNST"]])


def bisect(test, lo, hi, tol=1e-3):
    while hi - lo > tol:
        mid = (lo + hi) / 2
        lo, hi = (lo, mid) if test(mid) else (mid, hi)
    return hi


def main():
    H, A = m.healthy(), m.anxiety()
    out = {"settings": {"trials": N}}

    # ---- predictable threat: a 1 s cue to BLA
    cue = {}
    for name, p in (("healthy", H), ("anxiety", A)):
        t, E, _ = cue_run(p, 1)
        base = E[t < 2.0].mean(axis=(0, 1))
        peak = E[(t >= 2.0) & (t < 5.0)].max(axis=0).mean(axis=0) - base
        cue[name] = dict(t=t[::5].tolist(), mean={r: E[::5, :, m.IDX[r]].mean(axis=1).tolist() for r in m.REGIONS},
                         peak={r: float(peak[m.IDX[r]]) for r in m.REGIONS},
                         persist=float((m.window(t, E, 14.0, 16.0, "BNST") > m.UP).mean()))
    out["cue"] = cue

    # ---- unpredictable threat: 20 s input to insula and hippocampus (threat context)
    threat = {}
    for name, p in (("healthy", H), ("anxiety", A)):
        t, E, _ = threat_run(p, 2)
        on = m.window(t, E, STATE_T - 4.0, STATE_T, "BNST") > m.UP
        base = E[t < 2.0].mean(axis=(0, 1))
        during = E[(t >= 12.0) & (t < 22.0)].mean(axis=(0, 1)) - base
        d = dict(t=t[::5].tolist(), persist=float(on.mean()),
                 mean={r: E[::5, :, m.IDX[r]].mean(axis=1).tolist() for r in m.REGIONS},
                 during={r: float(during[m.IDX[r]]) for r in m.REGIONS})
        if on.any():
            d["state"] = {r: float(E[t >= STATE_T - 4.0][:, on, m.IDX[r]].mean()) for r in m.REGIONS}
            d["mean_on"] = {r: E[::5][:, on, m.IDX[r]].mean(axis=1).tolist() for r in ("BNST", "LC", "vmPFC")}
        if (~on).any():
            d["mean_off"] = {r: E[::5][:, ~on, m.IDX[r]].mean(axis=1).tolist() for r in ("BNST", "LC", "vmPFC")}
        threat[name] = d
    out["threat"] = threat
    # noise-free anxious state
    _, E, _ = m.simulate(A, m.uncertain(m.Protocol(STATE_T), 2.0), n=1, noise=False, record_every=1000)
    out["threat"]["anxiety"]["state_nf"] = {r: float(E[-1, 0, m.IDX[r]]) for r in m.REGIONS}

    # ---- the healthy-to-anxiety path
    nf = [steady_after_threat(m.anxiety(l)) for l in LAMBDAS]
    t, E, _ = threat_run([m.anxiety(l) for l in LAMBDAS], 3, n=60)
    noisy = persistent(t, E, len(LAMBDAS))
    lam_crit = bisect(lambda l: steady_after_threat(m.anxiety(l)) > m.UP, 0.3, 1.0)
    lam_half = float(LAMBDAS[np.argmax(noisy >= 0.5)]) if (noisy >= 0.5).any() else None
    out["path"] = dict(lambdas=LAMBDAS.tolist(), bnst_nf=nf, persist=noisy.tolist(), lambda_crit=lam_crit,
                       lambda_half=lam_half)

    # ---- rest: activity, and spontaneous entry into the anxious state within 2 minutes
    rest = {}
    T = 120.0
    for name, p in (("healthy", H), ("anxiety", A)):
        tr, Er, _ = m.simulate(p, m.Protocol(T), n=N, seed=5, record_every=50)
        quiet = m.window(tr, Er, T - 5.0, T, "BNST") <= m.UP
        x = Er[(tr > 5.0)][:, quiet]
        rest[name] = dict(mean={r: float(x[:, :, m.IDX[r]].mean()) for r in m.REGIONS},
                          entered=float(1 - quiet.mean()))
    rest["change_pct"] = {r: 100 * (rest["anxiety"]["mean"][r] / rest["healthy"]["mean"][r] - 1) for r in m.REGIONS}
    out["rest"] = rest

    # ---- noise dependence of persistence and of spontaneous entry
    scan = {}
    for f in (0.75, 1.0, 1.25):
        q = m.copy(A)
        q["sigma"] = q["sigma"] * f
        t, E, _ = threat_run(q, 6, n=N)
        tr, Er, _ = m.simulate(q, m.Protocol(T), n=N, seed=7, record_every=50)
        scan[str(f)] = dict(persist=float(persistent(t, E)[0]),
                            entered=float((m.window(tr, Er, T - 5.0, T, "BNST") > m.UP).mean()))
    out["noise_scan"] = scan
    style.save_results("sim1_threat", out)
    figure(out)


def figure(out):
    plt = style.plt
    fig, axes = plt.subplots(2, 2, figsize=(7.4, 5.6), layout="constrained")
    (a, b), (c, d) = axes
    for name, ls in (("healthy", "-"), ("anxiety", "-")):
        cu = out["cue"][name]
        col = style.STATE[name]
        a.plot(cu["t"], cu["mean"]["CeA"], color=col, lw=1.5, label=f"CeA, {name}")
        a.plot(cu["t"], cu["mean"]["BNST"], color=col, lw=1.5, ls=":", label=f"BNST, {name}")
    a.axvspan(2.0, 3.0, color=style.BAND, zorder=0)
    a.set(xlabel="Time (s)", ylabel="Activity", xlim=(0, 16))
    a.legend(loc="upper right")
    style.panel_label(a, "a", "Predictable threat (1 s cue)")

    for name in ("healthy", "anxiety"):
        th = out["threat"][name]
        col = style.STATE[name]
        b.plot(th["t"], th["mean"]["BNST"], color=col, lw=1.5, label=f"BNST, {name}")
        b.plot(th["t"], th["mean"]["AI"], color=col, lw=1.0, ls="--", label=f"AI, {name}")
    b.axvspan(2.0, 22.0, color=style.BAND, zorder=0)
    b.set(xlabel="Time (s)", ylabel="Activity", xlim=(0, 40))
    b.legend(loc="upper right")
    style.panel_label(b, "b", "Unpredictable threat (20 s)")

    pa = out["path"]
    c.plot(pa["lambdas"], pa["bnst_nf"], color=style.INK_2, marker="o", ms=3, label="BNST after threat, no noise")
    c2 = c.twinx()
    c2.plot(pa["lambdas"], np.array(pa["persist"]) * 100, color=style.ANX, marker="s", ms=3,
            label="Persistent trials, with noise")
    c2.set_ylabel("Persistent trials (%)", color=style.ANX)
    c2.set_ylim(-3, 103)
    c2.grid(visible=False)
    c2.spines["right"].set_visible(True)
    c.axvline(pa["lambda_crit"], color=style.MUTED, ls="--", lw=0.8)
    c.set(xlabel="Scale λ of the anxiety changes", ylabel="BNST activity")
    h1, l1 = c.get_legend_handles_labels()
    h2, l2 = c2.get_legend_handles_labels()
    c.legend(h1 + h2, l1 + l2, loc="upper left")
    style.panel_label(c, "c", "Healthy-to-anxiety path")

    ch = out["rest"]["change_pct"]
    vals = [ch[r] for r in m.REGIONS]
    d.bar(range(m.N), vals, color=[style.REGION[r] for r in m.REGIONS])
    d.axhline(0, color=style.INK_2, lw=0.6)
    d.set_xticks(range(m.N), m.REGIONS, rotation=45)
    d.set(ylabel="Change at rest (%)")
    style.panel_label(d, "d", "Resting activity, anxiety vs healthy")
    style.save(fig, "sim1_threat")


if __name__ == "__main__":
    main()
