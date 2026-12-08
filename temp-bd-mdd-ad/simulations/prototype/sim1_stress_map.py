"""Simulation 1: stress dose x duration map with stress removal, ablations and the persistence mechanism.

A. Trait-mean subject, deterministic (hassles at their mean, R = 1, xi = 0): chronic stress of amplitude u_c for
   T days, then 3 years without chronic stress. Variants: full model, q frozen, p frozen, avoidance off, HPA-GR
   loop on, feedback-cut null (q driven by u only, extinction rate fixed: "long decay constant only"), and the
   synthesis's literal placement of q (on N's recurrence only).
B. The same map for sampled trait vectors (full model and null): fraction with threat still above threshold
   1 year after the stress ends.
C. Quasi-steady analysis of the threat loop at rest: dq/dt as a function of q with p, F, N, v at their
   quasi-steady values; number of stable states; trait multipliers needed for a second (anxious) stable state.

Usage: nix-shell --run "python prototype/sim1_stress_map.py"
"""

import json
import os
import sys
import time
from multiprocessing import Pool
from pathlib import Path

sys.dont_write_bytecode = True
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import numpy as np  # noqa: E402
import matplotlib  # noqa: E402

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

import model_u1 as u1  # noqa: E402

P = u1.load_params(os.environ.get("U1_PARAMS"))
TAG = os.environ.get("U1_TAG", "")
DOSES = [0.1, 0.2, 0.3, 0.5, 0.75, 1.0]
DURS = [7, 14, 30, 60, 90, 180, 365]
POST = 3 * 365
VARIANTS = {
    "full": {},
    "q frozen": dict(freeze_q=True),
    "p frozen": dict(freeze_p=True),
    "avoidance off": dict(avoid_off=True),
    "HPA-GR loop on": dict(hpa_gr=True),
    "feedback-cut null": dict(q_feedback_off=True),
    "q on recurrence only": dict(q_recurrence_only=True),
}
PRE = 30  # days of rest before the stress
SMOKE = bool(os.environ.get("U1_SMOKE"))
if SMOKE:
    DOSES, DURS = [0.3, 1.0], [30, 365]


def schedule(cells, B_per_cell):
    days = PRE + max(DURS) + POST
    u = np.full((len(cells) * B_per_cell, days), P["inputs"]["hassle_mu"])
    offs = []
    for i, (dose, dur) in enumerate(cells):
        sl = slice(i * B_per_cell, (i + 1) * B_per_cell)
        u[sl, PRE:PRE + dur] += dose
        offs += [PRE + dur] * B_per_cell
    return u, np.array(offs)


def run_map(args):
    name, opts_kw, trait_seed, B_per_cell = args
    opts = u1.opts_with(**opts_kw)
    cells = [(d, T) for d in DOSES for T in DURS]
    u, offs = schedule(cells, B_per_cell)
    B, days = u.shape
    if trait_seed is None:
        tr = u1.nominal_traits(P, B)
    else:
        rng = np.random.default_rng(trait_seed)
        tr1 = u1.sample_traits(P, B_per_cell, rng)
        tr = {k: np.tile(v, len(cells)) for k, v in tr1.items()}
    st, rf = u1.rest_state(P, tr, opts)
    out = u1.simulate(P, tr, u, np.ones((B, days)), np.zeros((B, days)), opts=opts, dt=0.2, state=st, refs=rf,
                      record=("N", "q", "p", "F", "v", "S", "m", "V", "Rgr"))
    rec = out["rec"]
    thr = P["readout"]["theta_N"]
    res = dict(name=name, cells=cells, B_per_cell=B_per_cell, offs=offs.tolist(), unconverged=out["n_unconverged"])
    N = rec["N"]
    idx = np.arange(B)
    res["N_end"] = N[idx, offs - 1].tolist()
    res["N_365"] = N[idx, offs + 365].tolist()
    res["N_730"] = N[idx, offs + 730].tolist()
    res["q_end"] = rec["q"][idx, offs - 1].tolist()
    res["q_365"] = rec["q"][idx, offs + 365].tolist()
    res["p_end"] = rec["p"][idx, offs - 1].tolist()
    ret = []
    ad = []
    mde = []
    for b in range(B):
        post = N[b, offs[b]:]
        below = np.flatnonzero(post < thr)
        ret.append(int(below[0]) if len(below) else -1)  # -1: not back within 3 years
        s, L = u1.runs(N[b] > thr)
        ad.append(bool(any(l_ >= P["readout"]["AD_days"] for l_ in L)))
        s, L = u1.runs(rec["S"][b] > P["readout"]["S_branch"])
        mde.append(bool(any(l_ >= P["readout"]["MDE_days"] and rec["V"][b, a:a + l_].mean() < P["readout"]["theta_V"]
                            for a, l_ in zip(s, L))))
    res["return_day"] = ret
    res["AD"] = ad
    res["MDE"] = mde
    if trait_seed is None:
        keep = [c for c in [(1.0, 90), (0.5, 180), (0.3, 365), (1.0, 365)] if c in cells]
        res["traces"] = {f"{d}_{T}": {k: rec[k][cells.index((d, T))].tolist() for k in ("N", "q", "p", "F", "v", "S", "Rgr")}
                         for d, T in keep}
    return res


# ------------------------------------------------------------------ quasi-steady analysis of the threat loop
def quasi_steady(tr, qgrid, u_rest, opts=None):
    """For each q: p, N, P, F, v at quasi-steady state (u = u_rest) and dq/dt. tr: dict of scalars."""
    opts = opts or u1.opts_with()
    G = len(qgrid)
    trG = {k: np.full(G, float(v)) for k, v in tr.items()}
    fast = u1.Fast(P, trG, opts)
    r = np.tile(u1.baseline_rates(P)[:, None], (1, G))
    p = trG["p0"].copy()
    zero = np.zeros(G)
    u = np.full(G, u_rest)
    Rgr = np.full(G, P["gr"]["R_ref"])
    for _ in range(400):
        r, v, Re, n, _ = fast.solve(r, qgrid, p, zero, zero, u, np.ones(G))
        grf = Rgr / P["gr"]["R_ref"] if opts["hpa_gr"] else 1.0
        Fc = u1.cortisol(P, u, n, p, r[1], trG["Hr"], grf)
        p_new = trG["p0"] / (1.0 + P["slow"]["chi_p"] * np.maximum(Fc - P["refs"]["F0"], 0.0))
        if opts["hpa_gr"]:
            g = P["gr"]
            Rgr = g["k_R0"] / (g["k_Rd"] + g["k_deg"] * u1.gr_hill(P, Fc))
        if np.max(np.abs(p_new - p)) < 1e-10:
            p = p_new
            break
        p = 0.5 * p + 0.5 * p_new
    r, v, Re, n, _ = fast.solve(r, qgrid, p, zero, zero, u, np.ones(G))
    sl = P["slow"]
    E_e = (1 - v) * P["avoid"]["E_safe"]
    dq = sl["alpha_q"] * (u + n) * (1 - qgrid) - (sl["beta_q"] * E_e * p * r[1] + sl["eps_q"]) * qgrid
    return dict(q=qgrid, dq=dq, N=r[0], p=p, F=Fc, v=v)


def stable_states(qs):
    dq = qs["dq"]
    sgn = np.sign(dq)
    out = []
    for i in range(len(dq) - 1):
        if sgn[i] > 0 and sgn[i + 1] <= 0:
            out.append(i + 1)
    if sgn[0] <= 0:
        out.insert(0, 0)
    return [(float(qs["q"][i]), float(qs["N"][i])) for i in out]


def first_bistable(base, key, qgrid, u_rest, lo=1.0, hi=64.0, inverse=False):
    """Smallest multiplier (coarse log scan, then bisection) giving more than one stable rest state."""
    def bi(mult):
        tr = dict(base)
        tr[key] = tr[key] / mult if inverse else tr[key] * mult
        return len(stable_states(quasi_steady(tr, qgrid, u_rest))) > 1
    grid = np.geomspace(lo, hi, 25)
    prev = None
    for mval in grid:
        if bi(mval):
            if prev is None:
                return float(mval)
            a, b = prev, mval
            for _ in range(12):
                c = np.sqrt(a * b)
                a, b = (a, c) if bi(c) else (c, b)
            return float(b)
        prev = mval
    return None


def bistability_maps():
    qgrid = np.linspace(0, 1, 201)
    base = {k: float(P["traits"][k]) for k in u1.TRAITS}
    u_rest = P["inputs"]["hassle_mu"]
    mults = np.round(np.geomspace(0.5, 8, 5 if SMOKE else 17), 4)
    res = {}
    pairs = [("eta", "iota"), ("eta", "kv"), ("eta", "p0"), ("eta", "Hr")]
    for a, b in pairs:
        grid = np.zeros((len(mults), len(mults)), int)
        anx = np.zeros_like(grid, dtype=float)
        for i, ma in enumerate(mults):
            for j, mb_ in enumerate(mults):
                tr = dict(base)
                tr[a] *= ma
                tr[b] = tr[b] * mb_ if b != "p0" else tr[b] / mb_
                ss = stable_states(quasi_steady(tr, qgrid, u_rest))
                grid[i, j] = len(ss)
                anx[i, j] = max(N for _, N in ss)
        res[f"{a}_x_{b}"] = dict(mults=mults.tolist(), n_stable=grid.tolist(), max_stable_N=anx.tolist())
    one = {k: first_bistable(base, k, qgrid, u_rest) for k in ("eta", "iota", "kv", "Hr")}
    m = first_bistable(base, "p0", qgrid, u_rest, inverse=True)
    one["p0 (fraction of nominal)"] = (1 / m) if m else None
    res["single_trait_multiplier_for_bistability"] = one
    # nullclines for plotting
    res["nullcline_trait_mean"] = {k: v.tolist() for k, v in quasi_steady(base, qgrid, u_rest).items()}
    res["nullcline_trait_mean_GR"] = {k: v.tolist() for k, v in
                                      quasi_steady(base, qgrid, u_rest, u1.opts_with(hpa_gr=True)).items()}
    res["stable_states_trait_mean"] = stable_states(quasi_steady(base, qgrid, u_rest))
    res["stable_states_trait_mean_GR"] = stable_states(quasi_steady(base, qgrid, u_rest, u1.opts_with(hpa_gr=True)))
    # loop gain at the healthy state: d(growth)/dq over decay rate, at q = rest
    qs = quasi_steady(base, qgrid, u_rest)
    sl = P["slow"]
    dn_dq = np.gradient((qs["N"] - P["refs"]["N0"]) / (P["refs"]["Nstd"] - P["refs"]["N0"]), qgrid)
    res["dn_dq_at_q0"] = float(dn_dq[0])
    res["loop_ratio_at_q0"] = float(sl["alpha_q"] * dn_dq[0] / (sl["beta_q"] * 0.95 * 1.0 * P["fast"]["P_star"] + sl["eps_q"]))
    return res


def main():
    t0 = time.time()
    jobs = [(name, kw, None, 1) for name, kw in VARIANTS.items()]
    nb = 5 if SMOKE else 150
    jobs += [("full (sampled traits)", {}, 11, nb), ("feedback-cut null (sampled traits)", dict(q_feedback_off=True), 11, nb)]
    with Pool(len(jobs)) as pool:
        async_maps = pool.map_async(run_map, jobs)
        bis = bistability_maps()
        maps = async_maps.get()
    out = dict(maps={m["name"]: m for m in maps}, bistability=bis, runtime_s=time.time() - t0)
    (HERE / "results" / f"sim1{TAG}.json").write_text(json.dumps(out))
    summarise(out)
    try:
        figure(out)
    except Exception as e:  # keep the results even if plotting fails
        print("FIGURE FAILED", repr(e))


def cell_table(m, key, agg=np.mean):
    v = np.array(m[key], float)
    B = m["B_per_cell"]
    v = v.reshape(len(m["cells"]), B)
    return agg(v, axis=1).reshape(len(DOSES), len(DURS))


def summarise(out):
    thr = P["readout"]["theta_N"]
    S = {}
    for name, m in out["maps"].items():
        n365 = np.array(m["N_365"]).reshape(len(m["cells"]), m["B_per_cell"])
        frac = (n365 > thr).mean(1).reshape(len(DOSES), len(DURS))
        rd = np.array(m["return_day"], float).reshape(len(m["cells"]), m["B_per_cell"])
        rd_med = np.median(np.where(rd < 0, np.inf, rd), 1).reshape(len(DOSES), len(DURS))
        ad = np.array(m["AD"]).reshape(len(m["cells"]), m["B_per_cell"]).mean(1).reshape(len(DOSES), len(DURS))
        mde = np.array(m["MDE"]).reshape(len(m["cells"]), m["B_per_cell"]).mean(1).reshape(len(DOSES), len(DURS))
        S[name] = dict(frac_above_thr_365d_after=frac.tolist(), median_return_day=rd_med.tolist(),
                       AD_readout=ad.tolist(), MDE_readout=mde.tolist(),
                       q_end=cell_table(m, "q_end").tolist(), q_365=cell_table(m, "q_365").tolist(),
                       N_end=cell_table(m, "N_end").tolist(), N_365=cell_table(m, "N_365").tolist(),
                       unconverged=m["unconverged"])
    S["doses"], S["durations"] = DOSES, DURS
    S["theta_N"] = thr
    b = out["bistability"]
    S["bistability"] = {k: b[k] for k in ("single_trait_multiplier_for_bistability", "stable_states_trait_mean",
                                          "stable_states_trait_mean_GR", "dn_dq_at_q0", "loop_ratio_at_q0")}
    S["bistability"]["fraction_bistable_cells"] = {k: float((np.array(v["n_stable"]) > 1).mean())
                                                   for k, v in b.items() if k.count("_x_")}
    (HERE / "results" / f"sim1{TAG}_summary.json").write_text(json.dumps(S, indent=1))
    print(json.dumps(S, indent=1)[:6000])


def figure(out):
    plt.rcParams.update({"font.size": 10})
    thr = P["readout"]["theta_N"]
    maps = out["maps"]
    fig, ax = plt.subplots(2, 3, figsize=(16, 9.5))
    # (a), (b) readouts in the sampled-trait population (they occur during the stress)
    m = maps["full (sampled traits)"]
    for k, (key, lab) in enumerate([("AD", "anxiety-disorder readout (N > theta_N for >= 180 d)"),
                                    ("MDE", "depressive-episode readout (S high >= 14 d, low V)")]):
        a = ax[0, k]
        v = np.array(m[key], float).reshape(len(m["cells"]), m["B_per_cell"]).mean(1).reshape(len(DOSES), len(DURS)) * 100
        im = a.imshow(v, origin="lower", aspect="auto", cmap="viridis", vmin=0, vmax=100)
        a.set_xticks(range(len(DURS)), DURS)
        a.set_yticks(range(len(DOSES)), DOSES)
        a.set_xlabel("chronic stress duration (days)")
        a.set_ylabel("stress amplitude u_c (standard-stressor units)")
        a.set_title(f"({'ab'[k]}) % of {m['B_per_cell']} sampled subjects with\n{lab}")
        for i in range(len(DOSES)):
            for j in range(len(DURS)):
                a.text(j, i, f"{v[i, j]:.0f}", ha="center", va="center", fontsize=7, color="w" if v[i, j] < 60 else "k")
        fig.colorbar(im, ax=a, label="% of subjects")
    # (c) threat output, longest strongest stress
    a = ax[0, 2]
    key = "1.0_365" if "1.0_365" in maps["full"]["traces"] else list(maps["full"]["traces"])[-1]
    dur = int(key.split("_")[1])
    t = np.arange(len(maps["full"]["traces"][key]["N"])) - PRE
    for name, c in zip(VARIANTS, ["k", "C0", "C1", "C2", "C3", "C4", "C5"]):
        a.plot(t, maps[name]["traces"][key]["N"], color=c, lw=1.3, label=name)
    a.axhline(thr, color="grey", ls=":", lw=1, label="threshold theta_N")
    a.axvspan(0, dur, color="0.9")
    a.set_xlim(-PRE, dur + 400)
    a.set_xlabel(f"day (stress u_c = {key.split('_')[0]} on days 0-{dur}, shaded)")
    a.set_ylabel("daily threat output N (rate)")
    a.set_title("(c) threat output during and after stress (trait mean)")
    a.legend(fontsize=7, loc="center right")
    # (d) decay of sensitisation after the stress ends
    a = ax[1, 0]
    off = PRE + dur
    for name, c in zip(VARIANTS, ["k", "C0", "C1", "C2", "C3", "C4", "C5"]):
        if name == "q frozen":
            continue
        q = np.array(maps[name]["traces"][key]["q"])
        q0, qe = q[PRE - 1], q[off - 1]
        x = (q[off - 1:] - q0) / (qe - q0)
        half = int(np.argmax(x <= 0.5))
        a.plot(np.arange(len(x)), x, color=c, lw=1.3, label=f"{name} (half-life {half} d)")
    a.set_xlim(0, 365)
    a.set_xlabel("days after the stress ends")
    a.set_ylabel("excess sensitisation (q - q_rest) / (q_end - q_rest)")
    a.set_title("(d) decay of threat sensitisation q after the stress")
    a.legend(fontsize=7)
    # (e) q nullcline
    a = ax[1, 1]
    b = out["bistability"]
    for k2, lab, c in [("nullcline_trait_mean", "default HPA", "k"), ("nullcline_trait_mean_GR", "HPA-GR loop on", "C3")]:
        nc = b[k2]
        a.plot(nc["q"], np.array(nc["dq"]) * 1000, color=c, label=lab)
    a.axhline(0, color="grey", lw=0.8)
    a.set_xlabel("threat sensitisation q")
    a.set_ylabel("dq/dt at quasi-steady p, F, N, v (10^-3 per day)")
    a.set_title("(e) threat-loop nullcline at rest (trait mean):\none zero crossing = one stable state")
    a.legend(fontsize=8)
    # (f) bistability map
    a = ax[1, 2]
    bm = b["eta_x_p0"]
    mm = np.array(bm["mults"])
    ns = np.array(bm["n_stable"])
    a.imshow(ns.T, origin="lower", aspect="auto", cmap="Greys", vmin=1, vmax=2,
             extent=[np.log2(mm[0]), np.log2(mm[-1]), np.log2(mm[0]), np.log2(mm[-1])])
    a.set_xlabel("log2 multiplier of sensitisation gain eta")
    a.set_ylabel("log2 divisor of regulatory reserve p0")
    a.set_title("(f) rest states: white one (healthy), black two\n(healthy + anxious). + nominal, box = +-2 SD")
    a.plot(0, 0, "r+", ms=12, mew=2)
    sd2 = np.log2(np.exp(2 * P["trait_sdlog"]))
    a.add_patch(plt.Rectangle((-sd2, -sd2), 2 * sd2, 2 * sd2, fill=False, ec="r", lw=1))
    fig.suptitle(f"Simulation 1 (Model {P.get('version', 'U1')}): chronic stress dose x duration, stress removal and ablations",
                 fontsize=12)
    fig.tight_layout()
    fig.savefig(HERE / "figures" / f"sim1_stress_map{TAG}.png", dpi=130)


def replot():
    out = json.loads((HERE / "results" / f"sim1{TAG}.json").read_text())
    figure(out)


if __name__ == "__main__":
    replot() if "--replot" in sys.argv else main()
