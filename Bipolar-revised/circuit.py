"""Revised fast circuit for bipolar symptoms: two slow drives in, two co-occurring symptom levels out.

    from circuit import readout
    symptoms = readout(drives)      # (..., 2) -> (..., 2), columns (D, M), everything in [0, 1]

The circuit is Model B's ten-population rate network, imported unchanged from bpd/simulations/model_b.py with its
published BD parameters. Two things differ from Model B:

1. The slow variables are independent inputs. d in [0, 1] is Model B's s (current 0.8 d into sgACC) and
   a in [0, 1] is Model B's m (current a into VTA). Nothing here makes one suppress the other.
2. The three inhibitory outputs of sgACC (onto VTA, VS and the hub interneurons) are multiplied by BRAKE = 0.15.
   At full strength they silence the reward loop whenever d is high, whatever a is.

D is sgACC activity and M the mean of VTA, VS and hub-valuation activity, each measured above rest and scaled to
[0, 1]. `readout` interpolates the tabulated fixed point of the circuit. CIRCUIT.md documents calibration, checks
and limits. Run this file to regenerate results/circuit.json.
"""

import importlib.util
import json
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from dataclasses import replace
from functools import cache
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ORIGINAL = HERE.parent / "bpd" / "simulations"


def _load_original():
    """Import model_b.py by path, without writing bytecode into the original directory."""
    spec = importlib.util.spec_from_file_location("bipolar_original_model_b", ORIGINAL / "model_b.py")
    mod = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = mod
    old, sys.dont_write_bytecode = sys.dont_write_bytecode, True
    try:
        spec.loader.exec_module(mod)
    finally:
        sys.dont_write_bytecode = old
    return mod


mb = _load_original()
IDX = mb.IDX
BRAKES = ("w_SD", "w_SV", "w_SI")          # sgACC -> VTA, VS, hub interneurons
REWARD = [IDX["VTA"], IDX["VS"], IDX["HV"]]  # populations averaged in M
BRAKE = 0.15
GRID_N = 201
CORNERS = {"rest": (0.0, 0.0), "depression": (1.0, 0.0), "activation": (0.0, 1.0), "mixed": (1.0, 1.0)}


def params(brake=BRAKE, base=mb.BD):
    """Model B parameters with the three sgACC brakes scaled by `brake` (1 = the original circuit)."""
    return replace(base, **{k: getattr(base, k) * brake for k in BRAKES})


def equilibrium(drives, p=None, r0=None, tol=1e-10):
    """Fixed-point rates (..., 10) of the circuit at drives (..., 2) = (d, a). Solved directly, so slow."""
    x = np.asarray(drives, float)
    return mb.fixed_point(params() if p is None else p, m=x[..., 1], s=x[..., 0], r0=r0, tol=tol)


class Readout:
    """Symptom scale and interpolation table for one parameter set."""

    def __init__(self, p=None, n=GRID_N):
        self.p, self.n = params() if p is None else p, n
        g = np.linspace(0.0, 1.0, n)
        self.grid = np.stack(np.meshgrid(g, g, indexing="ij"), -1)
        self.rates = equilibrium(self.grid, self.p)
        rest, act = self.rates[0, 0], self.rates[0, -1]
        self.sg0, self.sg_span = rest[IDX["SG"]], np.max(self.rates[..., IDX["SG"]]) - rest[IDX["SG"]]
        self.rew0, self.rew_span = rest[REWARD], (act - rest)[REWARD]
        self.m_max = 1.0
        self.m_max = float(self.signed(self.rates)[..., 1].max())
        self.table = self.signed(self.rates)
        self._flat = self.table.reshape(-1, 2)

    def signed(self, rates):
        """(D, M) before the floor at rest: negative values mean activity below rest."""
        d = (rates[..., IDX["SG"]] - self.sg0) / self.sg_span
        m = np.mean((rates[..., REWARD] - self.rew0) / self.rew_span, -1) / self.m_max
        return np.stack([d, m], -1)

    def symptoms(self, rates):
        return np.clip(self.signed(rates), 0.0, 1.0)

    def __call__(self, drives):
        x = np.asarray(drives, float)
        if x.ndim == 0 or x.shape[-1] != 2:
            raise ValueError(f"drives must have shape (..., 2), got {x.shape}")
        if not np.isfinite(x).all():
            raise ValueError("drives must be finite")
        f = np.clip(x, 0.0, 1.0) * (self.n - 1)
        i = np.minimum(f.astype(np.intp), self.n - 2)
        f -= i
        u, v = f[..., :1], f[..., 1:]
        k = i[..., 0] * self.n + i[..., 1]
        z = self._flat
        lo = z.take(k, 0) * (1 - v) + z.take(k + 1, 0) * v
        hi = z.take(k + self.n, 0) * (1 - v) + z.take(k + self.n + 1, 0) * v
        return np.clip(lo * (1 - u) + hi * u, 0.0, 1.0)


@cache
def default_readout():
    return Readout()


def readout(drives):
    """Symptoms (..., 2) = (D, M) in [0, 1] for slow drives (..., 2) = (depression, activation) in [0, 1].

    Drives outside [0, 1] are clipped; non-finite drives raise ValueError. The first call solves the circuit on
    the grid (a second or two); later calls only interpolate.
    """
    return default_readout()(drives)


# ------------------------------------------------------------------ fast dynamics
def jacobian(rates, p, drives, eps=1e-6):
    """Jacobian (..., 10, 10) of -r + F(I(r)), i.e. of the dynamics in units of tau_r."""
    x = np.asarray(drives, float)
    f = lambda r: mb.F(mb.inputs(r, p, x[..., 1], x[..., 0])) - r  # noqa: E731
    return np.stack([(f(rates + eps * e) - f(rates - eps * e)) / (2 * eps) for e in np.eye(mb.N)], -1)


def simulate(drives, seconds, sigma=0.0, p=None, r0=None, seed=0, dt=0.002, record_dt=0.01):
    """Fast rate dynamics (T, B, 10) at constant drives (B, 2), with Model B's integrator."""
    x = np.atleast_2d(np.asarray(drives, float))
    return mb.run_fast(params() if p is None else p, x[:, 1], x[:, 0], seconds, sigma=sigma, dt=dt, seed=seed,
                       r0=r0, record_dt=record_dt)


# ------------------------------------------------------------------ analysis (python circuit.py)
def square(n):
    g = np.linspace(0, 1, n)
    return np.stack(np.meshgrid(g, g, indexing="ij"), -1)


def corner_symptoms(p):
    """Signed (D, M) at the four corners, scaled to this parameter set's own rest, d and a corners."""
    r = equilibrium(square(2), p, tol=1e-8)
    x = r[..., [IDX["SG"]] + REWARD]
    d = (x[..., 0] - x[0, 0, 0]) / (x[1, :, 0].max() - x[0, 0, 0])
    m = ((x[..., 1:] - x[0, 0, 1:]) / (x[0, 1, 1:] - x[0, 0, 1:])).mean(-1)
    return d, m


def perturbed(base, rng, sd=0.1):
    names = [f for f in base.__dataclass_fields__ if f.startswith("w_") and f not in ("w_s", "w_ms")]
    return replace(base, **{f: getattr(base, f) * np.exp(rng.normal(0, sd)) for f in names})


def _max_diff(a, b):
    return float(np.max(np.abs(np.asarray(a, float) - np.asarray(b, float))))


def reproduce_circuit():
    """Model B's saved simulation 1 (fast circuit) against a fresh run."""
    saved = json.loads((ORIGINAL / "results" / "sim1_circuit.json").read_text())
    ms = np.array(saved["m"])
    r = mb.fixed_point(mb.BD, ms, 0.0)
    diff = {k: _max_diff(r[:, IDX[k]], saved[k]) for k in ("HR", "HV", "Amy")}
    for s, v in saved["vta"].items():
        diff[f"VTA_s{s}"] = _max_diff(mb.fixed_point(mb.BD, ms, float(s))[:, IDX["VTA"]], v)
    healthy = mb.regions(mb.fixed_point(mb.HEALTHY))
    for name, st in saved["states"].items():
        ratio = mb.regions(mb.fixed_point(mb.BD, st["m"], st["s"])) / healthy
        diff[f"state_{name}"] = _max_diff(ratio, [st["ratio"][q] for q in mb.REGIONS])
    return {"max_abs_difference": diff,
            "values": {k: saved[k] for k in ("hr_drop", "hv_rise", "amy_rise", "vta0_bd", "vta0_healthy")},
            "state_activity_over_healthy": {k: v["ratio"] for k, v in saved["states"].items()}}


def reproduce_stability():
    """Model B's linear stability limit of the euthymic point in the reward-loop gain g."""
    from scipy.optimize import fsolve
    saved = json.loads((ORIGINAL / "results" / "sim2_course.json").read_text())
    land, gs, lead, imag = mb.Landscape(mb.BD), np.round(np.arange(1.40, 1.53, 0.02), 3), [], []
    for g in gs:
        p = mb.with_params(mb.BD, g=float(g))
        f = lambda x: mb.slow_rhs(x, p, land)  # noqa: E731
        x = fsolve(f, [0.0, 0.0, 0.02], xtol=1e-12)
        ev = np.linalg.eigvals(np.stack([(f(x + e) - f(x - e)) / 2e-6 for e in 1e-6 * np.eye(3)], 1))
        k = np.argmax(ev.real)
        lead.append(ev.real[k])
        imag.append(abs(ev.imag[k]))
    i = int(np.flatnonzero(np.array(lead) > 0)[0])
    g_crit = gs[i - 1] + (gs[i] - gs[i - 1]) * -lead[i - 1] / (lead[i] - lead[i - 1])
    return {"g_crit": float(g_crit), "g_crit_saved": saved["g_crit"], "period_days": float(2 * np.pi / imag[i]),
            "period_days_saved": saved["period_at_crit"]}


def autonomous_courses(args):
    """Model B's autonomous slow layer on a given circuit: two-year courses for some seeds."""
    brake, seeds = args
    p = params(brake)
    land, rows = mb.Landscape(p), []
    for seed in seeds:
        c = mb.simulate_course(p, seed=seed, land=land)
        rows.append({**mb.course_stats(c), "joint_m>.35_s>.5": float(np.mean((c["m"] > 0.35) & (c["s"] > 0.5))),
                     "max_s_when_m>.35": float(c["s"][c["m"] > 0.35].max()),
                     "m_max": float(c["m"].max()), "corr_m_s": float(np.corrcoef(c["m"], c["s"])[0, 1])})
    return brake, rows


def equilibrium_checks():
    """Uniqueness and local stability over the whole drive square."""
    p, g, rng = params(), square(21), np.random.default_rng(1)
    ref = equilibrium(g, p)
    starts = [np.zeros(ref.shape), np.ones(ref.shape)] + [rng.uniform(size=ref.shape) for _ in range(30)]
    spread = max(_max_diff(equilibrium(g, p, r0=s), ref) for s in starts)
    fine = square(101)
    J = jacobian(equilibrium(fine, p), p, fine)
    lead = np.linalg.eigvals(J).real.max(-1)
    # different membrane times move eigenvalues but not the fixed point
    coarse = J[::20, ::20].reshape(-1, mb.N, mb.N)
    rate = np.exp(rng.uniform(np.log(0.2), np.log(5), (1000, 1, mb.N, 1)))
    het = np.linalg.eigvals(rate * coarse[None]).real.max(-1)
    return {"starts_per_point": len(starts), "grid": 21, "max_spread_between_starts": spread,
            "stability_grid": 101, "leading_eigenvalue_per_tau": [float(lead.min()), float(lead.max())],
            "slowest_time_constant_ms": float(1000 * mb.TAU_R / -lead.max()),
            "heterogeneous_tau": {"draws": 1000, "factor_range": [0.2, 5], "unstable": int((het >= 0).sum()),
                                  "cases": int(het.size)}}


def dynamics_checks():
    """Settling after a drive step, and noisy finite windows against the equilibrium readout."""
    ro, steps = default_readout(), {}
    for a, b in (("rest", "depression"), ("rest", "activation"), ("rest", "mixed"), ("depression", "mixed"),
                 ("activation", "mixed"), ("mixed", "rest")):
        r = simulate([CORNERS[b]], 2.0, r0=equilibrium([CORNERS[a]]), dt=0.0005, record_dt=0.001)
        y, end = ro.signed(r[:, 0]), ro.signed(equilibrium(CORNERS[b]))
        start = ro.signed(equilibrium(CORNERS[a]))
        out = {"end_error": _max_diff(y[-1], end)}
        for j, k in enumerate("DM"):
            span = end[j] - start[j]
            if abs(span) > 0.05:
                late = np.flatnonzero(np.abs(y[:, j] - end[j]) > 0.05 * abs(span))
                out[f"{k}_settle95_ms"] = float(late[-1] + 2) if len(late) else 1.0
                out[f"{k}_overshoot"] = float(max(0.0, np.max((y[:, j] - end[j]) / span)))
        steps[f"{a}->{b}"] = out
    x = np.repeat(square(5).reshape(-1, 2), 12, 0)
    r = simulate(x, 30.0, sigma=0.05, seed=3, record_dt=0.02)
    eq = ro.signed(equilibrium(x[::12]))
    win = {}
    for sec in (1, 5, 30):
        # the window mean of the rates is what a slow observer of the circuit would see
        y = ro.signed(r[: int(sec / 0.02)].mean(0)).reshape(25, 12, 2)
        win[f"{sec}s"] = {"max_abs_bias_DM": np.abs(y.mean(1) - eq).max(0).tolist(),
                          "mean_sd_DM": y.std(1, ddof=1).mean(0).tolist()}
    return {"steps": steps, "noise_sigma": 0.05, "replicates": 12, "windows": win}


def task_probes():
    """Steady response of selected populations to Model B's faces and reward inputs at each corner."""
    probes = {"faces": {"Amy": 0.3, "AI": 0.2}, "reward": {"VS": 0.3, "AI": 0.2}}
    out = {}
    for name, p in (("original", params(1.0)), ("revised", params())):
        for c, x in CORNERS.items():
            base = equilibrium(x, p)
            for task, inp in probes.items():
                ext = np.zeros(mb.N)
                for k, v in inp.items():
                    ext[IDX[k]] = v
                diff = mb.fixed_point(p, x[1], x[0], ext=ext) - base
                out.setdefault(name, {}).setdefault(c, {})[task] = {k: float(diff[IDX[k]])
                                                                    for k in ("Amy", "HR", "HV", "VS", "VTA")}
    return out


def perturbed_mix(args):
    """M at (1, 1) for some draws of 10 % log-normal weight perturbations (same draws at every brake level)."""
    brake, draws = args
    return [float(corner_symptoms(params(brake, perturbed(mb.BD, np.random.default_rng([0, i]))))[1][1, 1])
            for i in draws]


def brake_level(brake, mixed):
    """Nominal corners of one brake level, with the spread of M at (1, 1) over the perturbed circuits."""
    d, m = corner_symptoms(params(brake))
    r = equilibrium(square(2), params(brake))
    return {"brake": brake, "D_mixed": float(d[1, 1]), "M_mixed": float(m[1, 1]), "M_depression": float(m[1, 0]),
            "M_mixed_perturbed_p5_p50_p95": np.percentile(mixed, [5, 50, 95]).tolist(),
            "depression_over_rest": {k: float(r[1, 0, IDX[k]] / r[0, 0, IDX[k]]) for k in ("VTA", "VS", "HV")}}


def ablations():
    bd, k = mb.BD, lambda *cut: {f: getattr(mb.BD, f) * (BRAKE if f in cut else 1) for f in BRAKES}
    cases = {"original circuit": bd, "revised (all three brakes x0.15)": params()}
    for f in BRAKES:
        cases[f"only {f} x0.15"] = replace(bd, **k(f))
        cases[f"all but {f} x0.15"] = replace(bd, **k(*[g for g in BRAKES if g != f]))
    cases["revised, no dopamine gain (kappa=0)"] = replace(params(), kappa=0.0)
    cases["revised, no VS->hub loop (w_VH=0)"] = replace(params(), w_VH=0.0)
    cases["revised, no hub inhibition (w_inh=0)"] = replace(params(), w_inh=0.0)
    cases["revised, healthy parameters"] = params(base=mb.HEALTHY)
    ro, out = default_readout(), {}
    for name, p in cases.items():
        # own rest, but the revised circuit's activity ranges: some cuts leave no range of their own
        r = equilibrium(square(2), p)
        d = (r[..., IDX["SG"]] - r[0, 0, IDX["SG"]]) / ro.sg_span
        m = ((r - r[0, 0])[..., REWARD] / ro.rew_span).mean(-1)
        out[name] = {"D_mixed": float(d[1, 1]), "M_mixed": float(m[1, 1]), "M_activation": float(m[0, 1]),
                     "M_depression": float(m[1, 0]), "D_activation": float(d[0, 1]),
                     "rates_mixed": {q: float(r[1, 1, IDX[q]]) for q in ("SG", "VTA", "VS", "HV")}}
    return out


def behaviour():
    """Shape of the readout, interpolation error and speed."""
    ro, g = default_readout(), np.linspace(0, 1, 11)
    y, s = readout(square(11)), ro.table
    x = np.random.default_rng(5).uniform(size=(4000, 2))
    err = np.abs(readout(x) - ro.symptoms(equilibrium(x)))
    big = np.random.default_rng(6).uniform(size=(2_000_000, 2))
    t = time.perf_counter()
    for i in range(0, len(big), 10000):
        readout(big[i:i + 10000])
    dt = time.perf_counter() - t
    on = [float(np.interp(0.0, s[i, :, 1], np.linspace(0, 1, ro.n))) for i in (0, ro.n // 2, ro.n - 1)]
    # how far the map is from two separate one-drive curves
    sep = np.stack(np.broadcast_arrays(ro.symptoms(ro.rates)[:, :1, 0], ro.symptoms(ro.rates)[:1, :, 1]), -1)
    cross = ro.symptoms(ro.rates) - sep
    lim = mb.fixed_point(mb.BD, [0, 0, 1, 1], [0, 1, 0, 1])
    mood = (lim[:, IDX["VTA"]] - mb.healthy_ref()[0]) / 0.3 - (lim[:, IDX["SG"]] - mb.healthy_ref()[1]) / 0.6
    return {"grid": g.tolist(), "D": y[..., 0].tolist(), "M": y[..., 1].tolist(),
            "corners": {c: {"D": float(readout(x)[0]), "M": float(readout(x)[1]),
                            "M_signed": float(ro.signed(equilibrium(x))[1]),
                            "rates": dict(zip(mb.POPS, equilibrium(x).tolist()))} for c, x in CORNERS.items()},
            "activation_drive_where_M_leaves_0": dict(zip(("d=0", "d=0.5", "d=1"), on)),
            "share_of_square_with_M_0": float(np.mean(s[..., 1] <= 0)),
            "monotone": {"D_in_d": bool((np.diff(s[..., 0], axis=0) > 0).all()),
                         "M_in_a": bool((np.diff(s[..., 1], axis=1) > 0).all()),
                         "D_in_a": bool((np.diff(s[..., 0], axis=1) >= 0).all()),
                         "M_in_d_decreasing": bool((np.diff(s[..., 1], axis=0) <= 0).all())},
            "max_cross_effect": {"activation_on_D": float(np.abs(cross[..., 0]).max()),
                                 "depression_on_M": float(np.abs(cross[..., 1]).max())},
            "interpolation_error": {"max": err.max(0).tolist(), "mean": err.mean(0).tolist()},
            "readouts_per_second_batches_of_10000": len(big) / dt,
            "original_scalar_mood_at_corners": dict(zip(("rest", "depression", "activation", "mixed"),
                                                        mood.tolist()))}


def main():
    levels = [i / 20 for i in range(20, -1, -1)]
    chunks = [(b, list(range(i, i + 2))) for b in (1.0, BRAKE) for i in range(0, 16, 2)]
    draws = [(b, list(range(i, i + 50))) for b in levels for i in range(0, 300, 50)]
    with ProcessPoolExecutor(max_workers=max(1, min(4, (os.cpu_count() or 1) - 4))) as ex:
        jobs = {f.__name__: ex.submit(f) for f in (reproduce_circuit, reproduce_stability, equilibrium_checks,
                                                   dynamics_checks, task_probes, ablations)}
        courses = ex.map(autonomous_courses, chunks)
        mixes = ex.map(perturbed_mix, draws)
        rows = {1.0: [], BRAKE: []}
        for b, r in courses:
            rows[b] += r
        mix = {b: [] for b in levels}
        for (b, _), q in zip(draws, mixes):
            mix[b] += q
        rob = [brake_level(b, q) for b, q in mix.items()]
        res = {k: f.result() for k, f in jobs.items()}
    summary = {b: {k: float((np.max if k.startswith("max") or k == "m_max" else np.mean)([r[k] for r in v]))
                   for k in v[0]} for b, v in rows.items()}
    saved = json.loads((ORIGINAL / "results" / "sim3_sweep.json").read_text())["changes"]["none"]
    slow = ("g", "tau_m", "tau_a", "tau_s", "k_a", "w_s", "theta_s", "w_ms", "stress", "tau_xi", "sigma_xi")
    data = {
        "original": {
            "fast_parameters_changed_from_healthy": {k: getattr(mb.BD, k) for k in ("b_VTA", "g_AI", "v_H", "v_T")},
            "brakes": {k: getattr(mb.BD, k) for k in BRAKES},
            "slow_parameters": {k: getattr(mb.BD, k) for k in slow},
            "labels": "depressed: s > 0.5; manic: s <= 0.5 and m > 0.35",
            "circuit": res["reproduce_circuit"], "stability": res["reproduce_stability"],
            "autonomous_16x2y": summary[1.0],
            "autonomous_16x2y_saved": {k: saved[k] for k in ("manic", "depressed", "episodes_per_year", "manic_len",
                                                            "depressed_len")}},
        "revised": {"brake": BRAKE, "brakes": {k: getattr(params(), k) for k in BRAKES},
                    "behaviour": behaviour(), "equilibrium": res["equilibrium_checks"],
                    "dynamics": res["dynamics_checks"],
                    "with_original_slow_layer_16x2y": summary[BRAKE]},
        "calibration": {"rule": "largest multiple of 0.05 whose 5th percentile of M at (1, 1) is >= 0.5",
                        "weight_perturbation_sdlog": 0.1, "draws": 300, "levels": rob},
        "ablations": res["ablations"], "task_probes": res["task_probes"],
    }
    (HERE / "results").mkdir(exist_ok=True)
    (HERE / "results" / "circuit.json").write_text(json.dumps(data, indent=1, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
