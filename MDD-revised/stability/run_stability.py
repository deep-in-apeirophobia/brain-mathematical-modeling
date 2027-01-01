"""Trace every equilibrium curve for lambda in [0, 1] and write results/. See README.md for usage."""
import csv
import json
import os
import pickle
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np  # noqa: E402
import scipy  # noqa: E402
from scipy.integrate import solve_ivp  # noqa: E402

import wc_stability as m  # noqa: E402

OUT = Path(__file__).parent / "results"
GRID = np.round(np.linspace(0, 1, 21), 3)
CORE = [r for r in m.REGIONS if r not in ("MDT", "VS")]  # the six regions with strong recurrence (c_EE >= 12)
DT = m.wc.healthy()["dt"]


def core_label(y):
    return "+".join(r for r in CORE if y[m.IDX[r]] > m.UP) or "rest"


def enumerate_at(lam):
    a = m.multistart(lam)
    b, boxes, undecided = m.exhaustive(lam)
    both = m.unique(a + b)
    return dict(lam=float(lam), multistart=len(a), exhaustive=len(b), union=len(both),
                boxes=boxes, undecided=undecided, roots=both)


def trace_job(a):
    return m.trace(*a)


def at_lambda(curve, lam):
    """Equilibria where a traced curve crosses lambda = lam."""
    l, out = curve[:, -1] - lam, []
    for i in range(len(l) - 1):
        if l[i] == 0 or l[i] * l[i + 1] < 0 or (i == len(l) - 2 and l[i + 1] == 0):
            t = 1.0 if l[i + 1] == 0 else l[i] / (l[i] - l[i + 1])
            y = m.newton(curve[i, :-1] + t * (curve[i + 1] - curve[i])[:-1], lam)
            if y is not None:
                out.append(y)
    return m.unique(out)


def special(job):
    """Special points and eigenvalues along one curve."""
    cid, c = job
    w = np.array([m.spectrum(x[:-1], x[-1]) for x in c])
    n = (w.real > 0).sum(1)
    pts = []
    for i in np.flatnonzero(np.diff(n)):
        d, bounding = int(n[i + 1] - n[i]), bool(min(n[i], n[i + 1]) == 0)
        base = dict(curve=cid, index=int(i), unstable_before=int(n[i]), unstable_after=int(n[i + 1]),
                    bounds_stable=bounding)
        if d % 2:
            k = i if np.abs(w[i]).min() < np.abs(w[i + 1]).min() else i + 1
            y, lam, v, trans, quad = m.refine_fold(c[k])
            s = np.linalg.eigvals(m.jac(y, lam))
            pts.append(dict(base, type="fold", lam=float(lam), y=y, transversality=trans, quadratic=quad,
                            zero_eigenvalue=float(np.abs(s).min()), distance=float(np.abs(y - c[k][:-1]).max()),
                            residual=float(np.abs(m.rhs(y, lam)).max())))
        if d % 2 == 0 or abs(d) > 1:
            y, lam, mu = m.refine_hopf(c[i], c[i + 1])
            if d % 2 or abs(d) != 2 or mu.imag < 1e-3:  # several events inside one step: count, do not classify
                pts.append(dict(base, type="unresolved", lam=float(lam), y=y, residual=0.0))
                continue
            l1, om = m.lyapunov1(y, lam)
            p = dict(base, type="hopf", lam=float(lam), y=y, omega=om, frequency_hz=om / 2 / np.pi,
                     real_part=float(mu.real), lyapunov1=l1, criticality="supercritical" if l1 < 0 else "subcritical",
                     residual=float(np.abs(m.rhs(y, lam)).max()))
            if bounding:  # where the original dt = .5 ms Euler map loses stability instead
                step, j = (1, i + 1) if n[i] > 0 else (-1, i)  # towards the stable side
                while 0 <= j < len(c) and m.n_unstable(c[j], DT):
                    j += step
                if 0 <= j < len(c):
                    p["euler_lam"] = float(m.refine_hopf(c[j], c[j - step], DT)[1])
            pts.append(p)
    return cid, w, n, pts


def hopf_fate(job):
    """Integrate from near the equilibrium just beyond a Hopf point; describe the last 0.5 s."""
    sid, y0, lam, off = job
    rng = np.random.default_rng(1)
    T = 60.0 if abs(off) < .01 else 15.0  # growth is slow close to the Hopf point
    w1, w2 = np.linspace(T - 3, T - 2.5, 1001), np.linspace(T - .5, T, 1001)
    s = solve_ivp(lambda t, y: m.rhs(y, lam), (0, T), np.clip(y0 + 5e-3 * rng.standard_normal(16), 0, 1), method="LSODA",
                  jac=lambda t, y: m.jac(y, lam), rtol=1e-7, atol=1e-10, t_eval=np.r_[w1, w2])
    e1, e = s.y[:8, :1001], s.y[:8, 1001:]
    osc, before = float(np.ptp(e, axis=1).max()), float(np.ptp(e1, axis=1).max())
    settled = abs(osc - before) < 0.02 * max(osc, 0.01)
    return dict(segment=sid, lam=float(lam), offset_from_hopf=off, duration_s=T, settled=settled,
                outcome="oscillation" if osc > 1e-3 else "equilibrium", max_peak_to_peak=osc,
                peak_to_peak_2p5s_earlier=before, mean_E=dict(zip(m.REGIONS, e.mean(1).round(4).tolist())),
                core_pattern_of_mean=core_label(e.mean(1)), limbic_of_mean=m.pattern(e.mean(1)))


def relax(job):
    """Perturb a stable equilibrium at lambda = .5; adaptive ODE and the original Euler simulator."""
    lab, y = job
    rng = np.random.default_rng(0)
    out = dict(label=lab)
    for amp in (1e-3, 1e-2):
        d = []
        for _ in range(6):
            u = rng.standard_normal(16)
            s = solve_ivp(lambda t, z: m.rhs(z, .5), (0, 6), np.clip(y + amp * u / np.abs(u).max(), 0, 1),
                          method="LSODA", jac=lambda t, z: m.jac(z, .5), rtol=1e-9, atol=1e-12)
            d.append(np.abs(s.y[:, -1] - y).max())
        out[f"ode_max_distance_after_6s_from_{amp:g}"] = float(max(d))
    u = rng.standard_normal((6, 16))
    z = np.clip(y + 1e-3 * u / np.abs(u).max(1, keepdims=True), 0, 1)
    _, E, I = m.wc.simulate(m.wc.mdd(.5), m.wc.Protocol(20.0), n=6, noise=False, record_every=40000, init=(z[:, :8], z[:, 8:]))
    out["original_euler_max_distance_after_20s_from_0.001"] = float(
        max(np.abs(E[-1] - y[:8]).max(), np.abs(I[-1] - y[8:]).max()))
    out["euler_spectral_radius"] = float(np.abs(1 + DT * m.spectrum(y, .5)).max())
    return out


def E_of(y):
    return {r: round(float(y[i]), 6) for i, r in enumerate(m.REGIONS)}


def trace_stage():
    t0 = time.time()
    OUT.mkdir(exist_ok=True)
    say = lambda *a: print(f"[{time.time() - t0:5.1f}s]", *a, flush=True)
    with ProcessPoolExecutor(8) as ex:
        enum = pickle.loads((OUT / ".enumeration.pkl").read_bytes())
        say("loaded", sum(e["union"] for e in enum), "equilibria on", len(GRID), "lambda values")

        # trace: first from both edges, then from any root not yet on a curve (closed loops)
        curves = []
        seeds_mid = pickle.loads((OUT / ".seeds.pkl").read_bytes())
        cross = {float(l): [] for l in list(GRID) + [e["lam"] for e in seeds_mid]}

        def add(c, closed):
            a = at_lambda(c, .0) + at_lambda(c, 1.)
            for o, _ in curves:  # an open curve is found once from each end
                if closed == _ and len(a) and all(min((np.abs(x - z).max() for z in (o[0, :-1], o[-1, :-1]))) < 1e-6 for x in (c[0, :-1], c[-1, :-1])) \
                        and {round(c[0, -1]), round(c[-1, -1])} == {round(o[0, -1]), round(o[-1, -1])}:
                    return
            curves.append((c, closed))
            for l in cross:
                cross[l] += at_lambda(c, l)
        seeds = [(y, 1.0, -1) for y in enum[-1]["roots"]] + [(y, 0.0, 1) for y in enum[0]["roots"]]
        for c, closed in ex.map(trace_job, seeds, chunksize=4):
            add(c, closed)
        n_open = len(curves)
        for e in enum[1:-1] + seeds_mid:
            for y in e["roots"]:
                if all(np.abs(y - z).max() > 1e-6 for z in cross[e["lam"]]):
                    c, closed = m.trace(y, e["lam"], 1)
                    add(c, closed)
        say("traced", n_open, "open curves and", len(curves) - n_open, "closed loops")
        for e in enum:
            e["on_curves"] = len(m.unique(cross[e["lam"]]))

        sp = list(ex.map(special, [(i, c) for i, (c, _) in enumerate(curves)], chunksize=4))
        points = [p for s in sp for p in s[3]]
        say(len(points), "special points")

        # stable segments: maximal runs without unstable eigenvalues
        segs, rows = [], []
        for cid, w, n, pts in sp:
            c = curves[cid][0]
            st = np.flatnonzero(n == 0)
            for run in np.split(st, np.flatnonzero(np.diff(st) > 1) + 1) if len(st) else []:
                a, b = run[0], run[-1]
                ends = []
                for side, i in (("a", a - 1), ("b", b)):
                    q = [p for p in pts if p["index"] == i and p["bounds_stable"]]
                    if 0 <= i < len(c) - 1 and q:
                        q = q[0]
                        ends.append(dict(type=q["type"], lam=q["lam"], point=q))
                        if q["type"] == "hopf":  # the equilibrium survives, unstable, up to the next fold
                            f = [p for p in pts if p["type"] == "fold" and (p["index"] < i if side == "a" else p["index"] > i)]
                            if f:
                                ends[-1]["fold"] = (f[-1] if side == "a" else f[0])["lam"]
                    else:
                        j = a if side == "a" else b
                        ends.append(dict(type="closed-loop seam" if curves[cid][1] else "edge of [0,1]", lam=float(c[j, -1]), y=c[j, :-1]))
                ends.sort(key=lambda e: e["lam"])
                mid = c[run[len(run) // 2]]
                labels = []
                for j in run:
                    if core_label(c[j]) not in labels:
                        labels.append(core_label(c[j]))
                segs.append(dict(curve=cid, label=core_label(mid), limbic=m.pattern(mid), labels_seen=labels,
                                 ends=ends, run=run, lams=c[run, -1]))
        segs.sort(key=lambda s: (["neither", "AMY-only", "ACC-only", "joint"].index(s["limbic"]), s["label"], s["ends"][0]["lam"]))
        for k, s in enumerate(segs):
            s["id"] = f"S{k + 1:02d}"
        say(len(segs), "stable segments:", [(s["id"], s["label"], round(s["ends"][0]["lam"], 4), round(s["ends"][1]["lam"], 4)) for s in segs])

        # lambda = .5
        half = next(e for e in enum if e["lam"] == .5)["roots"]
        def seg_of(y):
            for s in segs:
                if s["ends"][0]["lam"] <= .5 <= s["ends"][1]["lam"]:
                    if any(np.abs(y - z).max() < 1e-6 for z in at_lambda(curves[s["curve"]][0][max(s["run"][0] - 1, 0):s["run"][-1] + 2], .5)):
                        return s["id"]
            return None
        eq = []
        for k, y in enumerate(half):
            w = m.spectrum(y, .5)
            fd = np.column_stack([(m.rhs(y + 1e-6 * d, .5) - m.rhs(y - 1e-6 * d, .5)) / 2e-6 for d in np.eye(16)])
            eq.append(dict(limbic=m.pattern(y), core_label=core_label(y), active=m.active(y), stable=bool(w[0].real < 0),
                           n_unstable=int((w.real > 0).sum()), max_real=float(w[0].real), imag_of_leading=float(abs(w[0].imag)),
                           segment=seg_of(y) if w[0].real < 0 else None, residual_per_s=float(np.abs(m.rhs(y, .5)).max()),
                           jacobian_fd_max_abs_error=float(np.abs(fd - m.jac(y, .5)).max()),
                           E=E_of(y), I=E_of(y[8:]), _y=y))
        eq.sort(key=lambda e: (not e["stable"], ["neither", "AMY-only", "ACC-only", "joint"].index(e["limbic"]), len(e["active"]), e["core_label"]))
        stable = [e for e in eq if e["stable"]]
        for e, r in zip(stable, ex.map(relax, [(e["segment"], e["_y"]) for e in stable])):
            e["perturbation_test"] = r
        say("lambda .5:", len(eq), "equilibria,", len(stable), "stable")

        jobs = []
        for s in segs:
            lo, hi = s["ends"]
            for en, sgn in ((lo, -1), (hi, 1)):
                if en["type"] == "hopf":
                    for off in (2e-3, 2e-2):
                        l = en["lam"] + sgn * off
                        y = m.newton(en["point"]["y"], l)
                        if y is not None and np.abs(y - en["point"]["y"]).max() < .05:
                            jobs.append((s["id"], y, l, sgn * off))

    def end_json(e):
        o = dict(type=e["type"], lam=round(e["lam"], 9))
        p = e.get("point")
        if p:
            o.update({k: p[k] for k in ("frequency_hz", "lyapunov1", "criticality", "euler_lam", "transversality",
                                        "quadratic", "zero_eigenvalue", "real_part", "residual") if k in p})
        if "fold" in e:
            o["unstable_continuation_until_fold_lam"] = round(e["fold"], 9)
        o["E"] = E_of(p["y"] if p else e["y"])
        return o
    sj = []
    for s in segs:
        w = sp[s["curve"]][1][s["run"]]
        sj.append(dict(id=s["id"], curve=s["curve"], limbic=s["limbic"], core_label=s["label"],
                       core_labels_seen_along_segment=s["labels_seen"], lambda_min=round(s["ends"][0]["lam"], 9),
                       lambda_max=round(s["ends"][1]["lam"], 9), lower_end=end_json(s["ends"][0]),
                       upper_end=end_json(s["ends"][1]), contains_lambda_050=s["ends"][0]["lam"] <= .5 <= s["ends"][1]["lam"],
                       fates_beyond_hopf=[]))
    res = dict(
        meta=dict(model="mdd/simulations/wc_mdd.py, mdd(lam), no noise, no stimulus", state="E(8), I(8)", time_unit="s",
                  activity_threshold=m.UP, core_regions=CORE, lambda_range=[0, 1], numpy=np.__version__, scipy=scipy.__version__,
                  runtime_s=round(time.time() - t0, 1)),
        stable_segments=sj,
        lambda_050=dict(n_equilibria=len(eq), n_stable=len(stable),
                        max_residual_per_s=max(e["residual_per_s"] for e in eq),
                        max_jacobian_fd_error=max(e["jacobian_fd_max_abs_error"] for e in eq),
                        stable=[{k: v for k, v in e.items() if k != "_y"} for e in stable]),
        enumeration=[dict({k: v for k, v in e.items() if k != "roots"},
                          n_stable=sum(m.spectrum(y, e["lam"])[0].real < 0 for y in e["roots"])) for e in enum],
        curves=dict(open=sum(not k for _, k in curves), closed=sum(k for _, k in curves), points=sum(len(c) for c, _ in curves)),
        special_points=[dict({k: v for k, v in p.items() if k not in ("y", "index")}, E=E_of(p["y"])) for p in points])
    res = json.loads(json.dumps(res, default=lambda o: o.item()))
    (OUT / "stability.json").write_text(json.dumps(res, indent=1))

    with open(OUT / "equilibria_lambda_050.csv", "w", newline="") as f:
        wr = csv.writer(f)
        wr.writerow(["stable", "limbic", "core_label", "segment", "n_unstable", "max_real", "imag_of_leading", "residual_per_s"]
                    + [f"E_{r}" for r in m.REGIONS] + [f"I_{r}" for r in m.REGIONS])
        for e in eq:
            wr.writerow([int(e["stable"]), e["limbic"], e["core_label"], e["segment"] or "", e["n_unstable"], f"{e['max_real']:.6f}",
                         f"{e['imag_of_leading']:.6f}", f"{e['residual_per_s']:.2e}"] + [f"{v:.10f}" for v in e["_y"]])
    with open(OUT / "branches.csv", "w", newline="") as f:  # every curve holding a stable segment, thinned
        wr = csv.writer(f)
        wr.writerow(["curve", "point", "lambda", "stable", "segment", "limbic", "core_label", "n_unstable", "max_real", "imag_of_leading"]
                    + [f"E_{r}" for r in m.REGIONS])
        for cid in sorted({s["curve"] for s in segs}):
            c, (_, w, n, _) = curves[cid][0], sp[cid]
            keep = set(range(0, len(c), 4)) | {len(c) - 1} | {j + k for j in np.flatnonzero(np.diff(n)) for k in (0, 1)}
            for j in sorted(keep):
                sid = next((s["id"] for s in segs if s["curve"] == cid and s["run"][0] <= j <= s["run"][-1]), "")
                wr.writerow([cid, j, f"{c[j, -1]:.8f}", int(n[j] == 0), sid, m.pattern(c[j]), core_label(c[j]), n[j],
                             f"{w[j, 0].real:.5f}", f"{abs(w[j, 0].imag):.5f}"] + [f"{v:.7f}" for v in c[j, :8]])
    (OUT / ".fates.pkl").write_bytes(pickle.dumps(jobs))
    (OUT / ".curves.pkl").write_bytes(pickle.dumps([c for c, _ in curves]))
    say("written to", OUT)


def enumerate_stage():
    OUT.mkdir(exist_ok=True)
    with ProcessPoolExecutor(8) as ex:
        (OUT / ".enumeration.pkl").write_bytes(pickle.dumps(list(ex.map(enumerate_at, GRID))))


def seed_job(lam):
    return dict(lam=float(lam), roots=m.multistart(lam, n_random=1000, seed=1))


def seeds_stage():
    """Multi-start only, every .01 in lambda: finds short closed loops that miss the .05 grid."""
    lams = [round(k / 100, 2) for k in range(1, 100) if k % 5]
    with ProcessPoolExecutor(8) as ex:
        (OUT / ".seeds.pkl").write_bytes(pickle.dumps(list(ex.map(seed_job, lams))))


def fates_stage():
    jobs = pickle.loads((OUT / ".fates.pkl").read_bytes())
    with ProcessPoolExecutor(8) as ex:
        fates = list(ex.map(hopf_fate, jobs))
    res = json.loads((OUT / "stability.json").read_text())
    for s in res["stable_segments"]:
        s["fates_beyond_hopf"] = [f for f in fates if f["segment"] == s["id"]]
    (OUT / "stability.json").write_text(json.dumps(res, indent=1))


def gap_job(lam):
    """Multi-start enumeration between grid values, compared with the traced curves."""
    curves = pickle.loads((OUT / ".curves.pkl").read_bytes())
    on = m.unique([y for c in curves for y in at_lambda(c, lam)])
    found = m.multistart(lam, n_random=500, seed=2)
    off = [y for y in found if min(np.abs(y - z).max() for z in on) > 1e-5]
    return dict(lam=float(lam), multistart=len(found), on_curves=len(on), not_on_any_curve=len(off),
                stable_not_on_any_curve=sum(m.spectrum(y, lam)[0].real < 0 for y in off))


def gaps_stage():
    lams = [round(k / 100 + .005, 3) for k in range(100)]  # not used for seeding
    with ProcessPoolExecutor(8) as ex:
        out = list(ex.map(gap_job, lams))
    (OUT / "gap_check.json").write_text(json.dumps(out, indent=1, default=int))
    print("curves missing at", [o for o in out if o["not_on_any_curve"]])


def attractor_job(lam):
    """Where do 1000 deterministic trajectories end up? 256 low/high corner states and 744 random states."""
    g = np.array(np.meshgrid(*[[0.02, 0.45]] * 8)).reshape(8, -1).T
    rng = np.random.default_rng(3)
    E = np.vstack([g, rng.uniform(0, .5, (744, 8))])
    I = m.i_star(E, E @ m.params(lam)["V"].T, m.params(lam))
    I[256:] = rng.uniform(0, .5, (744, 8))
    y, ptp = m.flow(np.hstack([E, I]), lam, 8.0)
    stable = [z for z in m.multistart(lam) if m.spectrum(z, lam)[0].real < 0]
    counts, other = {}, []
    for z, p in zip(y, ptp):
        d = [np.abs(z - q).max() for q in stable]
        if min(d) < 1e-3 and p < 2e-3:
            k = core_label(stable[int(np.argmin(d))])
            counts[k] = counts.get(k, 0) + 1
        else:
            other.append((z, p))
    res = dict(lam=lam, trajectories=len(y), duration_s=8.0, n_stable_equilibria=len(stable), ends_at_equilibrium=counts,
               not_settled_after_8s=len(other))
    if other:  # 20 more seconds separates slow decay from a sustained oscillation
        z, p2 = m.flow(np.array([o[0] for o in other]), lam, 20.0)
        osc = p2 > 0.01
        left = [core_label(q) for q, o in zip(z, osc) if not o]
        res.update(later_settled={k: left.count(k) for k in sorted(set(left))}, sustained_oscillation=int(osc.sum()),
                   oscillation_peak_to_peak=sorted(set(np.round(p2[osc], 3).tolist())))
    return res


def attractors_stage():
    with ProcessPoolExecutor(6) as ex:
        out = list(ex.map(attractor_job, [.05, .25, .5, .6, .7, 1.0]))
    (OUT / "attractor_sampling.json").write_text(json.dumps(out, indent=1))
    for o in out:
        print(o)


def orbit_job(start, l0):
    """At lambda = .5: orbit statistics, time-step dependence, and the original Euler simulator."""
    y = start
    for lam in np.arange(l0, .5, -0.01):
        y, _ = m.flow(y, lam, 1.0)
    y, _ = m.flow(y, .5, 5.0)
    half = {}
    for h in (5e-4, 2.5e-4):
        tr, z = [], y
        for _ in range(int(round(2.0 / h))):
            z, _p = m.flow(z, .5, h, dt=h, tail=h)
            tr.append(z[:8])
        tr = np.array(tr)
        x = tr[:, m.AMY] - tr[:, m.AMY].mean()
        up = np.flatnonzero((x[:-1] < 0) & (x[1:] >= 0))
        cr = up + x[up] / (x[up] - x[up + 1])
        half[f"rk4_dt_{h:g}"] = dict(peak_to_peak=np.ptp(tr, axis=0).round(5).tolist(), mean_E=tr.mean(0).round(5).tolist(),
                                     frequency_hz=float((len(cr) - 1) / (cr[-1] - cr[0]) / h))
    _, E, _i = m.wc.simulate(m.wc.mdd(.5), m.wc.Protocol(30.0), n=1, noise=False, record_every=1, init=(y[None, :8], y[None, 8:]))
    e = E[-4000:, 0]
    half["original_euler_after_28s"] = dict(peak_to_peak=np.ptp(e, axis=0).round(5).tolist(), mean_E=e.mean(0).round(5).tolist())
    return half, y


def sweep_job(job):
    """Step lambda by .01, then by .001 from the last oscillating state, until the oscillation is lost."""
    y, lam, sgn = job
    rows = []
    for step in (.01, .001):
        for _ in range(200):
            new = lam + sgn * step
            if not 0 <= new <= 1:
                break
            z, p = m.flow(y, new, 3.0 if step == .01 else 6.0, dt=.001)
            rows.append(dict(lam=round(new, 6), peak_to_peak=float(p), oscillating=bool(p > .02)))
            if p <= .02:
                rows[-1]["collapses_to"] = core_label(m.flow(z, new, 2.0, dt=.001)[0])
                break
            y, lam = z, new
    return rows


def cycle_stage():
    """Follow the sustained oscillation next to S14 in lambda by integration, reusing the last state."""
    res = json.loads((OUT / "stability.json").read_text())
    s = next(s for s in res["stable_segments"] if s["core_label"] == "ACC+AMY+AI+dlPFC+mPFC")
    l0 = s["lower_end"]["lam"] - 0.01
    job = next(j for j in pickle.loads((OUT / ".fates.pkl").read_bytes()) if j[0] == s["id"] and j[3] < -.01)
    start, _ = m.flow(m.newton(job[1], l0) + 5e-3 * np.random.default_rng(1).standard_normal(16), l0, 15.0)
    with ProcessPoolExecutor(3) as ex:
        orbit = ex.submit(orbit_job, start, l0)
        rows = sum(ex.map(sweep_job, [(start, l0, -1), (start, l0, 1)]), [])
        half, y = orbit.result()
    rows = sorted({r["lam"]: r for r in rows}.values(), key=lambda r: r["lam"])
    rows = dict(regions=m.REGIONS, lambda_050=half, sweep=rows, state_lambda_050=y.tolist())
    (OUT / "oscillation_S14.json").write_text(json.dumps(rows, indent=1))
    on = [r["lam"] for r in rows["sweep"] if r["oscillating"]]
    print("oscillation seen for lambda", min(on), "to", max(on), [r for r in rows["sweep"] if not r["oscillating"]])


def summary_stage():
    """One row per stable segment, from stability.json."""
    res = json.loads((OUT / "stability.json").read_text())
    with open(OUT / "stable_segments.csv", "w", newline="") as f:
        wr = csv.writer(f)
        wr.writerow(["segment", "limbic", "core_label", "lambda_min", "lower_boundary", "lambda_max", "upper_boundary",
                     "euler_lambda_min", "euler_lambda_max", "lower_hopf_hz", "exists_unstable_down_to_fold", "stable_at_050"])
        for s in res["stable_segments"]:
            lo, hi = s["lower_end"], s["upper_end"]
            wr.writerow([s["id"], s["limbic"], s["core_label"], s["lambda_min"], lo["type"], s["lambda_max"], hi["type"],
                         round(lo.get("euler_lam", s["lambda_min"]), 6), round(hi.get("euler_lam", s["lambda_max"]), 6),
                         round(lo["frequency_hz"], 3) if "frequency_hz" in lo else "",
                         lo.get("unstable_continuation_until_fold_lam", ""), int(s["contains_lambda_050"])])


if __name__ == "__main__":
    stages = dict(enumerate=enumerate_stage, seeds=seeds_stage, trace=trace_stage, fates=fates_stage, gaps=gaps_stage,
                  attractors=attractors_stage, cycle=cycle_stage, summary=summary_stage)
    for name in sys.argv[1:] or stages:
        t = time.time()
        stages[name]()
        print(f"{name}: {time.time() - t:.1f}s", flush=True)
