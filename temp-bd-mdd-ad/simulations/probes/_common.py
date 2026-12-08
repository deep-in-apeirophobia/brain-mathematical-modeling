"""Shared pieces of the probes: read-only imports of the two models, a batched slow-layer integrator for
Model B, episode statistics, fixed points of the slow layer, and one figure style.

The models are imported from ../../../bpd/simulations and ../../../mdd/simulations without changing them.
Bytecode writing is switched off so that nothing is written into those directories.
"""

import json
import sys
from pathlib import Path

sys.dont_write_bytecode = True

ROOT = Path(__file__).resolve().parent
RESEARCH = ROOT.parents[2]
sys.path.insert(0, str(RESEARCH / "bpd" / "simulations"))
sys.path.insert(0, str(RESEARCH / "mdd" / "simulations"))

import numpy as np  # noqa: E402
import matplotlib  # noqa: E402

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

import model_b as mb  # noqa: E402
import wc_mdd as wc  # noqa: E402

RES_DIR = ROOT / "results"
FIG_DIR = ROOT / "figures"


# ------------------------------------------------------------------ Model B, batched slow layer
def simulate_batch(p, land, days, seeds, stress=None, dt=0.05, burn=60.0, x0=(0.0, 0.0, 0.0), record=1.0,
                   params=None):
    """Euler-Maruyama integration of Model B's slow layer for many runs at once.

    Same equations, step and noise stream as model_b.simulate_course: run b draws its life-event noise from
    np.random.default_rng(seeds[b]), one normal per step, burn-in first. With constant stress equal to
    p.stress and record = dt the output equals simulate_course(p, days, dt, seed, land, x0, burn).

    stress: None (use p.stress), an array (B,) of constants, or a function f(t_days) -> (B,) evaluated each step
            (t < 0 during the burn-in).
    params: optional dict of per-run arrays (B,) that override fields of p (tau_m, tau_a, tau_s, tau_xi,
            sigma_xi, g); all runs must share the landscape `land`.
    record: sampling interval of the output in days (a multiple of dt).
    Returns dict with t (T,), m, a, s, xi (T, B) and dt = record.
    """
    seeds = list(seeds)
    B = len(seeds)
    n_burn, n = int(round(burn / dt)), int(round(days / dt))
    every = int(round(record / dt))
    params = params or {}

    def par(name):
        return np.broadcast_to(np.asarray(params.get(name, getattr(p, name)), float), (B,)).copy()

    tau_m, tau_a, tau_s, tau_xi = par("tau_m"), par("tau_a"), par("tau_s"), par("tau_xi")
    sigma_xi, g = par("sigma_xi"), par("g")
    k_xi = np.sqrt(2.0 / tau_xi) * sigma_xi * np.sqrt(dt)
    noise = np.empty((n_burn + n, B))
    for b, sd in enumerate(seeds):
        noise[:, b] = np.random.default_rng(sd).standard_normal(n_burn + n)
    if stress is None:
        stress_fn = lambda t: p.stress  # noqa: E731
    elif callable(stress):
        stress_fn = stress
    else:
        const = np.asarray(stress, float)
        stress_fn = lambda t: const  # noqa: E731
    m = np.full(B, float(x0[0]))
    a = np.full(B, float(x0[1]))
    s = np.full(B, float(x0[2]))
    xi = np.zeros(B)
    T = n // every
    out = np.empty((4, T, B))
    for i in range(-n_burn, n):
        vta = land.vta_at(m, s)
        dm = (-m + g * (vta - land.vta0) - a + xi) / tau_m
        da = (p.k_a * m - a) / tau_a
        ds = (1.0 / (1.0 + np.exp(-(p.w_s * s - p.theta_s - p.w_ms * m + stress_fn(i * dt)))) - s) / tau_s
        xi = xi - xi / tau_xi * dt + k_xi * noise[i + n_burn]
        m, a, s = m + dt * dm, a + dt * da, np.clip(s + dt * ds, 0.0, 1.0)
        if i >= 0 and (i + 1) % every == 0:
            out[:, (i + 1) // every - 1] = (m, a, s, xi)
    t = (np.arange(T) + 1) * every * dt
    return {"t": t, "m": out[0], "a": out[1], "s": out[2], "xi": out[3], "dt": every * dt}


def run_stats(state, dt, min_manic=0.0, min_dep=0.0):
    """Statistics of one course (state: (T,) of 0 euthymic / 1 manic / 2 depressed).

    Episodes are maximal runs of one state; with min_* > 0 shorter runs are not counted as episodes (their days
    still count in the day shares). Returns day shares, episodes per year, mean episode lengths and the share
    of manic episodes whose next episode is depressive.
    """
    years = len(state) * dt / 365.0
    ep = [e for e in mb.episodes(state, dt)
          if (e[0] == 1 and e[2] >= min_manic) or (e[0] == 2 and e[2] >= min_dep)]
    man = [e[2] for e in ep if e[0] == 1]
    dep = [e[2] for e in ep if e[0] == 2]
    kinds = [e[0] for e in ep]
    after = [kinds[j + 1] for j in range(len(kinds) - 1) if kinds[j] == 1]
    return {"manic": float(np.mean(state == 1)), "depressed": float(np.mean(state == 2)),
            "euthymic": float(np.mean(state == 0)),
            "episodes_per_year": len(ep) / years,
            "onsets_per_year": sum(1 for e in ep if e[1] > 0) / years,
            "manic_per_year": len(man) / years, "depressed_per_year": len(dep) / years,
            "manic_len": float(np.mean(man)) if man else float("nan"),
            "depressed_len": float(np.mean(dep)) if dep else float("nan"),
            "n_manic": len(man), "n_depressed": len(dep),
            "manic_then_dep": float(np.mean(np.array(after) == 2)) if after else float("nan"),
            "n_after_manic": len(after)}


def pooled_stats(course, cols=None, **kw):
    """run_stats per run (columns of course['m'], course['s']), then mean and SD across runs.

    Episode lengths are pooled over all episodes of all runs (mean of runs with episodes would weight short
    runs too much); shares and rates are means over runs.
    """
    st = mb.classify(course["m"], course["s"])
    cols = range(st.shape[1]) if cols is None else cols
    rows = [run_stats(st[:, b], course["dt"], **kw) for b in cols]
    out = {}
    for k in ("manic", "depressed", "euthymic", "episodes_per_year", "onsets_per_year", "manic_per_year",
              "depressed_per_year"):
        v = np.array([r[k] for r in rows])
        out[k], out[k + "_sd"] = float(v.mean()), float(v.std())
    for k, nk in (("manic_len", "n_manic"), ("depressed_len", "n_depressed")):
        tot = sum(r[nk] for r in rows)
        out[k] = float(sum(r[k] * r[nk] for r in rows if r[nk]) / tot) if tot else float("nan")
        out[nk] = int(tot)
    tot = sum(r["n_after_manic"] for r in rows)
    out["manic_then_dep"] = (float(sum(r["manic_then_dep"] * r["n_after_manic"] for r in rows if r["n_after_manic"])
                                   / tot) if tot else float("nan"))
    out["dep_to_manic_days"] = out["depressed"] / out["manic"] if out["manic"] > 0 else float("inf")
    out["runs"] = len(rows)
    return out


# ------------------------------------------------------------------ Model B, fixed points of the slow layer
def fixed_point_curve(p, land, s_grid=None, m_grid=None):
    """All fixed points of the deterministic slow layer, parametrised by s.

    At a fixed point a = k_a m and (1 + k_a) m = g (VTA*(m, s) - VTA_0); for each s every root m of that equation
    is found on a fine m grid, and the stress that makes (m, s) a fixed point is
    stress = logit(s) - w_s s + theta_s + w_ms m. Returns arrays (s, m, stress) of all branches, sorted by s.
    """
    s_grid = np.linspace(0.002, 0.998, 999) if s_grid is None else s_grid
    m_grid = np.linspace(-1.99, 1.99, 4001) if m_grid is None else m_grid
    rows = []
    for s in s_grid:
        h = (1 + p.k_a) * m_grid - p.g * (land.vta_at(m_grid, np.full_like(m_grid, s)) - land.vta0)
        idx = np.flatnonzero(np.sign(h[:-1]) != np.sign(h[1:]))
        for i in idx:
            mr = m_grid[i] - h[i] * (m_grid[i + 1] - m_grid[i]) / (h[i + 1] - h[i])
            st = np.log(s / (1 - s)) - p.w_s * s + p.theta_s + p.w_ms * mr
            rows.append((s, mr, st))
    return np.array(rows)


def jacobian(p, land, x, stress=0.0, eps=1e-6):
    q = mb.with_params(p, stress=float(stress))
    f = lambda y: mb.slow_rhs(y, q, land)  # noqa: E731
    J = np.empty((3, 3))
    for j in range(3):
        e = np.zeros(3)
        e[j] = eps
        J[:, j] = (f(x + e) - f(x - e)) / (2 * eps)
    return J


def fixed_points_at(p, land, stress, curve=None):
    """Fixed points (m, a, s) of the slow layer at one stress level, with their leading eigenvalue."""
    curve = fixed_point_curve(p, land) if curve is None else curve
    out = []
    # a fixed point at this stress lies where the curve stress(s) crosses the value
    for br in _branches(curve):
        d = br[:, 2] - stress
        for i in np.flatnonzero(np.sign(d[:-1]) != np.sign(d[1:])):
            w = d[i] / (d[i] - d[i + 1])
            s = br[i, 0] + w * (br[i + 1, 0] - br[i, 0])
            m = br[i, 1] + w * (br[i + 1, 1] - br[i, 1])
            x = np.array([m, p.k_a * m, s])
            ev = np.linalg.eigvals(jacobian(p, land, x, stress))
            k = np.argmax(ev.real)
            out.append({"m": float(m), "s": float(s), "re": float(ev.real[k]), "im": float(abs(ev.imag[k]))})
    return sorted(out, key=lambda r: r["s"])


def _branches(curve):
    """Split the (s, m, stress) rows into branches of one root each (the m equation can have several roots)."""
    if len(curve) == 0:
        return []
    s_vals = np.unique(curve[:, 0])
    counts = np.array([np.sum(curve[:, 0] == v) for v in s_vals])
    if counts.max() == 1:
        return [curve]
    # several roots for some s: order roots by m within each s and track them by rank
    branches = {}
    for v in s_vals:
        rows = curve[curve[:, 0] == v]
        rows = rows[np.argsort(rows[:, 1])]
        for r, row in enumerate(rows):
            branches.setdefault((len(rows), r), []).append(row)
    return [np.array(b) for b in branches.values() if len(b) > 1]


# ------------------------------------------------------------------ figure style (palette of bpd/mdd style.py)
BLUE = "#2a78d6"
ORANGE = "#eb6834"
AQUA = "#1baf7a"
VIOLET = "#6250d6"
RED = "#d64550"
AMBER = "#e0a100"
INK = "#0b0b0b"
INK_2 = "#52514e"
MUTED = "#8a8984"
GRID = "#e6e5e1"
STATE = {"euthymic": AQUA, "manic": ORANGE, "depressed": VIOLET}
STATE_BAND = {"manic": "#fbe1d6", "depressed": "#e0dcf7", "stress": "#efe9d8"}
WC_REGION = {"ACC": RED, "AMY": ORANGE, "AI": AMBER, "dlPFC": VIOLET, "mPFC": BLUE, "HPC": AQUA, "MDT": MUTED,
             "VS": INK}

plt.rcParams.update({
    "figure.dpi": 150, "savefig.dpi": 200, "font.size": 9, "axes.titlesize": 9.5, "axes.titleweight": "bold",
    "axes.titlelocation": "left", "axes.labelsize": 9, "axes.labelcolor": INK_2, "axes.edgecolor": MUTED,
    "axes.linewidth": 0.6, "axes.spines.top": False, "axes.spines.right": False, "axes.grid": True,
    "grid.color": GRID, "grid.linewidth": 0.5, "xtick.color": INK_2, "ytick.color": INK_2,
    "xtick.labelsize": 8, "ytick.labelsize": 8, "lines.linewidth": 1.5, "lines.markersize": 4,
    "legend.fontsize": 8, "legend.frameon": False, "text.color": INK,
})


def panel(ax, letter, title=""):
    ax.set_title(f"{letter}   {title}" if title else letter, loc="left")


def save_fig(fig, name):
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    fig.savefig(FIG_DIR / f"{name}.png", bbox_inches="tight")
    plt.close(fig)


def _clean(x):
    if isinstance(x, dict):
        return {str(k): _clean(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [_clean(v) for v in x]
    if isinstance(x, np.ndarray):
        return _clean(x.tolist())
    if isinstance(x, (np.floating, float)):
        return None if not np.isfinite(x) else float(x)
    if isinstance(x, np.integer):
        return int(x)
    return x


def save_json(name, data):
    RES_DIR.mkdir(parents=True, exist_ok=True)
    (RES_DIR / f"{name}.json").write_text(json.dumps(_clean(data), indent=1))


def load_json(name):
    return json.loads((RES_DIR / f"{name}.json").read_text())
