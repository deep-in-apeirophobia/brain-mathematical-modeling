"""Equilibria, linear stability and continuation for the original eight-region MDD model.

The parameters come from mdd/simulations/wc_mdd.py (imported read-only). The vector field and its
Jacobian are written out here independently of simulate(). State y = (E_1..E_8, I_1..I_8), time in
seconds, no noise, no stimulus.
"""
import sys
from functools import lru_cache
from pathlib import Path

import numpy as np

sys.dont_write_bytecode = True  # leave nothing behind in mdd/simulations
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "mdd" / "simulations"))
import wc_mdd as wc  # noqa: E402

N, REGIONS, IDX, UP = wc.N, wc.REGIONS, wc.IDX, wc.UP
ACC, AMY = IDX["ACC"], IDX["AMY"]
_P0, _P1 = wc.mdd(0.0), wc.mdd(1.0)
VARY = ("c_EE", "P", "W", "V")  # autonomous parameters that depend on lambda, all affinely


@lru_cache(maxsize=64)
def params(lam):
    """wc.mdd(lam), extended as an affine function to any real lambda (equality is tested). Do not mutate."""
    p = dict(_P0)
    for k in VARY:
        p[k] = _P0[k] + lam * (_P1[k] - _P0[k])
    return p


def _sig(h, a, th):
    return 1.0 / (1.0 + np.exp(-np.clip(a * (h - th), -700, 700)))


def _inputs(y, p):
    E, I = y[..., :N], y[..., N:]
    return (p["c_EE"] * E - p["c_EI"] * I + p["P"] + E @ p["W"].T,
            p["c_IE"] * E - p["c_II"] * I + E @ p["V"].T)


def rhs(y, lam):
    """dy/dt in 1/s. y may carry leading batch dimensions."""
    p = params(lam)
    E, I = y[..., :N], y[..., N:]
    hE, hI = _inputs(y, p)
    return np.concatenate([(-E + (1 - E) * _sig(hE, p["a_E"], p["th_E"])) / p["tau_E"],
                           (-I + (1 - I) * _sig(hI, p["a_I"], p["th_I"])) / p["tau_I"]], -1)


def jac(y, lam):
    """Analytic 16x16 Jacobian of rhs."""
    p = params(lam)
    E, I = y[..., :N], y[..., N:]
    hE, hI = _inputs(y, p)
    SE, SI = _sig(hE, p["a_E"], p["th_E"]), _sig(hI, p["a_I"], p["th_I"])
    gE = ((1 - E) * p["a_E"] * SE * (1 - SE))[..., None]
    gI = ((1 - I) * p["a_I"] * SI * (1 - SI))[..., None]
    eye = np.eye(N)
    J = np.empty(y.shape[:-1] + (2 * N, 2 * N))
    J[..., :N, :N] = (gE * (np.diag(p["c_EE"]) + p["W"]) - eye * (1 + SE)[..., None]) / p["tau_E"]
    J[..., :N, N:] = -gE * p["c_EI"] * eye / p["tau_E"]
    J[..., N:, :N] = gI * (p["c_IE"] * eye + p["V"]) / p["tau_I"]
    J[..., N:, N:] = (-gI * p["c_II"] * eye - eye * (1 + SI)[..., None]) / p["tau_I"]
    return J


def dlam(y, lam):
    """Analytic d(rhs)/d(lambda)."""
    p = params(lam)
    E = y[..., :N]
    hE, hI = _inputs(y, p)
    SE, SI = _sig(hE, p["a_E"], p["th_E"]), _sig(hI, p["a_I"], p["th_I"])
    d = {k: _P1[k] - _P0[k] for k in VARY}
    return np.concatenate([
        (1 - E) * p["a_E"] * SE * (1 - SE) * (d["c_EE"] * E + d["P"] + E @ d["W"].T) / p["tau_E"],
        (1 - y[..., N:]) * p["a_I"] * SI * (1 - SI) * (E @ d["V"].T) / p["tau_I"]], -1)


def spectrum(y, lam):
    w = np.linalg.eigvals(jac(y, lam))
    return w[np.argsort(-w.real)]


def newton(y, lam, tol=1e-11, it=50):
    """Polish one equilibrium. Returns y or None."""
    for _ in range(it):
        f = rhs(y, lam)
        if not np.isfinite(f).all():
            return None
        step = np.linalg.solve(jac(y, lam), f)
        y = y - step
        if np.abs(step).max() < tol:
            return y
    return None


def pattern(y):
    """Label by ACC and amygdala excitation against the original activity threshold (.15)."""
    a, b = y[ACC] > UP, y[AMY] > UP
    return "joint" if a and b else "ACC-only" if a else "AMY-only" if b else "neither"


def active(y):
    return [r for i, r in enumerate(REGIONS) if y[i] > UP]


def unique(ys, tol=1e-6):
    out = []
    for y in ys:
        if all(np.abs(y - z).max() > tol for z in out):
            out.append(y)
    return sorted(out, key=lambda y: tuple(np.round(y, 6)))


# ------------------------------------------------------------------ equilibrium enumeration
def i_star(E, v, p):
    """Unique I solving the inhibitory equation for given E and long-range drive v (bisection)."""
    lo, hi = np.zeros(np.broadcast(E, v).shape), np.full(np.broadcast(E, v).shape, 0.5)
    for _ in range(48):
        m = (lo + hi) / 2
        s = _sig(p["c_IE"] * E - p["c_II"] * m + v, p["a_I"], p["th_I"])
        up = s / (1 + s) > m
        lo, hi = np.where(up, m, lo), np.where(up, hi, m)
    return (lo + hi) / 2


def multistart(lam, n_random=3000, seed=0, iters=60):
    """Batched damped Newton from all 3^8 low/middle/high patterns plus random starts."""
    p = params(lam)
    g = np.array(np.meshgrid(*[[0.02, 0.2, 0.45]] * N)).reshape(N, -1).T
    E = np.vstack([g, np.random.default_rng(seed).uniform(0, 0.5, (n_random, N))])
    y = np.hstack([E, i_star(E, E @ p["V"].T, p)])
    done = []
    for _ in range(iters):  # converged starts leave the batch
        f = rhs(y, lam)
        conv = np.abs(f).max(1) < 1e-8
        done.append(y[conv])
        y, f = y[~conv], f[~conv]
        if not len(y):
            break
        J = jac(y, lam)
        try:
            d = np.linalg.solve(J, f[..., None])[..., 0]
        except np.linalg.LinAlgError:
            d = np.linalg.solve(J + 1e-7 * np.eye(2 * N), f[..., None])[..., 0]
        d *= np.minimum(1, 0.1 / np.maximum(np.abs(d).max(1, keepdims=True), 1e-300))
        y = np.clip(y - d, 0, 0.5)
    y = np.vstack(done)
    _, first = np.unique(np.round(y, 7), axis=0, return_index=True)
    return unique([z for z in (newton(s, lam) for s in y[first]) if z is not None])


def exhaustive(lam, pad=1e-10, max_boxes=3_000_000):
    """Branch-and-prune with a Krawczyk test over the whole E box [0, .5]^8.

    At equilibrium I is a unique function of E, and inverting the E equation gives
      G_i(E) = c_EE_i E_i - c_EI I*(E_i, v_i) + P_i + (W E)_i - th_E - log(E_i/(1-2E_i))/a_E = 0.
    All ingredients are monotone or have simple extrema, so G and its Jacobian have cheap interval
    bounds. Each box is discarded (no root), certified to hold exactly one root, or bisected.
    Bounds are padded rather than outward-rounded: strong numerical evidence, not a formal proof.
    Returns (roots, boxes examined, boxes left undecided).
    """
    p = params(lam)
    cEE, W, V, P = p["c_EE"], p["W"], p["V"], p["P"]
    cEI, cIE, cII, aE, aI = p["c_EI"], p["c_IE"], p["c_II"], p["a_E"], p["a_I"]
    L = lambda e: p["th_E"] + np.log(e / (1 - 2 * e)) / aE
    # initial enclosure from the largest and smallest possible net input
    s = _sig(P - cEI * 0.5, aE, p["th_E"])
    lo0 = s / (1 + s) * 0.999
    s = _sig(cEE * 0.5 + P + 0.5 * W.sum(1), aE, p["th_E"])
    hi0 = np.minimum(s / (1 + s) * (1 + 1e-9), 0.5 - 1e-14)
    lo, hi = lo0[None], hi0[None]
    eye, roots, seen, undecided = np.eye(N), [], 0, 0

    def hump(a, b, f, c=0.25):  # range of a unimodal f with its peak at c
        fa, fb = f(a), f(b)
        return np.minimum(fa, fb), np.where((a <= c) & (b >= c), f(c), np.maximum(fa, fb))

    while len(lo):
        seen += len(lo)
        if seen > max_boxes:
            return unique(roots), seen, undecided + len(lo)
        lo_all, hi_all, nlo, nhi = lo, hi, [], []
        for c0 in range(0, len(lo_all), 20000):
            lo, hi = lo_all[c0:c0 + 20000], hi_all[c0:c0 + 20000]
            keep = np.ones(len(lo), bool)
            # shave each coordinate: keep the hull of the slices on which G_i can vanish
            for _ in range(2):
                ulo, uhi, vlo, vhi = P + lo @ W.T, P + hi @ W.T, lo @ V.T, hi @ V.T
                K = 12
                t = np.linspace(0, 1, K + 1)[:, None, None]
                e = lo + t * (hi - lo)
                Le = L(e)
                glo = cEE * e[:-1] - cEI * i_star(e[1:], vhi, p) + ulo - Le[1:] - pad
                ghi = cEE * e[1:] - cEI * i_star(e[:-1], vlo, p) + uhi - Le[:-1] + pad
                ok = (glo <= 0) & (ghi >= 0)
                keep &= ok.any(0).all(1)
                a, b = ok.argmax(0), K - ok[::-1].argmax(0)
                lo, hi = (np.take_along_axis(e, a[None], 0)[0], np.take_along_axis(e, b[None], 0)[0])
                lo, hi, keep = lo[keep], hi[keep], np.ones(keep.sum(), bool)
                if not len(lo):
                    break
            if not len(lo):
                continue
            # Krawczyk operator with midpoint preconditioner
            Ilo, Ihi = i_star(lo, lo @ V.T, p), i_star(hi, hi @ V.T, p)
            slo, shi = hump(Ilo, Ihi, lambda x: aI * x * (1 - 2 * x))
            dlo, dhi = slo / (1 + cII * slo), shi / (1 + cII * shi)  # dI*/dv
            qlo, qhi = hump(lo, hi, lambda x: aE * x * (1 - 2 * x))  # 1 / L'
            Jlo = W - cEI * dhi[..., None] * (V + cIE * eye) + eye * (cEE - 1 / qlo)[..., None]
            Jhi = W - cEI * dlo[..., None] * (V + cIE * eye) + eye * (cEE - 1 / qhi)[..., None]
            Jc, Jr = (Jlo + Jhi) / 2, (Jhi - Jlo) / 2
            m, r = (lo + hi) / 2, (hi - lo) / 2
            good = np.abs(np.linalg.det(Jc)) > 1e-12
            Y = np.linalg.inv(np.where(good[:, None, None], Jc, eye))
            G = cEE * m - cEI * i_star(m, m @ V.T, p) + P + m @ W.T - L(m)
            kc = m - (Y @ G[..., None])[..., 0]
            R = np.abs(eye - Y @ Jc) + np.abs(Y) @ Jr
            kr = (R @ r[..., None])[..., 0] + pad
            klo, khi = np.where(good[:, None], kc - kr, -1), np.where(good[:, None], kc + kr, 1)
            one = (klo > lo).all(1) & (khi < hi).all(1)
            for c in kc[one]:
                y = newton(np.concatenate([c, i_star(c, V @ c, p)]), lam)
                if y is None:
                    undecided += 1
                else:
                    roots.append(y)
            none = ((klo > hi) | (khi < lo)).any(1)
            go = ~one & ~none
            lo, hi = np.maximum(lo, klo)[go], np.minimum(hi, khi)[go]
            tiny = (hi - lo).max(1) < 1e-8
            undecided += int(tiny.sum())
            lo, hi = lo[~tiny], hi[~tiny]
            k = (hi - lo).argmax(1)
            j = np.arange(len(lo))
            mid = lo[j, k] + 0.4637 * (hi[j, k] - lo[j, k])  # off-centre: boxes are often centred on a root
            h1, l2 = hi.copy(), lo.copy()
            h1[j, k], l2[j, k] = mid, mid
            nlo += [lo, l2]
            nhi += [h1, hi]
        lo = np.vstack(nlo) if nlo else np.empty((0, N))
        hi = np.vstack(nhi) if nhi else np.empty((0, N))
    return unique(roots), seen, undecided


# ------------------------------------------------------------------ continuation
def _tangent(y, lam, ref):
    A = np.column_stack([jac(y, lam), dlam(y, lam)])
    A /= np.linalg.norm(A, axis=1, keepdims=True)
    t = np.linalg.svd(A)[2][-1]
    return t if t @ ref >= 0 else -t


def _correct(x, x0, t, ds):
    """Newton on rhs = 0 together with the arclength condition t.(x - x0) = ds."""
    for _ in range(12):
        A = np.vstack([np.column_stack([jac(x[:-1], x[-1]), dlam(x[:-1], x[-1])]), t])
        step = np.linalg.solve(A, np.r_[rhs(x[:-1], x[-1]), t @ (x - x0) - ds])
        x = x - step
        if np.abs(step).max() < 1e-11:
            return x
    return None


def trace(y, lam, direction, lo=0.0, hi=1.0, ds_max=0.004, max_steps=20000):
    """Pseudo-arclength continuation from (y, lam) until lambda leaves [lo, hi] or the curve closes."""
    x = np.r_[y, lam]
    ref = np.zeros(2 * N + 1)
    ref[-1] = direction
    t, ds = _tangent(y, lam, ref), ds_max / 4
    pts, start = [x], x
    for k in range(max_steps):
        new = _correct(x + ds * t, x, t, ds)
        tn = None if new is None else _tangent(new[:-1], new[-1], t)
        if new is None or tn @ t < 0.97 or np.linalg.norm(new - x - ds * t) > 0.3 * ds:
            ds /= 2
            if ds < 1e-9:
                raise RuntimeError(f"continuation stalled at lambda={x[-1]}")
            continue
        if not lo <= new[-1] <= hi:
            end = lo if new[-1] < lo else hi
            ye = newton(x[:-1] + (new - x)[:-1] * (end - x[-1]) / (new[-1] - x[-1]), end)
            if ye is not None and np.abs(ye - x[:-1]).max() < 0.05:
                pts.append(np.r_[ye, end])
                return np.array(pts), False
            ds /= 2
            continue
        pts.append(new)
        x, t = new, tn
        ds = min(ds * 1.3, ds_max)
        if k > 20 and np.linalg.norm(x - start) < 0.75 * ds:
            return np.array(pts), True
    raise RuntimeError("max_steps reached")


def refine_fold(x):
    """Solve rhs = 0, J v = 0, |v| = 1. Returns (y, lam, v, w, transversality, quadratic coefficient)."""
    from scipy.optimize import root
    y, lam = x[:-1], x[-1]
    v = np.linalg.svd(jac(y, lam))[2][-1]
    n = 2 * N

    def f(z):
        return np.r_[rhs(z[:n], z[-1]), jac(z[:n], z[-1]) @ z[n:2 * n] / 10, z[n:2 * n] @ z[n:2 * n] - 1]
    s = root(f, np.r_[y, v, lam], method="hybr", tol=1e-13)
    y, v, lam = s.x[:n], s.x[n:2 * n], s.x[-1]
    if np.abs(f(s.x)).max() > 1e-7:
        raise RuntimeError("fold refinement failed")
    u = np.linalg.svd(jac(y, lam).T)[2][-1]
    u /= u @ v
    h = 1e-4
    quad = u @ ((jac(y + h * v, lam) - jac(y - h * v, lam)) @ v) / (4 * h)
    return y, lam, v, float(u @ dlam(y, lam)), float(quad)


def n_unstable(x, dt=None):
    """Unstable eigenvalues at a curve point: of the ODE, or of the Euler map with step dt that simulate() iterates."""
    w = np.linalg.eigvals(jac(x[:-1], x[-1]))
    return int(((w.real if dt is None else np.abs(1 + dt * w) - 1) > 0).sum())


def refine_hopf(x0, x1, dt=None):
    """Bisect along the curve between two adjacent points whose unstable counts differ by a complex pair.

    Returns (y, lam, mu) with mu the eigenvalue on the boundary (mu.imag = 0 would mean it is not a Hopf point).
    """
    d = x1 - x0
    t = d / np.linalg.norm(d)
    a, b, n0 = 0.0, float(t @ d), n_unstable(x0, dt)
    for _ in range(45):
        c = (a + b) / 2
        x = _correct(x0 + c * t, x0, t, c)
        if n_unstable(x, dt) == n0:
            a = c
        else:
            b = c
    w = np.linalg.eigvals(jac(x[:-1], x[-1]))
    w = w[w.imag >= 0]
    return x[:-1], x[-1], w[np.argmin(np.abs(w.real if dt is None else np.abs(1 + dt * w) - 1))]


def lyapunov1(y, lam, jac=jac):
    """First Lyapunov coefficient Re(c1)/omega at a Hopf point (Kuznetsov's formula). Negative = supercritical."""
    A = jac(y, lam)
    w, Q = np.linalg.eig(A)
    k = np.argmin(np.where(w.imag > 1e-6, np.abs(w.real), np.inf))
    om, q = w[k].imag, Q[:, k] / np.linalg.norm(Q[:, k])
    wl, Pl = np.linalg.eig(A.T)
    pv = Pl[:, np.argmin(np.abs(wl + 1j * om))]
    pv = pv / np.conj(np.vdot(pv, q))

    def along(a, h=1e-4):  # D2f(a, .) as a matrix, a real
        return (jac(y + h * a, lam) - jac(y - h * a, lam)) / (2 * h)

    def B(a, b):
        return (along(a.real) + 1j * along(a.imag)) @ b

    def D3(a, h=2e-3):  # D3f(a, a, .) as a matrix, a real
        return (jac(y + h * a, lam) - 2 * A + jac(y - h * a, lam)) / h ** 2
    qb = q.conj()
    # C(q, q, qbar) = C(r,r,qb) - C(s,s,qb) + 2i C(r,s,qb), q = r + i s
    r, s = q.real, q.imag
    Crr, Css = D3(r), D3(s)
    Crs = (D3(r + s) - Crr - Css) / 2
    C = (Crr - Css + 2j * Crs) @ qb
    val = np.vdot(pv, C) - 2 * np.vdot(pv, B(q, np.linalg.solve(A, B(q, qb)))) \
        + np.vdot(pv, B(qb, np.linalg.solve(2j * om * np.eye(len(y)) - A, B(q, q))))
    return float(val.real / (2 * om)), float(om)


def flow(y, lam, T, dt=0.0005, tail=0.5):
    """Batched RK4 (deterministic). Returns the final states and each trajectory's peak-to-peak E over the tail."""
    lo = hi = None
    n = int(round(T / dt))
    for k in range(n):
        a = rhs(y, lam)
        b = rhs(y + dt / 2 * a, lam)
        c = rhs(y + dt / 2 * b, lam)
        y = y + dt / 6 * (a + 2 * b + 2 * c + rhs(y + dt * c, lam))
        if k >= n - int(tail / dt):
            e = y[..., :N]
            lo, hi = (e, e) if lo is None else (np.minimum(lo, e), np.maximum(hi, e))
    return y, (hi - lo).max(-1)
