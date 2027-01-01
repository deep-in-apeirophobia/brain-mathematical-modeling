"""Revised 17-variable circuit: equilibria, full Jacobian, continuation.

Key reduction. Write s = g*a for the brake that reaches ACC and AMY. With s clamped, the other 16
variables obey a smooth system that does not contain g or tau. An equilibrium of the revised circuit
is an equilibrium y of that clamped system together with
        g = s / (max(E_ACC, E_AMY) - .05),
so following y(s) once at fixed lambda gives the equilibria for every g, with no kink in the solver.
State y = (E1..E8, I1..I8); x = (y, a). Time in seconds. No noise, no input.
"""
import sys
from functools import lru_cache
from pathlib import Path

import numpy as np

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import circuit  # noqa: E402  (params(), simulate(); read-only)

N, UP, DEAD = 8, .15, .05
REGIONS = circuit.wc.REGIONS
TE, TI, AE, AI, HE, HI, CIE, CII = .010, .020, 1.3, 2., 4., 3.7, 8., 3.
EYE = np.eye(N)
VARY = 'c_EE', 'P', 'W', 'V', 'inhibition'


@lru_cache(maxsize=4096)
def par(lam):
    """Weights at any real lambda; affine in lambda (tested against circuit.params)."""
    a, b = circuit.params(0.), circuit.params(1.)
    assert a['G'] == 1
    return {k: a[k] + lam*(b[k]-a[k]) for k in VARY}


@lru_cache(maxsize=1)
def slope():
    a, b = par(0.), par(1.)
    return {k: b[k]-a[k] for k in VARY}


def sig(z):
    return 1/(1+np.exp(-np.clip(z, -700, 700)))


def gates(y, lam, s):
    p = par(lam)
    E, I = y[..., :N], y[..., N:]
    h = p['c_EE']*E - p['inhibition']*I + p['P'] + E @ p['W'].T
    h[..., :2] -= np.asarray(s)[..., None]
    k = CIE*E - CII*I + E @ p['V'].T
    return E, I, sig(AE*(h-HE)), sig(AI*(k-HI)), p


def F(y, lam, s):
    """Clamped-brake vector field, 16 components (1/s)."""
    E, I, SE, SI, _ = gates(y, lam, s)
    return np.concatenate([(-E+(1-E)*SE)/TE, (-I+(1-I)*SI)/TI], -1)


def J(y, lam, s):
    E, I, SE, SI, p = gates(y, lam, s)
    u = ((1-E)*AE*SE*(1-SE))[..., None]/TE
    v = ((1-I)*AI*SI*(1-SI))[..., None]/TI
    A = np.empty(y.shape[:-1]+(16, 16))
    A[..., :N, :N] = u*(np.diag(p['c_EE'])+p['W']) - EYE*(1+SE)[..., None]/TE
    A[..., :N, N:] = -u*np.diag(p['inhibition'])
    A[..., N:, :N] = v*(CIE*EYE+p['V'])
    A[..., N:, N:] = -v*CII*EYE - EYE*(1+SI)[..., None]/TI
    return A


def Fs(y, lam, s):
    E, _, SE, _, _ = gates(y, lam, s)
    d = np.zeros(y.shape)
    d[..., :2] = (-(1-E)*AE*SE*(1-SE)/TE)[..., :2]
    return d


def Flam(y, lam, s):
    E, I, SE, SI, _ = gates(y, lam, s)
    d = slope()
    return np.concatenate([(1-E)*AE*SE*(1-SE)*(d['c_EE']*E-d['inhibition']*I+d['P']+E @ d['W'].T)/TE,
                           (1-I)*AI*SI*(1-SI)*(E @ d['V'].T)/TI], -1)


# ---------------------------------------------------------------- full 17-variable system
def excess(y):
    return max(0., max(y[0], y[1])-DEAD)


def field(x, lam, g, tau):
    return np.r_[F(x[:16], lam, g*x[16]), (excess(x)-x[16])/tau]


def jac17(y, lam, s, tau, piece=None):
    """Full Jacobian at an equilibrium (y, a=excess). piece 0/1 picks the ACC/AMY side of the max."""
    m = int(y[1] > y[0]) if piece is None else piece
    e = y[m]-DEAD
    A = np.zeros((17, 17))
    A[:16, :16] = J(y, lam, s)
    if e > 0:
        A[:16, 16] = (s/e)*Fs(y, lam, s)
        A[16, m] = 1/tau
    A[16, 16] = -1/tau
    return A


def jac_state(x, lam, g, tau):
    """Jacobian at any state x, on the smooth piece x lies in."""
    m = int(x[1] > x[0])
    A = np.zeros((17, 17))
    A[:16, :16] = J(x[:16], lam, g*x[16])
    A[:16, 16] = g*Fs(x[:16], lam, g*x[16])
    A[16, m] = (x[m] > DEAD)/tau
    A[16, 16] = -1/tau
    return A


def spectrum(y, lam, s, tau=5., piece=None):
    w = np.linalg.eigvals(jac17(y, lam, s, tau, piece))
    return w[np.argsort(-w.real)]


def gain(y, s):
    e = excess(y)
    return s/e if e > 0 else np.inf


def label(y):
    return ('neither', 'ACC-only', 'AMY-only', 'joint')[int(y[0] > UP)+2*int(y[1] > UP)]


def core(y):
    return '+'.join(REGIONS[i] for i in range(6) if y[i] > UP) or 'rest'


# ---------------------------------------------------------------- roots
def newton(y, lam, s, tol=1e-12):
    for _ in range(40):
        d = np.linalg.solve(J(y, lam, s), F(y, lam, s))
        y = y-d
        if not np.isfinite(y).all() or abs(y).max() > 2:
            return None
        if abs(d).max() < tol:
            return y
    return None


def istar(E, v):
    lo, hi = np.zeros(E.shape), np.full(E.shape, .5)
    for _ in range(40):
        m = (lo+hi)/2
        q = sig(AI*(CIE*E-CII*m+v-HI))
        up = q/(1+q) > m
        lo, hi = np.where(up, m, lo), np.where(up, hi, m)
    return (lo+hi)/2


def multistart(lam, s, n_random=1500, seed=0, closed=None):
    """Damped Newton from 3^8 patterns plus random starts. closed=(g, piece) solves the revised
    equilibrium equations directly (brake tied to activity) instead of clamping s."""
    grid = np.array(np.meshgrid(*[[.02, .2, .45]]*N)).reshape(N, -1).T
    E = np.vstack([grid, np.random.default_rng(seed).uniform(0, .5, (n_random, N))])
    y = np.hstack([E, istar(E, E @ par(lam)['V'].T)])
    done = []
    for _ in range(60):
        if closed:
            g, m = closed
            e = y[:, m]-DEAD
            sv = g*np.maximum(e, 0)
        else:
            sv = s
        f = F(y, lam, sv)
        ok = abs(f).max(1) < 1e-8
        done.append(y[ok])
        y, f = y[~ok], f[~ok]
        if not len(y):
            break
        if closed:
            sv = sv[~ok]
        A = J(y, lam, sv)
        if closed:
            A[:, :, m] += g*(e[~ok] > 0)[:, None]*Fs(y, lam, sv)
        try:
            d = np.linalg.solve(A, f[..., None])[..., 0]
        except np.linalg.LinAlgError:
            d = np.linalg.solve(A+1e-7*np.eye(16), f[..., None])[..., 0]
        d *= np.minimum(1, .1/np.maximum(abs(d).max(1, keepdims=True), 1e-300))
        y = np.clip(y-d, 0, .5)
    y = np.vstack(done)
    if closed:
        y = y[(y[:, m] >= y[:, 1-m]) & (y[:, m] > DEAD)]
    _, k = np.unique(np.round(y, 7), axis=0, return_index=True)
    out = []
    for z in y[k]:
        if not closed:
            z = newton(z, lam, s)
        if z is not None and all(abs(z-o).max() > 1e-6 for o in out):
            out.append(z)
    return out


# ---------------------------------------------------------------- continuation
class Clamped:
    """Unknown (y, s) at fixed lambda."""
    def __init__(self, lam):
        self.lam = lam

    def f(self, x):
        return F(x[:-1], self.lam, x[-1])

    def A(self, x):
        return np.column_stack([J(x[:-1], self.lam, x[-1]), Fs(x[:-1], self.lam, x[-1])])

    def point(self, x):
        return x[:-1], self.lam, x[-1]


class Closed:
    """Unknown (y, lambda) at fixed g, brake set by region `piece` (smooth on each side of the kink)."""
    def __init__(self, g, piece):
        self.g, self.piece = g, piece

    def s(self, x):
        return self.g*(x[self.piece]-DEAD)

    def f(self, x):
        return F(x[:-1], x[-1], self.s(x))

    def A(self, x):
        y, l, s = self.point(x)
        B = J(y, l, s)
        B[:, self.piece] += self.g*Fs(y, l, s)
        return np.column_stack([B, Flam(y, l, s)])

    def point(self, x):
        return x[:-1], x[-1], self.s(x)


def tangent(c, x, ref):
    A = c.A(x)
    A /= np.linalg.norm(A, axis=1, keepdims=True)
    t = np.linalg.svd(A)[2][-1]
    return t if t @ ref >= 0 else -t


def correct(c, x0, t, ds):
    x = x0+ds*t
    for _ in range(12):
        d = np.linalg.solve(np.vstack([c.A(x), t]), np.r_[c.f(x), t @ (x-x0)-ds])
        x = x-d
        if abs(d).max() < 1e-12:
            return x
        if abs(d).max() > .5:
            return None
    return None


def trace(c, x, direction, lo, hi, ds_max=.01, max_steps=6000, stop=None, ref=None):
    """Pseudo-arclength until the parameter leaves [lo,hi], stop(x), or the curve closes.
    Returns (points, reason)."""
    if ref is None:
        ref = np.zeros(17)
        ref[-1] = direction
    t, ds = tangent(c, x, ref), ds_max/4
    pts, start = [x], x
    for k in range(max_steps):
        new = correct(c, x, t, ds)
        tn = None if new is None else tangent(c, new, t)
        if new is None or tn @ t < .97 or np.linalg.norm(new-x-ds*t) > .3*ds:
            ds /= 2
            if ds < 1e-10:
                return np.array(pts), 'stalled'
            continue
        pts.append(new)
        if not lo <= new[-1] <= hi:
            return np.array(pts), 'range'
        if stop is not None and stop(new):
            return np.array(pts), 'stop'
        x, t, ds = new, tn, min(ds*1.3, ds_max)
        if k > 20 and np.linalg.norm(x-start) < .75*ds:
            return np.array(pts), 'closed'
    return np.array(pts), 'max_steps'


def bisect(c, x0, x1, test):
    """Locate where test(x) changes between two neighbouring curve points."""
    t = x1-x0
    b = np.linalg.norm(t)
    t, a, ref = t/b, 0., test(x0)
    x = x1
    for _ in range(42):
        m = (a+b)/2
        new = correct(c, x0, t, m)
        if new is None:
            break
        x = new
        if test(x) == ref:
            a = m
        else:
            b = m
    return x


def on_curve(pts, x, tol=2e-5):
    """Is x on the polyline? Compared after linear interpolation, tolerance loosened by step curvature."""
    d = np.diff(pts, axis=0)
    u = np.clip(((x-pts[:-1])*d).sum(1)/np.maximum((d*d).sum(1), 1e-300), 0, 1)
    return abs(pts[:-1]+u[:, None]*d-x).max(1).min() < tol


def lyapunov1(x, lam, g, tau, h3=2e-3):
    """First Lyapunov coefficient Re(c1)/omega of the 17-variable system at a Hopf point, on the
    smooth piece containing x (Kuznetsov's formula). Negative means a stable small cycle."""
    jac = lambda z: jac_state(z, lam, g, tau)
    A = jac(x)
    w, Q = np.linalg.eig(A)
    k = np.argmin(np.where(w.imag > 1e-6, abs(w.real), np.inf))
    om, q = w[k].imag, Q[:, k]/np.linalg.norm(Q[:, k])
    wl, Pl = np.linalg.eig(A.T)
    p = Pl[:, np.argmin(abs(wl+1j*om))]
    p = p/np.conj(np.vdot(p, q))

    def along(a, h=1e-4):
        return (jac(x+h*a)-jac(x-h*a))/(2*h)

    def B(a, b):
        return (along(a.real)+1j*along(a.imag)) @ b

    def D3(a, h=h3):
        return (jac(x+h*a)-2*A+jac(x-h*a))/h**2
    r, i, qb = q.real, q.imag, q.conj()
    R, S_ = D3(r), D3(i)
    C = (R-S_+1j*(D3(r+i)-R-S_)) @ qb
    val = np.vdot(p, C)-2*np.vdot(p, B(q, np.linalg.solve(A, B(q, qb)))) \
        + np.vdot(p, B(qb, np.linalg.solve(2j*om*np.eye(17)-A, B(q, q))))
    return float(val.real/(2*om))


def surface_margin(lam, n=61):
    """Why no equilibrium has E_ACC = E_AMY = e, for any brake s (hence any g).

    Equal E needs equal total input. Tonic drive, self-excitation and brake are identical, so
      10 (I_ACC - I_AMY) = sum_j (W_ACC,j - W_AMY,j) E_j.
    Every term on the right is >= 0: .4 e from the mutual weights, MDT, mPFC and HPC excite ACC more, AI
    equally. On the left only dlPFC (E = d) makes I_ACC larger; mPFC works against it. So with MDT at the
    lowest value it can take given e and d, and mPFC = HPC = 0, right minus left is a lower bound on the gap.
    Returns its minimum over a grid of e in [0, .5], d in [0, .5]. Positive means no such equilibrium
    (it is for lambda >= .4); negative decides nothing.
    """
    p = par(lam)
    W, V = p['W'], p['V']
    dW = W[0]-W[1]
    assert p['c_EE'][0] == p['c_EE'][1] and p['P'][0] == p['P'][1] and p['inhibition'][0] == p['inhibition'][1]
    assert (dW[2:] > -1e-12).all() and not V[6].any()
    assert [j for j in range(8) if V[0, j] > V[1, j]] == [3]
    e, d = np.meshgrid(np.linspace(0, .5, n), np.linspace(0, .5, n), indexing='ij')
    left = p['inhibition'][0]*(istar(e, V[0, 3]*d)-istar(e, V[1, 3]*d))
    m = np.linspace(1e-4, .4999, 1500)  # lowest zero of the isolated MDT equation at the smallest possible drive
    own = p['c_EE'][6]*m-p['inhibition'][6]*istar(m, 0*m)+p['P'][6]-HE-np.log(m/(1-2*m))/AE
    drive = (W[6, 0]+W[6, 1])*e+W[6, 3]*d
    low = m[np.maximum(0, (own[None, None]+drive[..., None] <= 0).argmax(-1)-1)]
    return float(((W[0, 1]-W[1, 0])*e+dW[6]*low-left).min())
