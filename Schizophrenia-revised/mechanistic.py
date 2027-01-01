"""Item 3: is the 2 s forecast mechanistic? Connectome-constrained linear models and the dynamic mean field model.

All models forecast x(t+1) from x(t) and x(t-1) (TR = 2 s) and are scored on held-out PEOPLE with the folds of
core.cross_validate (core.folds, seed 0) and core.r2. Real-data analysis unless a function says "model".

  AR(2), VAR(2)     core.AR, core.VAR (ridge .05)
  b1  global gain   x_i(t+1) = a_i1 x_i(t) + a_i2 x_i(t-1) + g1 sum_j W_ij x_j(t) + g2 sum_j W_ij x_j(t-1)
  b2  regional gain the same with g_i1, g_i2 per region
  b3  edges only    free coefficients on x_i and on the regions j with W_ij > 0 (core.Subset, ridge .05)
  nulls             region labels of W permuted; weights re-assigned by distance rank (b1, b2); random mask with the
                    same number of edges per region and a mask matched on inter-region distance (b3)
  DMF               dynamic mean field model (wholebrain.py): its lagged covariances of the measured signal at lags
                    0, 1, 2 frames give the Gaussian conditional mean E[x(t+1) | x(t), x(t-1)]. Eight parameters are
                    fitted to the training people's lagged correlation matrices; no coefficient is fitted to the
                    forecast target.

`run(co, out_name)` takes a cohort dict from core.load_cobre() or the same structure with co['regions'] a subset
(for example np.arange(100)); the model always simulates all 114 regions and the matching sub-block is used.
"""

import json
import time
from multiprocessing import Pool

import numpy as np
from scipy.optimize import minimize

import core
import wholebrain as wb

FIG = core.HERE / "figures"
LAM = 0.05            # ridge of VAR and of the edge-only models, as in core
TR = 2.0
CALLOSAL = 4.0        # h of wholebrain.sc_norm for the linear models b1-b3: hand-set (baseline default), not tuned
MAX_SLOWEST = -0.5    # the linearised model must relax faster than 2 s (1 / 0.5 per s); see MECHANISTIC.md
PARAMS = ["G", "w0", "w1", "log_kappa", "log_eta_cortex", "log_eta_deep", "log_hrf_stretch", "callosal_h"]
STARTS = [[0.75, 1.0, -0.4, -0.7, -0.3, 0.5, -0.3, 4.0], [1.2, 0.6, 0.0, -1.0, 0.0, 0.5, -0.6, 8.0],
          [0.5, 1.4, -0.2, 0.0, -0.7, 0.0, 0.0, 2.0]]
STEPS = np.array([0.15, 0.15, 0.15, 0.4, 0.3, 0.3, 0.25, 2.0])      # initial simplex of the Nelder-Mead search


# ---------------------------------------------------------------- connectome and its nulls

def connectomes(regions):
    """Sub-blocks of the raw HCP connectome and of the normalised, callosal-completed one (zero diagonal)."""
    regions = np.asarray(regions)
    raw = core.atlas()["sc"][np.ix_(regions, regions)].copy()
    norm = wb.sc_norm(CALLOSAL)[np.ix_(regions, regions)].copy()
    np.fill_diagonal(raw, 0)
    np.fill_diagonal(norm, 0)
    return dict(raw=raw, norm=norm)


def distances(regions):
    x = core.atlas()["centroid"][np.asarray(regions)]
    return np.linalg.norm(x[:, None] - x[None], axis=2)


def permuted(M, rng):
    """The same matrix with region labels permuted: M'[i, j] = M[p[i], p[j]]."""
    p = rng.permutation(len(M))
    return M[np.ix_(p, p)]


def distance_rank_surrogate(W, D):
    """Each region keeps its own set of weights but gives the largest to its nearest region, and so on."""
    out = np.zeros_like(W, dtype=float)
    for i in range(len(W)):
        others = np.delete(np.arange(len(W)), i)
        out[i, others[np.argsort(D[i, others])]] = np.sort(W[i, others])[::-1]
    return out


def random_mask(mask, rng):
    """Random mask with the same number of edges in every row (the diagonal is never an edge)."""
    out = np.zeros_like(mask, dtype=bool)
    for i in range(len(mask)):
        others = np.delete(np.arange(len(mask)), i)
        out[i, rng.choice(others, int(mask[i, others].sum()), replace=False)] = True
    return out


def distance_mask(mask, D, rng, bins=8):
    """Random mask with, in every row, the same number of edges in each of `bins` distance classes as the real one."""
    out = np.zeros_like(mask, dtype=bool)
    for i in range(len(mask)):
        others = np.delete(np.arange(len(mask)), i)
        for part in np.array_split(others[np.argsort(D[i, others])], bins):
            out[i, rng.choice(part, int(mask[i, part].sum()), replace=False)] = True
    return out


# ---------------------------------------------------------------- linear models from second moments

def moments(W):
    """Per person: X'X (2N x 2N), X'Y (2N x N), sum of Y^2 and the number of windows; X = [x(t), x(t-1)]."""
    out = []
    for L, Y in W:
        X = L.reshape(len(L), -1)
        out.append((X.T @ X, X.T @ Y, float((Y ** 2).sum()), len(Y)))
    return out


def fold_sums(mom, patient):
    """Training sums of the moments for each of core's folds: list of (XX, XY, T, test people)."""
    out = []
    for tr, te in core.folds(patient):
        out.append((sum(mom[i][0] for i in tr), sum(mom[i][1] for i in tr), sum(mom[i][3] for i in tr), te))
    return out


def score(B, m):
    """core.r2 of the forecast X @ B for one person, from that person's moments."""
    xx, xy, yy, t = m
    return np.nan if t == 0 else 1 - (yy - 2 * (B * xy).sum() + (B * (xx @ B)).sum()) / yy


def fast_cv(fs, mom, make_B):
    """Held-out R2 per person; identical to core.cross_validate but without touching the frames again."""
    s = np.full(len(mom), np.nan)
    for XX, XY, T, te in fs:
        B = make_B(XX, XY, T)
        for i in te:
            s[i] = score(B, mom[i])
    return s


def coupled_B(XX, XY, Wc, per_region):
    """Least squares for b1 (per_region False: one gain per lag) or b2 (a gain per region and lag). No ridge.

    Region i has four predictors: x_i(t), x_i(t-1), (W x(t))_i, (W x(t-1))_i. For b1 the own-history coefficients
    are eliminated region by region (Frisch-Waugh) and the two gains solve the pooled 2 x 2 system exactly.
    """
    n = len(Wc)
    i = np.arange(n)
    R = np.zeros((n, 4, 2 * n))
    R[i, 0, i] = 1
    R[i, 1, n + i] = 1
    R[:, 2, :n] = Wc
    R[:, 3, n:] = Wc
    G = np.einsum("npa,nqa->npq", R @ XX, R)
    b = np.einsum("npa,an->np", R, XY)
    if per_region:
        c = np.linalg.solve(G, b[:, :, None])[:, :, 0]
    else:
        Goo, Gou, Guu = G[:, :2, :2], G[:, :2, 2:], G[:, 2:, 2:]
        P = np.linalg.solve(Goo, Gou)
        q = np.linalg.solve(Goo, b[:, :2, None])[:, :, 0]
        S = (Guu - np.einsum("npq,npr->nqr", Gou, P)).sum(0)
        v = (b[:, 2:] - np.einsum("npq,np->nq", Gou, q)).sum(0)
        g = np.linalg.solve(S, v)
        c = np.concatenate([q - P @ g, np.tile(g, (n, 1))], 1)
    return np.einsum("np,npa->an", c, R)


def subset_B(XX, XY, T, mask, lam=LAM):
    """core.Subset from second moments: region i sees itself and the regions j with mask[i, j]."""
    n = len(mask)
    mask = np.asarray(mask, bool) | np.eye(n, dtype=bool)
    B = np.zeros((2 * n, n))
    for i in range(n):
        idx = np.flatnonzero(np.tile(mask[i], 2))
        B[idx, i] = np.linalg.solve(XX[np.ix_(idx, idx)] + lam * T * np.eye(len(idx)), XY[idx, i])
    return B


class Coupled:
    """b1 / b2 with the fit / predict interface of core's models (for core.cross_validate)."""

    def __init__(self, Wc, per_region=False):
        self.Wc, self.per_region = Wc, per_region

    def fit(self, W):
        XX, XY, _, _ = [sum(v) for v in zip(*moments(W))]
        self.B = coupled_B(XX, XY, self.Wc, self.per_region)
        return self

    def predict(self, L):
        return L.reshape(len(L), -1) @ self.B


# ---------------------------------------------------------------- dynamic mean field forecaster (model)

def conditional_mean(C0, C1, C2, ridge=0.0):
    """Coefficients B (2N x N) of E[x(t+1) | x(t), x(t-1)] = [x(t), x(t-1)] @ B for a stationary Gaussian process
    with C_k[i, j] = E[x_i(t+k) x_j(t)]."""
    Szz = np.block([[C0, C1], [C1.T, C0]])
    return np.linalg.solve(Szz + ridge * np.eye(len(Szz)), np.hstack([C1, C2]).T)


def empirical(XX, XY, T):
    """Lagged second moments of the (z-scored) data from window sums: C0, C1, C2 as in conditional_mean."""
    n = XY.shape[1]
    return (XX[:n, :n] + XX[n:, n:]) / (2 * T), XY[:n].T / T, XY[n:].T / T


def _eta(x):
    return np.where(np.arange(114) < core.N_CORTEX, np.exp(x[4]), np.exp(x[5]))


def _change(name, f):
    """One-parameter changes of the model by the factor f (J is not re-tuned, as in the baseline project)."""
    hier = wb.hierarchy() * (np.arange(114) < core.N_CORTEX)

    def change(m):
        if name == "Global coupling G":
            m.G *= f
        elif name == "Recurrent excitation, all regions":
            m.w = m.w * f
        elif name == "Recurrent excitation, association areas":
            m.w = m.w * (1 + (f - 1) * hier)
        elif name == "Inhibition onto excitatory pool (J)":
            m.J = m.J * f
        elif name == "Excitatory drive to inhibitory pool":
            m.lam = m.lam * f
        elif name == "Local noise amplitude":
            m.noise = m.noise * f
        elif name == "Shared drive kappa":
            m.kappa *= f
    return change


MECHANISMS = ["Global coupling G", "Recurrent excitation, all regions", "Recurrent excitation, association areas",
              "Inhibition onto excitatory pool (J)", "Excitatory drive to inhibitory pool", "Local noise amplitude",
              "Shared drive kappa", "Measurement noise eta"]


def dmf_moments(x, regions, noise_var=None, mech=None, f=1.0, perm=None):
    """Model: correlation-normalised C0, C1, C2 of the measured signal for `regions`.

    Signal: S_E through the haemodynamic filter and the high-pass (wholebrain.Model.bold_cov). Measurement noise:
    white, variance eta_i times the mean signal variance of the unchanged model (`noise_var`, kept absolute when a
    mechanism is applied). Returns (C0, C1, C2), noise_var, slowest eigenvalue; or None if the state is lost.
    perm: null model, the connectome's labels permuted over all 114 model regions before the inhibition is tuned
    (the hierarchy and the deep-structure noise keep their real labels).
    """
    m = wb.Model(x[0], x[1], x[2], kappa=np.exp(x[3]), h=float(x[7]))
    if perm is not None:
        m.W = m.W[np.ix_(perm, perm)]
        m._tune()
    if mech is not None:
        _change(mech, f)(m)
    C = m.bold_cov((0.0, TR, 2 * TR), stretch=np.exp(x[6]))
    if C is None or not np.all(np.isfinite(C[0])):
        return None
    if noise_var is None:
        noise_var = _eta(x) * np.mean(np.diag(C[0]))
    nv = noise_var * (f if mech == "Measurement noise eta" else 1.0)
    C0 = (C[0] + C[0].T) / 2 + np.diag(nv)
    d = np.sqrt(np.diag(C0))
    ix = np.ix_(regions, regions)
    return tuple((M / d[:, None] / d)[ix] for M in (C0, C[1], C[2])), noise_var, m.slowest


def dmf_loss(x, emp, regions, perm=None):
    """Sum of five mean squared errors between model and training-people correlations: off-diagonal elements at
    lags 0, 1 and 2 frames, and the diagonals (autocorrelations) at lags 1 and 2."""
    if not (x[0] >= 0.05 and 0.2 <= x[1] <= 2.5 and abs(x[2]) <= 1.5 and abs(x[6]) <= 1.2 and -6 <= x[3] <= 4
            and -6 <= x[4] <= 4 and -6 <= x[5] <= 4 and 0 <= x[7] <= 12):
        return 9.0
    r = dmf_moments(x, regions, perm=perm)
    if r is None or r[2] > MAX_SLOWEST:
        return 9.0
    off = ~np.eye(len(regions), dtype=bool)
    return float(sum(np.mean((a[off] - b[off]) ** 2) for a, b in zip(r[0], emp))
                 + sum(np.mean((np.diag(a) - np.diag(b)) ** 2) for a, b in zip(r[0][1:], emp[1:])))


def _fit(job):
    emp, regions, x0, maxfev, scale, perm = job
    x0 = np.asarray(x0, float)
    free = [k for k in range(len(PARAMS)) if k != 5 or np.any(np.asarray(regions) >= core.N_CORTEX)]
    simplex = np.vstack([x0[free], x0[free] + np.diag(scale * STEPS[free])])

    def full(v):
        x = x0.copy()
        x[free] = v
        return x
    res = minimize(lambda v: dmf_loss(full(v), emp, regions, perm), x0[free], method="Nelder-Mead",
                   options=dict(maxfev=maxfev, maxiter=maxfev, xatol=1e-3, fatol=1e-7, initial_simplex=simplex))
    return full(res.x), float(res.fun), len(free)


def _mech_job(job):
    x, regions, noise_var, mech, f = job
    r = dmf_moments(x, regions, noise_var, mech, f)
    return None if r is None else r[0]


def model_r2(B, C):
    """Expected R2 of the linear forecast [x(t), x(t-1)] @ B in a process with lagged moments C = (C0, C1, C2)."""
    C0, C1, C2 = C
    Szz = np.block([[C0, C1], [C1.T, C0]])
    Szy = np.hstack([C1, C2]).T
    return float(1 - (np.trace(C0) - 2 * (B * Szy).sum() + (B * (Szz @ B)).sum()) / np.trace(C0))


def own_history(C):
    """Model: coefficients (2N x N) of the best forecast of each region from its own two last frames."""
    n = len(C[0])
    i = np.arange(n)
    c0, c1, c2 = (np.diag(m) for m in C)
    det = c0 ** 2 - c1 ** 2
    B = np.zeros((2 * n, n))
    B[i, i] = (c0 * c1 - c1 * c2) / det
    B[n + i, i] = (c0 * c2 - c1 ** 2) / det
    return B


def forecastability(CC, CP, share_p, lam=LAM):
    """Model: R2 of AR(2) and ridge VAR(2) trained on the pooled process (share_p of frames from the patient model),
    evaluated separately in the control model CC and the patient model CP. Population values, no sampling noise."""
    mix = [(1 - share_p) * a + share_p * b for a, b in zip(CC, CP)]
    Bar = own_history(mix)
    Bvar = conditional_mean(*mix, ridge=lam)
    return dict(ar_c=model_r2(Bar, CC), ar_p=model_r2(Bar, CP), var_c=model_r2(Bvar, CC), var_p=model_r2(Bvar, CP))


# ---------------------------------------------------------------- connectivity blocks

def block_pairs(block):
    present = [b for b in core.BLOCKS if np.any(block == b)]
    iu = np.triu_indices(len(present))
    return present, [f"{present[a]}-{present[b]}" for a, b in zip(*iu)]


def block_vec(M, block):
    """Mean of a region matrix over pairs of network blocks (diagonal left out), upper triangle as a vector."""
    present, _ = block_pairs(block)
    P = np.array([block == b for b in present], float)
    off = 1 - np.eye(M.shape[-1])
    with np.errstate(invalid="ignore", divide="ignore"):
        B = (P @ (M * off) @ P.T) / (P @ off @ P.T)
    iu = np.triu_indices(len(present))
    return B[..., iu[0], iu[1]]


def fisher(r):
    return np.arctanh(np.clip(r, -0.999, 0.999))


# ---------------------------------------------------------------- the analysis

def _row(name, kind, s, ar, var, params, patient, note=""):
    return dict(model=name, kind=kind, r2=float(np.nanmean(s)), vs_ar=core.boot_mean(s - ar),
                vs_var=core.boot_mean(s - var), params=int(params), r2_controls=float(np.nanmean(s[~patient])),
                r2_patients=float(np.nanmean(s[patient])), note=note)


def _null(real, null_scores):
    """real: per-person R2 of the real connectome; null_scores: list of per-person R2 arrays of the nulls."""
    Z = np.array(null_scores)
    means = np.nanmean(Z, 1)
    return dict(n=len(Z), null_mean=float(means.mean()), null_lo=float(np.quantile(means, .025)),
                null_hi=float(np.quantile(means, .975)), null_max=float(means.max()), real=float(np.nanmean(real)),
                p_one_sided=float((1 + (means >= np.nanmean(real)).sum()) / (1 + len(Z))),
                real_minus_null=core.boot_mean(real - np.nanmean(Z, 0)), null_means=[float(v) for v in means])


def run(co, out_name, n_perm=200, n_mask=100, n_dmf_null=9, workers=3, fit_iter=(900, 500, 350), seed=0,
        figures=True):
    """Everything for one cohort. Writes results/<out_name>.json and figures/<out_name>_*.png; returns the dict."""
    t0 = time.time()
    regions = np.asarray(co["regions"])
    patient = np.asarray(co["patient"], bool)
    n = len(regions)
    W = core.cohort_windows(co, h=1, p=2)
    conn, D = connectomes(regions), distances(regions)
    mask = conn["raw"] > 0
    res = dict(cohort=co["name"], people=int(len(W)), patients=int(patient.sum()), regions=int(n),
               windows=int(sum(len(w[1]) for w in W)), edge_density=float(mask.sum() / (n * (n - 1))),
               settings=dict(n_perm=n_perm, n_mask=n_mask, n_dmf_null=n_dmf_null, ridge=LAM, callosal_h=CALLOSAL,
                             max_slowest=MAX_SLOWEST, fit_evaluations=list(fit_iter)))

    # (a), (b): real models through core.cross_validate
    models = {"AR(2)": lambda: core.AR(2), "VAR(2), ridge .05": lambda: core.VAR(2, LAM),
              "Own history + global signal": lambda: core.Shared(2, "gs")}
    for v in ("raw", "norm"):
        models[f"b1 global gain, {v} connectome"] = lambda v=v: Coupled(conn[v], False)
        models[f"b2 regional gain, {v} connectome"] = lambda v=v: Coupled(conn[v], True)
    models["b3 connectome edges only"] = lambda: core.Subset(mask, 2, LAM)
    S, _ = core.cross_validate(W, patient, models)
    ar, var = S["AR(2)"], S["VAR(2), ridge .05"]
    npar = {"AR(2)": 2 * n, "VAR(2), ridge .05": 2 * n * n, "Own history + global signal": 4 * n,
            "b3 connectome edges only": 2 * (int(mask.sum()) + n)}
    table = []
    for k, s in S.items():
        p = npar.get(k, 2 * n + 2 if k.startswith("b1") else 4 * n)
        kind = "baseline" if k[0] in "AVO" else "connectome"
        table.append(_row(k, kind, s, ar, var, p, patient))
    print(f"[{time.time() - t0:.0f}s] linear models done", flush=True)

    # nulls, from second moments (checked against core.cross_validate in the tests)
    mom = moments(W)
    fs = fold_sums(mom, patient)
    rng = np.random.default_rng(seed)
    nulls = {}
    perms = [rng.permutation(n) for _ in range(n_perm)]
    for v in ("raw", "norm"):
        for per, tag in ((False, "b1 global gain"), (True, "b2 regional gain")):
            name = f"{tag}, {v} connectome"
            z = [fast_cv(fs, mom, lambda XX, XY, T, p=p: coupled_B(XX, XY, conn[v][np.ix_(p, p)], per)) for p in perms]
            nulls[name] = dict(permuted_labels=_null(S[name], z))
            Wd = distance_rank_surrogate(conn[v], D)
            sd = fast_cv(fs, mom, lambda XX, XY, T: coupled_B(XX, XY, Wd, per))
            nulls[name]["distance_rank"] = dict(r2=float(np.nanmean(sd)), real_minus_null=core.boot_mean(S[name] - sd))
            table.append(_row(f"{tag}, distance-rank surrogate of {v}", "null", sd, ar, var,
                              2 * n + 2 if not per else 4 * n, patient))
        print(f"[{time.time() - t0:.0f}s] nulls {v} done", flush=True)
    real3 = S["b3 connectome edges only"]
    sub = lambda M: fast_cv(fs, mom, lambda XX, XY, T: subset_B(XX, XY, T, M))
    z_perm = [sub(mask[np.ix_(p, p)]) for p in perms[:n_mask]]
    z_rand = [sub(random_mask(mask, rng)) for _ in range(n_mask)]
    z_dist = [sub(distance_mask(mask, D, rng)) for _ in range(n_mask)]
    nulls["b3 connectome edges only"] = dict(permuted_labels=_null(real3, z_perm), random_same_degree=_null(real3, z_rand),
                                            distance_matched=_null(real3, z_dist))
    for tag, z in (("labels permuted", z_perm), ("random, same edges per region", z_rand),
                   ("distance-matched", z_dist)):
        table.append(_row(f"b3 null mask: {tag} (mean of {len(z)})", "null", np.nanmean(z, 0), ar, var,
                          npar["b3 connectome edges only"], patient))
    res["nulls"] = nulls
    print(f"[{time.time() - t0:.0f}s] b3 nulls done", flush=True)

    # (c) dynamic mean field forecaster: fit on training people, forecast held-out people
    emps = [empirical(XX, XY, T) for XX, XY, T, _ in fs]
    ctl = np.flatnonzero(~patient)
    emp_ctl = empirical(*[sum(mom[i][k] for i in ctl) for k in (0, 1, 3)])
    with Pool(workers) as pool:
        first = pool.map(_fit, [(emps[0], regions, x0, fit_iter[0], 1.0, None) for x0 in STARTS])
        best = min(first, key=lambda r: r[1])
        rest = pool.map(_fit, [(e, regions, best[0], fit_iter[1], 0.4, None) for e in emps[1:] + [emp_ctl]],
                        chunksize=1)
        fits = [best] + rest[:-1]
        xc, loss_c, nfree = rest[-1]
        print(f"[{time.time() - t0:.0f}s] DMF fits done; losses", [round(f[1], 5) for f in fits], flush=True)

        s_dmf, s_own = np.full(len(W), np.nan), np.full(len(W), np.nan)
        slow = []
        for (x, _, _), (_, _, _, te) in zip(fits, fs):
            C, _, sl = dmf_moments(x, regions)
            slow.append(sl)
            B, Bown = conditional_mean(*C), own_history(C)
            for i in te:
                s_dmf[i], s_own[i] = score(B, mom[i]), score(Bown, mom[i])
        note = "parameters fitted to training covariances; none fitted to the forecast target"
        table.append(_row("Dynamic mean field model", "mean field", s_dmf, ar, var, nfree, patient, note=note))
        table.append(_row("Dynamic mean field model, own history only", "mean field", s_own, ar, var, nfree, patient,
                          note="the same fitted model, each region forecast from its own two frames only"))
        # null: the same model and fitting procedure with the connectome's labels permuted
        rp_ = np.random.default_rng(seed + 2)
        dperms = [rp_.permutation(114) for _ in range(n_dmf_null)]
        nf = pool.map(_fit, [(emps[f], regions, fits[f][0], fit_iter[2], 1.0, p) for p in dperms
                             for f in range(len(fs))], chunksize=1)
        z, zloss = [], []
        for a, p in enumerate(dperms):
            sp = np.full(len(W), np.nan)
            for f, (_, _, _, te) in enumerate(fs):
                B = conditional_mean(*dmf_moments(nf[a * len(fs) + f][0], regions, perm=p)[0])
                for i in te:
                    sp[i] = score(B, mom[i])
            z.append(sp)
            zloss.append(float(np.mean([nf[a * len(fs) + f][1] for f in range(len(fs))])))
        if z:
            res["nulls"]["Dynamic mean field model"] = dict(permuted_labels=dict(
                _null(s_dmf, z), fit_loss_real=float(np.mean([f[1] for f in fits])), fit_loss_null=zloss))
            table.append(_row(f"Dynamic mean field model, connectome labels permuted (mean of {len(z)})", "null",
                              np.nanmean(z, 0), ar, var, nfree, patient))
        print(f"[{time.time() - t0:.0f}s] DMF permuted-connectome null done", flush=True)
        X = np.array([f[0] for f in fits])
        Cc, noise_var, slow_c = dmf_moments(xc, regions)
        off = ~np.eye(n, dtype=bool)
        res["dmf"] = dict(
            params={k: dict(mean=float(X[:, j].mean()), min=float(X[:, j].min()), max=float(X[:, j].max()))
                    for j, k in enumerate(PARAMS)},
            starts_loss_fold0=[f[1] for f in first], loss=[f[1] for f in fits], n_fitted=nfree,
            slowest_time_constant_s=[float(-1 / s) for s in slow],
            controls_fit=dict(params=dict(zip(PARAMS, map(float, xc))), loss=loss_c,
                              slowest_time_constant_s=float(-1 / slow_c),
                              r_lag0=float(np.corrcoef(Cc[0][off], emp_ctl[0][off])[0, 1]),
                              r_lag1=float(np.corrcoef(Cc[1][off], emp_ctl[1][off])[0, 1]),
                              r_lag1_autocorr=float(np.corrcoef(np.diag(Cc[1]), np.diag(emp_ctl[1]))[0, 1]),
                              mean_autocorr_lag1=dict(model=float(np.diag(Cc[1]).mean()),
                                                      data=float(np.diag(emp_ctl[1]).mean())),
                              mean_autocorr_lag2=dict(model=float(np.diag(Cc[2]).mean()),
                                                      data=float(np.diag(emp_ctl[2]).mean()))))

        # where does the model's gain of all regions over own history come from? (model only, no data)
        quiet = dmf_moments(xc, regions, noise_var * 0.0)[0]
        rho1 = np.trace(quiet[1]) / np.trace(quiet[0])
        res["dmf"]["gain_in_model"] = dict(
            fitted=forecastability(Cc, Cc, 0.0, lam=0.0),
            measurement_noise_removed=forecastability(quiet, quiet, 0.0, lam=1e-6),
            lag1_not_separable=float(np.linalg.norm(quiet[1] - rho1 * quiet[0]) / np.linalg.norm(quiet[1])),
            lag1_asymmetry=float(np.linalg.norm(quiet[1] - quiet[1].T) / np.linalg.norm(quiet[1])),
            note="separable means C(1 frame) = rho C(0): every region then carries the same temporal profile and "
                 "other regions can only help by averaging out measurement noise")

        # (d) which single parameter change reproduces the patient-control difference in forecastability?
        T_p = sum(mom[i][3] for i in np.flatnonzero(patient))
        share = T_p / sum(m[3] for m in mom)
        obs = dict(ar_c=float(np.nanmean(ar[~patient])), ar_p=float(np.nanmean(ar[patient])),
                   var_c=float(np.nanmean(var[~patient])), var_p=float(np.nanmean(var[patient])))
        target = np.array([obs["ar_p"] - obs["ar_c"], obs["var_p"] - obs["var_c"]])
        logf = np.concatenate([-np.geomspace(2.3, 0.01, 24), np.geomspace(0.01, 2.3, 24)])
        jobs = [(xc, regions, noise_var, mech, float(np.exp(a))) for mech in MECHANISMS for a in logf]
        out = pool.map(_mech_job, jobs, chunksize=4)
    print(f"[{time.time() - t0:.0f}s] mechanism scan done", flush=True)

    block = core.atlas()["block"][regions]
    present, pair_names = block_pairs(block)
    Z = np.array([block_vec(fisher(np.corrcoef(x.T)), block) for x in co["series"]])
    okp = np.isfinite(Z).all(0)
    d_obs = Z[patient].mean(0) - Z[~patient].mean(0)
    try:
        d_adj = np.linalg.lstsq(core.design(co["sub"]), Z, rcond=None)[0][1]
    except Exception:
        d_adj = None
    rb = np.random.default_rng(seed + 1)
    ip, ic = np.flatnonzero(patient), np.flatnonzero(~patient)
    boot = np.array([Z[rb.choice(ip, len(ip))].mean(0) - Z[rb.choice(ic, len(ic))].mean(0) for _ in range(2000)])
    perm = []
    for _ in range(2000):
        q = rb.permutation(patient)
        perm.append(Z[q].mean(0) - Z[~q].mean(0))
    perm = np.array(perm)
    corr = lambda a, b: float(np.corrcoef(a[okp], b[okp])[0, 1]) if np.std(a[okp]) > 0 else 0.0
    ts = pair_names.index("SMN-THA") if "SMN-THA" in pair_names else None
    z0 = block_vec(fisher(Cc[0]), block)
    base = forecastability(Cc, Cc, share)
    mech = {}
    for k, name in enumerate(MECHANISMS):
        cand = []
        for a, C in zip(logf, out[k * len(logf):(k + 1) * len(logf)]):
            if C is None:
                continue
            fc = forecastability(Cc, C, share)
            d = np.array([fc["ar_p"] - fc["ar_c"], fc["var_p"] - fc["var_c"]])
            cand.append((float(((d - target) ** 2).sum()), a, fc, C))
        if not cand:
            mech[name] = dict(valid=0)
            continue
        loss, a, fc, C = min(cand, key=lambda c: c[0])
        pred = block_vec(fisher(C[0]), block) - z0
        rs = np.array([corr(pred, b) for b in boot])
        rp = np.array([corr(pred, b) for b in perm])
        r = corr(pred, d_obs)
        mech[name] = dict(
            valid=len(cand), factor=float(np.exp(a)), at_edge_of_scan=bool(abs(a) >= 2.29), fit_error=float(np.sqrt(loss)),
            d_ar=fc["ar_p"] - fc["ar_c"], d_var=fc["var_p"] - fc["var_c"],
            d_gain=(fc["var_p"] - fc["ar_p"]) - (fc["var_c"] - fc["ar_c"]), model_r2=fc,
            fc_r=r, fc_r_lo=float(np.quantile(rs, .025)), fc_r_hi=float(np.quantile(rs, .975)),
            fc_r_perm_p=float((1 + (rp >= r).sum()) / (1 + len(rp))),
            fc_r_adjusted=None if d_adj is None else corr(pred, d_adj),
            fc_slope=float((pred[okp] @ d_obs[okp]) / (pred[okp] @ pred[okp])) if np.any(pred[okp]) else 0.0,
            mean_fc_change=float(pred[okp].mean()),
            thalamus_somatomotor=None if ts is None else float(pred[ts]),
            predicted=[float(v) for v in pred])
    # the null explanation without any brain model: white noise added to the CONTROLS' measured moments
    def noisy(e):
        return tuple(np.where(np.eye(n, dtype=bool) & (k == 0), M, M / (1 + e)) for k, M in enumerate(emp_ctl_n))
    d0 = np.sqrt(np.diag(emp_ctl[0]))
    emp_ctl_n = tuple(M / d0[:, None] / d0 for M in emp_ctl)
    cand = []
    for e in np.geomspace(0.005, 3, 60):
        fc = forecastability(emp_ctl_n, noisy(e), share)
        d = np.array([fc["ar_p"] - fc["ar_c"], fc["var_p"] - fc["var_c"]])
        cand.append((float(((d - target) ** 2).sum()), e, fc))
    loss, e, fc = min(cand, key=lambda c: c[0])
    pred = block_vec(fisher(noisy(e)[0]), block) - block_vec(fisher(emp_ctl_n[0]), block)
    rs = np.array([corr(pred, b) for b in boot])
    rp = np.array([corr(pred, b) for b in perm])
    r = corr(pred, d_obs)
    mech["Measurement noise added to the controls' data (no brain model)"] = dict(
        valid=len(cand), factor=float(1 + e), at_edge_of_scan=False, fit_error=float(np.sqrt(loss)),
        d_ar=fc["ar_p"] - fc["ar_c"], d_var=fc["var_p"] - fc["var_c"],
        d_gain=(fc["var_p"] - fc["ar_p"]) - (fc["var_c"] - fc["ar_c"]), model_r2=fc,
        fc_r=r, fc_r_lo=float(np.quantile(rs, .025)), fc_r_hi=float(np.quantile(rs, .975)),
        fc_r_perm_p=float((1 + (rp >= r).sum()) / (1 + len(rp))),
        fc_r_adjusted=None if d_adj is None else corr(pred, d_adj),
        fc_slope=float((pred[okp] @ d_obs[okp]) / (pred[okp] @ pred[okp])), mean_fc_change=float(pred[okp].mean()),
        thalamus_somatomotor=None if ts is None else float(pred[ts]), predicted=[float(v) for v in pred],
        note="factor = 1 + added noise variance as a share of the controls' total variance")
    res["patient_control"] = dict(
        observed=dict(obs, d_ar=float(target[0]), d_var=float(target[1]), d_gain=float(target[1] - target[0]),
                      patient_frame_share=float(share)),
        model_base=base, fitted_to="difference patient minus control in held-out R2 of AR(2) and of VAR(2)",
        fc_observed=dict(pairs=pair_names, difference=[float(v) for v in d_obs],
                         adjusted=None if d_adj is None else [float(v) for v in d_adj],
                         mean=float(d_obs[okp].mean()),
                         thalamus_somatomotor=None if ts is None else float(d_obs[ts]),
                         thalamus_somatomotor_adjusted=None if ts is None or d_adj is None else float(d_adj[ts]),
                         thalamus_somatomotor_ci=None if ts is None else [float(np.quantile(boot[:, ts], .025)),
                                                                         float(np.quantile(boot[:, ts], .975))]),
        mechanisms=mech)
    res["table"] = table
    res["seconds"] = time.time() - t0
    core.RESULTS.mkdir(exist_ok=True)
    (core.RESULTS / f"{out_name}.json").write_text(json.dumps(res, indent=1))
    if figures:
        plot(res, out_name, dict(model=Cc, data=emp_ctl))
    return res


# ---------------------------------------------------------------- figures

def plot(res, out_name, cov=None):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    FIG.mkdir(exist_ok=True)
    plt.rcParams.update({"font.size": 8, "axes.spines.top": False, "axes.spines.right": False})
    ink, blue, red, grey = "#222222", "#2b6cb0", "#c0392b", "#9aa0a6"
    col = {"baseline": ink, "connectome": blue, "null": grey, "mean field": red}

    rows = [r for r in res["table"] if r["model"] != "AR(2)"]
    fig, ax = plt.subplots(figsize=(7.5, 0.28 * len(rows) + 1.2), constrained_layout=True)
    for k, r in enumerate(rows[::-1]):
        v = r["vs_ar"]
        ax.plot([v["lo"], v["hi"]], [k, k], color=col[r["kind"]], lw=1.5)
        ax.plot(v["mean"], k, "o", color=col[r["kind"]], ms=4)
    ax.axvline(0, color=ink, lw=0.8)
    ax.set_yticks(range(len(rows)), [r["model"] for r in rows[::-1]], fontsize=7)
    ax.set_xlabel("Held-out R2 minus AR(2), mean over people with 95% bootstrap interval")
    fig.suptitle(f"{res['cohort']}: forecast 2 s ahead, held-out people (real data)\n"
                 "black: unconstrained, blue: connectome, grey: nulls, red: mean field model", fontsize=8)
    fig.savefig(FIG / f"{out_name}_table.png", dpi=200)
    plt.close(fig)

    keys = [(m, k) for m, d in res["nulls"].items() for k in d if "null_means" in d[k]]
    fig, axes = plt.subplots(2, (len(keys) + 1) // 2, figsize=(2.2 * ((len(keys) + 1) // 2), 4.2),
                             constrained_layout=True)
    for a, (m, k) in zip(axes.ravel(), keys):
        d = res["nulls"][m][k]
        a.hist(d["null_means"], bins=20, color=grey)
        a.axvline(d["real"], color=blue, lw=1.5)
        a.set_title(f"{m}\n{k.replace('_', ' ')}: p = {d['p_one_sided']:.3f}", fontsize=6)
        a.set_xlabel("mean held-out R2", fontsize=6)
        a.tick_params(labelsize=6)
        a.xaxis.set_major_locator(plt.MaxNLocator(4))
    for a in axes.ravel()[len(keys):]:
        a.axis("off")
    fig.suptitle("Real connectome (blue line) against its nulls (grey), real data", fontsize=8)
    fig.savefig(FIG / f"{out_name}_nulls.png", dpi=200)
    plt.close(fig)

    pc = res["patient_control"]
    names = [m for m in pc["mechanisms"] if pc["mechanisms"][m].get("valid")]
    fig, ax = plt.subplots(1, 3, figsize=(11.5, 3.6), constrained_layout=True)
    y = np.arange(len(names))[::-1]
    o = pc["observed"]
    for a, key, lab in ((ax[0], "d_ar", "AR(2)"), (ax[0], "d_var", "VAR(2)")):
        off = 0.17 if key == "d_ar" else -0.17
        a.barh(y + off, [pc["mechanisms"][m][key] for m in names], height=0.3, label=f"model, {lab}",
               color=blue if key == "d_ar" else red)
        a.axvline(o[key], color=blue if key == "d_ar" else red, ls="--", lw=1)
    ax[0].set_yticks(y, [m.replace(" (no brain model)", "\n(no brain model)") for m in names], fontsize=6.5)
    ax[0].set_xlabel("Patient minus control R2\n(dashed: observed)")
    ax[0].legend(fontsize=6, frameon=False, loc="lower center", bbox_to_anchor=(0.5, 1.08), ncol=2)
    ax[0].set_title("Fitted: forecastability (model)", fontsize=8, loc="left")
    r = [pc["mechanisms"][m]["fc_r"] for m in names]
    lo = [pc["mechanisms"][m]["fc_r_lo"] for m in names]
    hi = [pc["mechanisms"][m]["fc_r_hi"] for m in names]
    ax[1].errorbar(r, y, xerr=[np.subtract(r, lo), np.subtract(hi, r)], fmt="o", color=ink, ms=4, lw=1)
    ax[1].axvline(0, color=ink, lw=0.8)
    ax[1].set_yticks(y, [""] * len(names))
    ax[1].set_xlabel("Correlation, predicted with observed\nconnectivity change (95% bootstrap)")
    ax[1].set_title("Not fitted: connectivity change", fontsize=8, loc="left")
    if pc["fc_observed"]["thalamus_somatomotor"] is not None:
        ax[2].barh(y, [pc["mechanisms"][m]["thalamus_somatomotor"] for m in names], height=0.5, color=grey)
        ax[2].axvline(pc["fc_observed"]["thalamus_somatomotor"], color=ink, ls="--", lw=1)
        ax[2].axvline(0, color=ink, lw=0.8)
        ax[2].set_xlabel("Thalamus-somatomotor change in z\n(dashed: observed)")
    ax[2].set_yticks(y, [""] * len(names))
    ax[1].set_ylim(ax[0].get_ylim())
    ax[2].set_ylim(ax[0].get_ylim())
    ax[2].set_title("Not fitted: thalamus-somatomotor", fontsize=8, loc="left")
    fig.savefig(FIG / f"{out_name}_patient.png", dpi=200)
    plt.close(fig)

    if cov is not None:
        n = len(cov["model"][0])
        off = ~np.eye(n, dtype=bool)
        fig, ax = plt.subplots(1, 4, figsize=(10, 2.7), constrained_layout=True)
        for a, k, t in ((ax[0], 0, "lag 0"), (ax[1], 1, "lag 1 frame"), (ax[2], 2, "lag 2 frames")):
            a.plot(cov["model"][k][off], cov["data"][k][off], ".", ms=1, color=blue, alpha=0.3, rasterized=True)
            a.axline((0, 0), slope=1, color=ink, lw=0.7)
            a.set(xlabel="mean field model", ylabel="controls (data)")
            a.set_title(f"Between regions, {t}", fontsize=8, loc="left")
        for k, c in ((1, blue), (2, red)):
            ax[3].plot(np.diag(cov["model"][k]), np.diag(cov["data"][k]), ".", ms=3, color=c, label=f"lag {k}")
        ax[3].axline((0, 0), slope=1, color=ink, lw=0.7)
        ax[3].set(xlabel="mean field model", ylabel="controls (data)")
        ax[3].set_title("Own autocorrelation", fontsize=8, loc="left")
        ax[3].legend(fontsize=6, frameon=False)
        fig.savefig(FIG / f"{out_name}_dmf.png", dpi=200)
        plt.close(fig)


if __name__ == "__main__":
    import sys
    if "--replot" in sys.argv:          # redraw the three figures that need only the result file
        for name in ("mechanistic_cobre", "mechanistic_cobre_cortex"):
            if (core.RESULTS / f"{name}.json").exists():
                plot(json.loads((core.RESULTS / f"{name}.json").read_text()), name)
        sys.exit()
    quick = dict(n_perm=20, n_mask=10, n_dmf_null=1, fit_iter=(150, 100, 60)) if "--quick" in sys.argv else {}
    if "--cortex" in sys.argv:          # the 100 cortical parcels only, as in a cohort without deep structures
        r = run(core.load_cobre(np.arange(core.N_CORTEX)), "mechanistic_cobre_cortex", **quick)
    else:
        r = run(core.load_cobre(), "mechanistic_cobre", **quick)
    for row in r["table"]:
        print(f"{row['model'][:58]:58s} {row['r2']:.4f}  vsAR {row['vs_ar']['mean']:+.4f} [{row['vs_ar']['lo']:+.4f},"
              f" {row['vs_ar']['hi']:+.4f}] {row['vs_ar']['wins']:3d}  vsVAR {row['vs_var']['mean']:+.4f} "
              f"[{row['vs_var']['lo']:+.4f}, {row['vs_var']['hi']:+.4f}] {row['vs_var']['wins']:3d}  {row['params']}")
