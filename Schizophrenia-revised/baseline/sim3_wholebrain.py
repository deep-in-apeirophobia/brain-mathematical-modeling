"""Simulation 3: which change of the whole-brain model predicts the connectivity of patients?

(1) Fit the healthy model to half of the controls and test it on the other half.
(2) Change one mechanism at a time and compare the predicted change in network connectivity with the measured one.
    The size of each change is fitted on half of the subjects and scored on the other half.
"""

import numpy as np
from scipy.optimize import minimize

import common as C
import style as s
import wholebrain as wb
from style import plt

U, IU = np.triu_indices(114, 1), np.triu_indices(10)
DEEP = np.arange(114) >= 100
OFF = 1 - np.eye(114)


def observe(R, kappa, e_ctx, e_deep):
    """Measured correlation: neural correlation plus a shared signal (kappa) and independent measurement noise."""
    v = 1 + kappa + np.where(DEEP, e_deep, e_ctx)
    M = (R + kappa) / np.sqrt(v[:, None] * v)
    np.fill_diagonal(M, 1)
    return M


def predict(x, change=None, fitting=False):
    """Without limits the fit drifts to G = 0 on the very edge of instability, where any change of 1% destroys the
    state. The fit is therefore limited to G >= 0.2, w0 <= 2 and a slowest time constant of at most 0.5 s.
    """
    if fitting and not (x[0] >= 0.2 and 0.2 <= x[1] <= 2 and abs(x[2]) <= 1.5 and 0 <= x[3] <= 12):
        return None
    m = wb.Model(x[0], x[1], x[2], h=x[3])
    obs = np.exp(x[4:7])
    if change:
        change(m, obs)
    R = m.fc()
    if R is None or (fitting and m.slowest > -2):
        return None
    return observe(R, *obs)


def fit(T, x0, it=700):
    def loss(x):
        f = predict(x, fitting=True)
        return 9.0 if f is None else np.mean((C.fisher(f[U]) - T) ** 2) / np.var(T)
    return minimize(loss, x0, method="Nelder-Mead", options=dict(maxiter=it, xatol=1e-3, fatol=1e-5))


def blocks(Z):
    return C.block_matrix(Z * OFF)[..., IU[0], IU[1]]


def mechanisms():
    b = C.connectome()["block"]
    tha, ctx = b == "THA", ~DEEP
    sens = np.isin(b, ["VIS", "SMN"])
    hier = wb.hierarchy() * ctx

    def scale_thal(mask, sign=1):
        def f(a):
            def g(m, o):
                k = 1 + sign * a
                m.W[np.ix_(tha, mask)] *= k
                m.W[np.ix_(mask, tha)] *= k
            return g
        return f

    def gate(a):
        def g(m, o):
            scale_thal(sens)(a)(m, o)
            scale_thal(ctx & ~sens, -1)(a)(m, o)
        return g

    def setter(fn):
        return lambda a: (lambda m, o: fn(m, o, a))

    def coupling(m, o, a): m.G *= 1 + a
    def recurrent(m, o, a): m.w = m.w * (1 + a)
    def recurrent_assoc(m, o, a): m.w = m.w * (1 + a * hier)
    def ei(m, o, a): m.lam = m.lam * (1 + a)
    def nmda(m, o, a): m.JN = m.JN * (1 + a)
    def fic(m, o, a): m.J = m.J * (1 + a)
    def shared(m, o, a): o[0] *= 1 + a
    def noise(m, o, a): o[1] *= 1 + a; o[2] *= 1 + a
    return {
        "Global coupling G": setter(coupling), "Recurrent excitation": setter(recurrent),
        "Recurrent excitation, association areas": setter(recurrent_assoc),
        "NMDA drive to interneurons": setter(ei), "NMDA, all synapses": setter(nmda),
        "Inhibition onto pyramidal cells": setter(fic), "Thalamic gating": gate,
        "Shared brain-wide signal": setter(shared), "Measurement noise": setter(noise)}


def scores(pred, obs):
    """Pattern correlation, and share of the squared effect explained (zero = predicting no change)."""
    r = np.corrcoef(pred, obs)[0, 1] if np.std(pred) > 0 else 0.0
    return r, 1 - ((obs - pred) ** 2).sum() / (obs ** 2).sum()


def main(splits=200):
    F = C.fisher(C.subject_fc())
    p, X = C.patients(), C.design()
    rng = np.random.default_rng(0)
    ctl = rng.permutation(np.flatnonzero(~p))
    A, B = ctl[:27], ctl[27:]
    T = F[A].mean(0)[U]
    fits = [fit(T, x0) for x0 in ([0.75, 1.0, -0.4, 4, -0.7, -1, 0], [0.5, 1.4, -0.2, 8, -0.7, -1, 0], [1.2, 0.6, 0, 8, -1, -2, 0], [1.0, 1.0, -1.0, 10, -1, -2, 0])]
    best = min(fits, key=lambda r: r.fun)
    x = best.x
    base = predict(x)
    probe = wb.Model(x[0], x[1], x[2], h=x[3])
    probe.fixed_point()
    r_of = lambda f, g: float(np.corrcoef(f[U], F[g].mean(0)[U])[0, 1])
    sc = C.connectome()["sc"]
    res = dict(params=dict(zip(["G", "w0", "w1", "h"], x[:4].tolist()), kappa=np.exp(x[4]), e_ctx=np.exp(x[5]), e_deep=np.exp(x[6]), slowest_s=-1 / probe.slowest),
               fit=dict(train=r_of(base, A), test=r_of(base, B), patients=r_of(base, p), sc_only=r_of(sc, B),
                        ceiling=float(np.corrcoef(T, F[B].mean(0)[U])[0, 1]), n_train=len(A), n_test=len(B)))
    print(res, flush=True)

    # measured group effect
    Y = blocks(F)
    beta, t, pu, pm = C.permutation_p(Y)
    q = C.fdr(pu)
    names = [f"{C.BLOCKS[i]}-{C.BLOCKS[j]}" for i, j in zip(*IU)]
    res["effect"] = {n: dict(beta=b, t=tt, q=qq, pfwe=w) for n, b, tt, qq, w in zip(names, beta, t, q, pm)}
    res["n_fdr"], res["n_down"], res["n_up"] = int((q < .05).sum()), int(((q < .05) & (beta < 0)).sum()), int(((q < .05) & (beta > 0)).sum())
    res["mean_fc"] = dict(control=float(np.tanh(F[~p][:, U[0], U[1]].mean())), patient=float(np.tanh(F[p][:, U[0], U[1]].mean())))

    # predicted change for every mechanism and size
    amps = np.concatenate([-np.geomspace(0.8, 0.01, 18), np.geomspace(0.01, 0.8, 18)])
    z0 = blocks(C.fisher(base))
    lib = {}
    for name, mk in mechanisms().items():
        ok, P = [], []
        for a in amps:
            f = predict(x, mk(a))
            if f is not None:
                ok.append(a)
                P.append(blocks(C.fisher(f)) - z0)
        lib[name] = (np.array(ok), np.array(P))
        print(name, "valid", len(ok), flush=True)

    # baseline without any brain model: every connection drops by the same amount
    flat = "Same drop everywhere (no model)"
    lib[flat] = (amps, np.outer(amps, np.ones(55)))

    def choose(P, d):
        return ((P - d) ** 2).sum(1).argmin()

    pat, con = np.flatnonzero(p), np.flatnonzero(~p)
    out = {n: [] for n in lib}
    pair = {}
    ceil = []
    pairs = [("Shared brain-wide signal", "Thalamic gating"), ("Global coupling G", "Thalamic gating"),
             ("Recurrent excitation", "Thalamic gating"), ("Measurement noise", "Thalamic gating")]
    for _ in range(splits):
        a1, b1 = rng.permutation(pat), rng.permutation(con)
        h1, h2 = np.r_[a1[:21], b1[:27]], np.r_[a1[21:], b1[27:]]
        d1, d2 = C.group_effect(Y[h1], X[h1])[0], C.group_effect(Y[h2], X[h2])[0]
        ceil.append(scores(d1, d2))
        for n, (amp, P) in lib.items():
            k = choose(P, d1)
            out[n].append((*scores(P[k], d2), amp[k]))
        for u, v in pairs:             # two mechanisms, effects added
            S = (lib[u][1][:, None] + lib[v][1][None]).reshape(-1, 55)
            pair.setdefault(f"{u} + {v}", []).append(scores(S[choose(S, d1)], d2))
    res["mechanisms"] = {}
    for n, v in out.items():
        v = np.array(v)
        k = choose(lib[n][1], beta)
        res["mechanisms"][n] = dict(r=v[:, 0].mean(), ev=v[:, 1].mean(), ev_lo=np.percentile(v[:, 1], 2.5), ev_hi=np.percentile(v[:, 1], 97.5),
                                    amp=lib[n][0][k], r_full=scores(lib[n][1][k], beta)[0], ev_full=scores(lib[n][1][k], beta)[1])
    res["pairs"] = {n: dict(r=np.mean([a for a, _ in v]), ev=np.mean([b for _, b in v])) for n, v in pair.items()}
    res["ceiling"] = dict(r=np.mean([a for a, _ in ceil]), ev=np.mean([b for _, b in ceil]))
    for k in ("mechanisms", "pairs"):
        for n, v in res[k].items():
            print(n, {a: round(float(b), 3) for a, b in v.items()})
    print("ceiling", res["ceiling"])

    allm = {**res["mechanisms"], **res["pairs"]}
    top = max((n for n in allm if n != flat), key=lambda n: allm[n]["ev"])
    v1, v2 = np.array(out[top])[:, 1], np.array(out[flat])[:, 1]
    res["top_vs_flat"] = float((v1 > v2).mean())
    if " + " in top:
        u, v = top.split(" + ")
        S = (lib[u][1][:, None] + lib[v][1][None]).reshape(-1, 55)
    else:
        S = lib[top][1]
    predicted = S[choose(S, beta)]
    res["top"] = dict(name=top, r=scores(predicted, beta)[0], ev=scores(predicted, beta)[1], cv=allm[top]["ev"],
                      pairs={n: dict(pred=x_, beta=y_) for n, x_, y_ in zip(names, predicted, beta)})
    print(res["top"]["name"], {k: res["top"]["pairs"][k] for k in ("SMN-THA", "FPN-THA", "VIS-VIS")})

    def mat(v):
        M = np.full((10, 10), np.nan)
        M[IU] = v
        return np.where(np.isnan(M), M.T, M)

    fig, ax = plt.subplots(2, 3, figsize=(7.8, 5.2), constrained_layout=True)
    a = ax[0, 0]
    o = F[B].mean(0)[U]
    a.hexbin(C.fisher(base[U]), o, gridsize=40, cmap=s.SEQ, mincnt=1, linewidths=0.1)
    a.set(xlabel="Model connectivity (z)", ylabel="Held-out controls (z)")
    s.panel(a, "a", f"Healthy fit, r = {res['fit']['test']:.2f}")
    for a, M, l, ti in ((ax[0, 1], mat(beta), "b", "Measured change"), (ax[0, 2], mat(predicted), "c", "Best model")):
        im = a.imshow(M, cmap=s.DIVERGING, vmin=-0.16, vmax=0.16)
        a.set_xticks(range(10), C.BLOCKS, rotation=90, fontsize=6.5)
        a.set_yticks(range(10), C.BLOCKS, fontsize=6.5)
        a.grid(False)
        s.panel(a, l, ti)
    Q = mat(q)
    for i, j in zip(*np.where(Q < .05)):
        ax[0, 1].text(j, i, "·", ha="center", va="center", fontsize=9, fontweight="bold")
    fig.colorbar(im, ax=ax[0, 2], shrink=0.8, label="Δz")
    gs = ax[1, 0].get_gridspec()
    for q_ in ax[1, :2]:
        q_.remove()
    a = fig.add_subplot(gs[1, :2])
    rows = [(n, v["ev"]) for n, v in res["mechanisms"].items()]
    rows.sort(key=lambda r: r[1])
    a.barh(range(len(rows)), [max(v, -0.3) for _, v in rows], color=[s.TREATED if n == top else s.MUTED if n == flat else s.HEALTHY for n, _ in rows], height=0.65)
    a.axvline(res["ceiling"]["ev"], color=s.INK, ls="--", lw=0.9)
    a.text(res["ceiling"]["ev"], -0.95, "other half of the data ", fontsize=6.5, va="center", ha="right")
    a.set_yticks(range(len(rows)), [n for n, _ in rows], fontsize=6.3)
    a.set_xlabel("Held-out share of the group effect explained")
    s.panel(a, "d", "Which change predicts the patients?")
    a = ax[1, 2]
    a.axline((0, 0), slope=1, color=s.MUTED, lw=0.7)
    tha = np.array(["THA" in n for n in names])
    a.scatter(predicted[~tha], beta[~tha], s=10, color=s.HEALTHY, label="other")
    a.scatter(predicted[tha], beta[tha], s=14, color=s.SCZ, label="thalamic")
    a.legend(loc="upper center", bbox_to_anchor=(0.5, -0.3), ncol=2)
    a.set(xlabel="Predicted Δz", ylabel="Measured Δz")
    s.panel(a, "e", "55 network pairs")
    s.save(fig, "sim3_wholebrain")
    s.save_results("sim3_wholebrain", res)


if __name__ == "__main__":
    main()
