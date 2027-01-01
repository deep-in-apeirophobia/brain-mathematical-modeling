"""Simulation 4: hidden Markov model of network activity in patients and controls.

Observations are the activity of ten networks, globally centred. One set of K Gaussian states is fitted to everyone, so
states mean the same in both groups. Each subject then gets an own transition matrix. Motion, age and sex are regressed
out of every comparison, and K is checked between 4 and 8.
"""

import numpy as np

import common as C
import style as s
from style import plt


def signals():
    """Per subject: list of runs of consecutive frames, each (frames x 10). Scrubbed frames split the runs."""
    block = C.connectome()["block"]
    P = np.array([block == b for b in C.BLOCKS]).astype(float)
    P /= P.sum(1, keepdims=True)
    _, series, frames = C.cohort()
    out = []
    for x, f in zip(series, frames):
        y = x @ P.T
        y = y - y.mean(1, keepdims=True)
        y = (y - y.mean(0)) / y.std(0)
        out.append([r for r in np.split(y, np.flatnonzero(np.diff(f) > 1) + 1)])
    return out


def loglik(x, mu, cov):
    d = x[:, None] - mu
    L = np.linalg.cholesky(cov)
    z = np.stack([np.linalg.solve(L[k], d[:, k].T) for k in range(len(mu))])
    return (-0.5 * (z ** 2).sum(1) - np.log(np.diagonal(L, axis1=1, axis2=2)).sum(1)[:, None] - 0.5 * x.shape[1] * np.log(2 * np.pi)).T


def forward_backward(l, A, pi):
    b = np.exp(l - l.max(1, keepdims=True))
    T, K = b.shape
    a, g, c = np.zeros((T, K)), np.ones((T, K)), np.zeros(T)
    a[0] = pi * b[0]
    c[0] = a[0].sum(); a[0] /= c[0]
    for t in range(1, T):
        a[t] = (a[t - 1] @ A) * b[t]
        c[t] = a[t].sum(); a[t] /= c[t]
    for t in range(T - 2, -1, -1):
        g[t] = A @ (b[t + 1] * g[t + 1]) / c[t + 1]
    xi = np.einsum("ti,ij,tj->ij", a[:-1], A, b[1:] * g[1:] / c[1:, None]) if T > 1 else np.zeros((K, K))
    return a * g, xi, (np.log(c) + l.max(1)).sum()


def fit(runs, K, seed, iters=80):
    X = np.vstack(runs)
    rng = np.random.default_rng(seed)
    mu = X[rng.choice(len(X), K, replace=False)]
    for _ in range(15):
        z = ((X[:, None] - mu) ** 2).sum(2).argmin(1)
        mu = np.array([X[z == k].mean(0) if (z == k).any() else X[rng.integers(len(X))] for k in range(K)])
    cov = np.tile(np.cov(X.T), (K, 1, 1))
    A = np.full((K, K), 0.4 / (K - 1)); np.fill_diagonal(A, 0.6)
    pi, last = np.full(K, 1 / K), -np.inf
    for _ in range(iters):
        R = [forward_backward(loglik(r, mu, cov), A, pi) for r in runs]
        ll = sum(r[2] for r in R)
        g = np.vstack([r[0] for r in R])
        n = g.sum(0)
        mu = g.T @ X / n[:, None]
        cov = np.array([(g[:, k, None] * (X - mu[k])).T @ (X - mu[k]) / n[k] for k in range(K)]) + 0.02 * np.eye(X.shape[1])
        A = sum(r[1] for r in R) + 1
        A /= A.sum(1, keepdims=True)
        pi = np.mean([r[0][0] for r in R], 0)
        if ll - last < 1e-3 * abs(ll) * 1e-2:
            break
        last = ll
    return dict(mu=mu, cov=cov, A=A, pi=pi, ll=ll)


def subject_stats(runs, m):
    K = len(m["pi"])
    occ, xi = np.zeros(K), np.zeros((K, K))
    for r in runs:
        g, x, _ = forward_backward(loglik(r, m["mu"], m["cov"]), m["A"], m["pi"])
        occ += g.sum(0)
        xi += x
    A = xi + 2 * m["A"]                     # shrink towards the group matrix (two pseudo-frames per row)
    A /= A.sum(1, keepdims=True)
    return occ / occ.sum(), A


def stationary(A):
    w, v = np.linalg.eig(A.T)
    x = np.abs(np.real(v[:, np.argmax(np.real(w))]))
    return x / x.sum()


def analyse(data, K, seeds=8):
    runs = [r for subj in data for r in subj if len(r) >= 4]
    m = max((fit(runs, K, sd) for sd in range(seeds)), key=lambda q: q["ll"])
    o = np.argsort(-m["mu"][:, C.BLOCKS.index("DMN")])
    m.update(mu=m["mu"][o], cov=m["cov"][o], A=m["A"][np.ix_(o, o)], pi=m["pi"][o])
    st = [subject_stats([r for r in subj if len(r) >= 4], m) for subj in data]
    occ, A = np.array([x[0] for x in st]), np.array([x[1] for x in st])
    stay = np.diagonal(A, axis1=1, axis2=2)
    ent = -(occ * (A * np.log(A)).sum(2)).sum(1) / np.log(2)
    Y = np.column_stack([occ, stay, ent])
    b, t, pu, pm = C.permutation_p(Y, 5000)
    return m, occ, A, ent, dict(beta=b, t=t, p=pu, q=C.fdr(pu), pfwe=pm)


def main():
    data, p = signals(), C.patients()
    res = {"scan": {}}
    for K in (4, 5, 6, 7, 8):
        m, occ, A, ent, st = analyse(data, K, 8 if K == 6 else 4)
        res["scan"][K] = dict(min_q=float(st["q"].min()), n_q=int((st["q"] < .05).sum()), entropy_beta=float(st["beta"][-1]), entropy_p=float(st["p"][-1]),
                              stay_beta=float(st["beta"][K:2 * K].mean()))
        print(K, res["scan"][K], flush=True)
        if K == 6:
            keep = (m, occ, A, ent, st)
    m, occ, A, ent, st = keep
    K = 6
    Ac, Ap = A[~p].mean(0), A[p].mean(0)
    dwell = lambda M: 2.0 / (1 - np.diag(M))
    pc = stationary(Ac); pp = stationary(Ap)
    res.update(K=K, mu=m["mu"].tolist(), occ_control=occ[~p].mean(0).tolist(), occ_patient=occ[p].mean(0).tolist(), occ_t=st["t"][:K].tolist(),
               occ_p=st["p"][:K].tolist(), occ_q=st["q"][:K].tolist(), stay_t=st["t"][K:2 * K].tolist(), stay_q=st["q"][K:2 * K].tolist(),
               dwell_control=dwell(Ac).tolist(), dwell_patient=dwell(Ap).tolist(), entropy=dict(control=ent[~p].mean(), patient=ent[p].mean(), t=st["t"][-1], p=st["p"][-1]),
               stationary_err=float(max(np.abs(pc - occ[~p].mean(0)).max(), np.abs(pp - occ[p].mean(0)).max())))
    # do the rare cortex-versus-deep states explain the thalamic finding of simulation 3?
    Z = C.block_matrix(C.fisher(C.subject_fc()) * (1 - np.eye(114)))
    y = Z[:, C.BLOCKS.index("SMN"), C.BLOCKS.index("THA")]
    deep_states = np.argsort(-np.abs(m["mu"][:, C.BLOCKS.index("THA")]))[:2]
    z = occ[:, deep_states].sum(1)
    X = C.design()
    X2 = np.column_stack([X, z])
    b0, t0 = C.group_effect(y, X)
    b1, t1 = C.group_effect(y, X2)
    res["link"] = dict(states=(deep_states + 1).tolist(), r=np.corrcoef(z, y)[0, 1], r_control=np.corrcoef(z[~p], y[~p])[0, 1], r_patient=np.corrcoef(z[p], y[p])[0, 1],
                       beta_before=b0[0], t_before=t0[0], beta_after=b1[0], t_after=t1[0],
                       occ_control=z[~p].mean(), occ_patient=z[p].mean(), none_control=(z[~p] < .02).mean(), none_patient=(z[p] < .02).mean())
    print({k: v for k, v in res.items() if k != "mu"})
    top = [", ".join(("+" if v > 0 else "−") + C.BLOCKS[i] for i, v in sorted(((i, row[i]) for i in np.argsort(-np.abs(row))[:2]))) for row in m["mu"]]
    res["labels"] = top
    fig, ax = plt.subplots(2, 2, figsize=(7.4, 5.6), constrained_layout=True)
    a = ax[0, 0]
    im = a.imshow(m["mu"], cmap=s.DIVERGING, vmin=-1.3, vmax=1.3, aspect="auto")
    a.set_xticks(range(10), C.BLOCKS, rotation=90, fontsize=7); a.set_yticks(range(K), [f"S{k+1}" for k in range(K)]); a.grid(False)
    fig.colorbar(im, ax=a, shrink=0.8, label="Mean activity (SD)")
    s.panel(a, "a", "Six network states")
    a = ax[0, 1]
    y = np.arange(K)
    for off, g, col, lab in ((-.18, ~p, s.HEALTHY, "Controls"), (.18, p, s.SCZ, "Patients")):
        a.bar(y + off, occ[g].mean(0) * 100, 0.34, color=col, label=lab, yerr=occ[g].std(0) / np.sqrt(g.sum()) * 100, error_kw=dict(lw=.7))
    a.set_xticks(y, [f"S{k+1}" for k in y]); a.set_ylabel("Time in state (%)"); a.legend(loc="upper left")
    s.panel(a, "b", "Occupancy")
    a = ax[1, 0]
    D = (Ap - Ac) * 100
    v = np.abs(D).max()
    im = a.imshow(D, cmap=s.DIVERGING, vmin=-v, vmax=v)
    for i in range(K):
        for j in range(K):
            a.text(j, i, f"{Ac[i, j]*100:.0f}", ha="center", va="center", fontsize=6.5, color=s.INK)
    a.set_xticks(y, [f"S{k+1}" for k in y]); a.set_yticks(y, [f"S{k+1}" for k in y]); a.grid(False); a.set(xlabel="To", ylabel="From")
    fig.colorbar(im, ax=a, shrink=0.8, label="Patients − controls (points)")
    s.panel(a, "c", "Transitions per 2 s (numbers: controls, %)")
    a = ax[1, 1]
    for k in range(K):
        a.plot([0, 1], [dwell(Ac)[k], dwell(Ap)[k]], "-o", color=s.INK_2, lw=1)
        a.text(1.05, dwell(Ap)[k], f"S{k+1}", va="center", fontsize=7)
    a.set_xticks([0, 1], ["Controls", "Patients"]); a.set_xlim(-.2, 1.3); a.set_ylabel("Mean dwell time (s)")
    s.panel(a, "d", "Dwell time, 1/(1 − stay) × 2 s")
    s.save(fig, "sim4_markov"); s.save_results("sim4_markov", res)


if __name__ == "__main__":
    main()
