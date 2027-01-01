"""Simulation 5: how well do the models predict what each network does next, and do they separate the groups?

Every model is fitted on four fifths of the subjects and forecasts the remaining fifth, 2 to 10 s ahead.
"""

import warnings

import numpy as np
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import StratifiedKFold
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler

import common as C
import sim4_markov as hmm
import style as s
import wholebrain as wb
from style import plt

LAGS = [1, 2, 3, 4, 5]
warnings.filterwarnings("ignore")


def region_runs():
    _, series, frames = C.cohort()
    return [[r for r in np.split(x, np.flatnonzero(np.diff(f) > 1) + 1)] for x, f in zip(series, frames)]


def pairs(subj, h):
    X = [r[:-h] for r in subj if len(r) > h]
    Y = [r[h:] for r in subj if len(r) > h]
    return np.vstack(X), np.vstack(Y)


def r2(Y, P):
    return 1 - ((Y - P) ** 2).sum() / (Y ** 2).sum()


def ridge(X, Y, lam):
    return np.linalg.solve(X.T @ X + lam * len(X) * np.eye(X.shape[1]), X.T @ Y)


def folds(y, seed=0):
    return list(StratifiedKFold(5, shuffle=True, random_state=seed).split(y, y))


def forecast(data, p, use_hmm, W=None, lam=0.05):
    """Held-out R2, per subject, for each model and lag."""
    names = ["Same as now", "Own past (AR)", "All networks (VAR)"] + (["Markov states (HMM)"] if use_hmm else []) + (["Connectome"] if W is not None else [])
    out = {n: np.full((len(data), len(LAGS)), np.nan) for n in names}
    for tr, te in folds(p):
        if use_hmm:
            runs = [r for i in tr for r in data[i] if len(r) >= 4]
            m = max((hmm.fit(runs, 6, sd, 50) for sd in range(3)), key=lambda q: q["ll"])
        for k, h in enumerate(LAGS):
            Z = [pairs(data[i], h) for i in tr]
            X, Y = np.vstack([a for a, _ in Z]), np.vstack([b for _, b in Z])
            a = (X * Y).sum(0) / (X ** 2).sum(0)
            B = ridge(X, Y, lam)
            if W is not None:
                D = np.stack([X.ravel(), (X @ W.T).ravel()], 1)
                c = np.linalg.lstsq(D, Y.ravel(), rcond=None)[0]
            for i in te:
                x, y = pairs(data[i], h)
                out["Same as now"][i, k] = r2(y, x)
                out["Own past (AR)"][i, k] = r2(y, x * a)
                out["All networks (VAR)"][i, k] = r2(y, x @ B)
                if W is not None:
                    out["Connectome"][i, k] = r2(y, c[0] * x + c[1] * x @ W.T)
                if use_hmm:
                    yy, P = [], []
                    Ah = np.linalg.matrix_power(m["A"], h)
                    for r in data[i]:
                        if len(r) <= h:
                            continue
                        l = hmm.loglik(r, m["mu"], m["cov"])
                        b = np.exp(l - l.max(1, keepdims=True))
                        f = np.zeros_like(b); f[0] = m["pi"] * b[0]; f[0] /= f[0].sum()
                        for t in range(1, len(r)):             # filtered, so only the past is used
                            f[t] = (f[t - 1] @ m["A"]) * b[t]; f[t] /= f[t].sum()
                        yy.append(r[h:]); P.append(f[:-h] @ Ah @ m["mu"])
                    out["Markov states (HMM)"][i, k] = r2(np.vstack(yy), np.vstack(P))
    return out


def classify(feats, y, reps=20):
    out = {}
    for n, X in feats.items():
        auc = []
        for rep in range(reps):
            pr = np.zeros(len(y))
            for tr, te in folds(y, rep):
                best = (-1, None)
                for c in (1e-4, 1e-3, 1e-2, 1e-1):
                    mk = lambda: make_pipeline(StandardScaler(), LogisticRegression(C=c, max_iter=2000, class_weight="balanced"))
                    inner = np.zeros(len(tr))
                    for a, b in folds(y[tr], 1):
                        inner[b] = mk().fit(X[tr][a], y[tr][a]).predict_proba(X[tr][b])[:, 1]
                    sc = roc_auc_score(y[tr], inner)
                    if sc > best[0]:
                        best = (sc, mk)
                        model = mk()
                pr[te] = model.fit(X[tr], y[tr]).predict_proba(X[te])[:, 1]
            auc.append(roc_auc_score(y, pr))
        out[n] = dict(auc=float(np.mean(auc)), lo=float(np.percentile(auc, 2.5)), hi=float(np.percentile(auc, 97.5)))
        print(n, out[n], flush=True)
    return out


def main():
    p = C.patients()
    net, reg = hmm.signals(), region_runs()
    F1 = forecast(net, p, True)
    F2 = forecast(reg, p, False, W=wb.sc_norm())
    res = dict(network={k: v.mean(0).tolist() for k, v in F1.items()}, region={k: v.mean(0).tolist() for k, v in F2.items()})
    best = np.column_stack([F1["All networks (VAR)"][:, 0], F2["All networks (VAR)"][:, 0]])
    b, t, pu, _ = C.permutation_p(best)
    res["group"] = dict(net_control=best[~p, 0].mean(), net_patient=best[p, 0].mean(), net_p=pu[0], reg_control=best[~p, 1].mean(), reg_patient=best[p, 1].mean(), reg_p=pu[1])
    gain = F2["All networks (VAR)"][:, 0] - F2["Own past (AR)"][:, 0]
    res["var_beats_ar"] = float((gain > 0).mean())
    gs = F2["Connectome"][:, 0] - F2["Own past (AR)"][:, 0]
    res["connectome_beats_ar"] = float((gs > 0).mean())
    print(res, flush=True)

    sub = C.cohort()[0]
    Z = C.fisher(C.subject_fc())
    iu, iu10 = np.triu_indices(114, 1), np.triu_indices(10)
    BM = C.block_matrix(Z * (1 - np.eye(114)))[:, iu10[0], iu10[1]]
    runs = [r for q in net for r in q if len(r) >= 4]
    m = max((hmm.fit(runs, 6, sd) for sd in range(6)), key=lambda q: q["ll"])
    st = [hmm.subject_stats([r for r in q if len(r) >= 4], m) for q in net]
    H = np.column_stack([np.array([a for a, _ in st]), np.array([a.ravel() for _, a in st])])
    Bs = np.array([ridge(*pairs(q, 1), 0.1).ravel() for q in net])
    feats = {"Age, sex, motion": np.column_stack([sub["age"], sub["sex"] == "Male", sub["fd"], sub["frames"]]).astype(float),
             "Markov-state features": H, "Linear dynamics (VAR)": Bs, "10-network connectivity": BM, "All 6,441 connections": Z[:, iu[0], iu[1]]}
    res["auc"] = classify(feats, p.astype(int))

    fig, ax = plt.subplots(1, 3, figsize=(7.8, 2.7), constrained_layout=True)
    col = {"Own past (AR)": s.MUTED, "All networks (VAR)": s.HEALTHY, "Markov states (HMM)": s.SCZ, "Connectome": s.TREATED}
    for a, F, l, ti in ((ax[0], F1, "a", "Ten networks"), (ax[1], F2, "b", "114 regions")):
        for n, c in col.items():
            if n in F:
                a.plot(np.array(LAGS) * 2, F[n].mean(0), "-o", color=c, ms=3.5, label=n)
        a.axhline(0, color=s.INK_2, lw=0.6)
        a.set(xlabel="Forecast horizon (s)", ylabel="Held-out R²")
        a.legend(fontsize=6.5)
        s.panel(a, l, ti)
    a = ax[2]
    for i, (n, v) in enumerate(res["auc"].items()):
        a.barh(i, v["auc"] - 0.5, left=0.5, color=s.MUTED if i == 0 else s.HEALTHY, height=0.55, xerr=[[v["auc"] - v["lo"]], [v["hi"] - v["auc"]]], error_kw=dict(lw=.7))
    a.set_yticks(range(len(feats)), list(feats), fontsize=6.5); a.set_xlim(0.5, 0.9); a.set_xlabel("AUC, patients vs controls")
    s.panel(a, "c", "Telling the groups apart")
    s.save(fig, "sim5_forecast"); s.save_results("sim5_forecast", res)


if __name__ == "__main__":
    main()
