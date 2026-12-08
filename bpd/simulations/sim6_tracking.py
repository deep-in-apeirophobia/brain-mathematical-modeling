"""Simulation 6: tracking circuit states over two years. Resting scans every 3 days along the reference
course, windowed coupling of six edges, and a three-state Gaussian hidden Markov model fitted without labels."""

from itertools import permutations

import numpy as np

import common
import model_b as mb
import style

EVERY = 3.0          # days between scans
SECONDS = 510.0      # 8-minute scan plus 30 s that are discarded
TR = 2.0
WIN, STEP = 30, 10   # window and step in TRs (60 s and 20 s)
NOISE = 0.5          # measurement noise SD as a fraction of each session's BOLD SD
EDGES = [("Hub", "VS"), ("Hub", "Amy"), ("Hub", "SG"), ("SG", "Amy"), ("VS", "VTA"), ("AI", "Hub")]
K = 3


# ------------------------------------------------------------------ Gaussian HMM (full covariance)
def log_gauss(X, mu, cov):
    d = X.shape[1]
    out = np.empty((X.shape[0], len(mu)))
    for k in range(len(mu)):
        L = np.linalg.cholesky(cov[k])
        z = np.linalg.solve(L, (X - mu[k]).T)
        out[:, k] = -0.5 * (z ** 2).sum(0) - np.log(np.diag(L)).sum() - 0.5 * d * np.log(2 * np.pi)
    return out


def forward_backward(logb, logA, logpi):
    T, k = logb.shape
    la = np.empty((T, k))
    lb = np.zeros((T, k))
    la[0] = logpi + logb[0]
    for t in range(1, T):
        la[t] = logb[t] + np.logaddexp.reduce(la[t - 1][:, None] + logA, axis=0)
    for t in range(T - 2, -1, -1):
        lb[t] = np.logaddexp.reduce(logA + logb[t + 1] + lb[t + 1], axis=1)
    ll = np.logaddexp.reduce(la[-1])
    gamma = np.exp(la + lb - ll)
    xi = np.zeros((k, k))
    for t in range(T - 1):
        xi += np.exp(la[t][:, None] + logA + logb[t + 1] + lb[t + 1] - ll)
    return gamma, xi, ll


def fit_hmm(seqs, k=K, iters=100, restarts=10, seed=0):
    rng = np.random.default_rng(seed)
    X = np.concatenate(seqs)
    d = X.shape[1]
    best = None
    for _ in range(restarts):
        mu = X[rng.choice(len(X), k, replace=False)]
        cov = np.array([np.cov(X.T) + 1e-3 * np.eye(d)] * k)
        A = np.full((k, k), 0.1 / (k - 1))
        np.fill_diagonal(A, 0.9)
        pi = np.full(k, 1 / k)
        prev = -np.inf
        for _ in range(iters):
            G, Xi, P0, total = [], np.zeros((k, k)), np.zeros(k), 0.0
            for s in seqs:
                g, xi, ll = forward_backward(log_gauss(s, mu, cov), np.log(A), np.log(pi))
                G.append(g)
                Xi += xi
                P0 += g[0]
                total += ll
            g = np.concatenate(G)
            w = g.sum(0)
            mu = (g.T @ X) / w[:, None]
            cov = np.array([((X - mu[j]).T * g[:, j]) @ (X - mu[j]) / w[j] + 1e-4 * np.eye(d) for j in range(k)])
            A = Xi / Xi.sum(1, keepdims=True)
            pi = (P0 + 1e-6) / (P0 + 1e-6).sum()
            if total - prev < 1e-4 * abs(total):
                break
            prev = total
        if best is None or total > best[0]:
            best = (total, mu, cov, A, pi)
    _, mu, cov, A, pi = best
    paths = [forward_backward(log_gauss(s, mu, cov), np.log(A), np.log(pi))[0].argmax(1) for s in seqs]
    return mu, cov, A, paths


# ------------------------------------------------------------------ simulation
def main():
    c = common.reference_course()
    days = np.arange(0.0, c["t"][-1], EVERY)
    idx = np.searchsorted(c["t"], days)
    m, s, label = c["m"][idx], c["s"][idx], c["state"][idx]
    rates = mb.run_fast(mb.BD, m, s, SECONDS, sigma=common.SCAN_SIGMA, seed=600)
    y = mb.bold(rates, tr=TR)[int(30 / TR):]
    rng = np.random.default_rng(601)
    y = y + NOISE * y.std(0, keepdims=True) * rng.standard_normal(y.shape)
    ri = mb.REGIONS.index
    seqs = []
    for b in range(y.shape[1]):
        feats = []
        for start in range(0, y.shape[0] - WIN + 1, STEP):
            C = np.corrcoef(y[start:start + WIN, b, :].T)
            feats.append([np.arctanh(np.clip(C[ri(a), ri(bb)], -0.999, 0.999)) for a, bb in EDGES])
        seqs.append(np.array(feats))
    mu, cov, A, paths = fit_hmm(seqs)

    # name HMM states by the clinical labels they best match (window level)
    win_label = np.concatenate([np.full(len(p), label[b]) for b, p in enumerate(paths)])
    win_state = np.concatenate(paths)
    best = max(permutations(range(K)), key=lambda perm: np.mean(np.array(perm)[win_state] == win_label))
    perm = np.array(best)  # HMM state -> clinical label
    names = {0: "Balanced", 1: "Reward-captured", 2: "sgACC-dominant"}
    share = np.array([[np.mean(perm[p] == k) for k in range(K)] for p in paths])  # session x mapped state
    session_pred = share.argmax(1)
    acc = float(np.mean(session_pred == label))
    chance = float(max(np.mean(label == k) for k in range(K)))
    by_label = {mb.STATE_NAMES[k]: share[label == k].mean(0).tolist() for k in range(K)}
    centroids = {names[perm[j]]: dict(zip([f"{a}-{b}" for a, b in EDGES], mu[j].tolist())) for j in range(K)}

    # lead: state shares in sessions before each onset
    ep = mb.episodes(c["state"], c["dt"])
    prev_state = {e[1]: c["state"][max(int(round(e[1] / c["dt"])) - 1, 0)] for e in ep}
    lead = {}
    for kind, col in ((1, 1), (2, 2)):
        onsets = [e[1] for e in ep if e[0] == kind]
        bins = []
        for lo, hi in ((0, 3), (3, 6), (6, 9), (9, 12)):
            vals = [share[b, col] for b, d in enumerate(days) for o in onsets if lo < o - d <= hi]
            bins.append(float(np.mean(vals)) if vals else None)
        lead[mb.STATE_NAMES[kind]] = {"bins": bins, "n_onsets": len(onsets),
                                      "from": {mb.STATE_NAMES[k]: sum(1 for o in onsets if prev_state[o] == k)
                                               for k in range(K)}}
    near = np.zeros(len(days), bool)
    for e in ep:
        near |= (e[1] - days > 0) & (e[1] - days <= 12)
    base = (label == 0) & ~near
    baseline = {"reward": float(share[base, 1].mean()), "sgacc": float(share[base, 2].mean())}

    data = {"sessions": int(len(days)), "windows": int(sum(len(p) for p in paths)), "noise": NOISE,
            "accuracy": acc, "chance": chance,
            "label_counts": {mb.STATE_NAMES[k]: int(np.sum(label == k)) for k in range(K)},
            "confusion": [[float(np.mean(session_pred[label == k] == j)) for j in range(K)] for k in range(K)],
            "share_by_label": by_label, "centroids": centroids, "lead": lead, "baseline": baseline,
            "days": days.tolist(), "label": label.tolist(), "pred": session_pred.tolist(),
            "share": share.tolist(), "mood": c["mood"][idx].tolist(),
            "transitions": A.tolist()}
    style.save_results("sim6_tracking", data)
    figure(data)


def figure(d):
    plt = style.plt
    fig = plt.figure(figsize=(7.2, 4.8))
    gsp = fig.add_gridspec(2, 3, height_ratios=[1, 1.1])
    a = fig.add_subplot(gsp[0, :])
    days = np.array(d["days"])
    share = np.array(d["share"])
    a.stackplot(days, share[:, 0], share[:, 1], share[:, 2], colors=[style.AQUA, style.BD, style.EXTRA],
                alpha=0.85, labels=["Balanced", "Reward-captured", "sgACC-dominant"], lw=0)
    lab = np.array(d["label"])
    for k, name in ((1, "manic"), (2, "depressed")):
        a.scatter(days[lab == k], np.full((lab == k).sum(), 1.04), s=4, color=style.STATE[name], clip_on=False)
    a.set_ylim(0, 1)
    a.set_xlim(days[0], days[-1])
    a.set_ylabel("share of windows")
    a.set_xlabel("day (dots above: clinical state of the session)")
    a.legend(loc="upper center", ncol=3, bbox_to_anchor=(0.5, -0.32), fontsize=7)
    style.panel_label(a, "a", "HMM states over two years")

    a = fig.add_subplot(gsp[1, 0])
    order = ["Balanced", "Reward-captured", "sgACC-dominant"]
    edges = list(d["centroids"][order[0]])
    M = np.array([[d["centroids"][o][e] for e in edges] for o in order])
    im = a.imshow(M, cmap=style.DIVERGING, vmin=-1.5, vmax=1.5, aspect="auto")
    a.set_yticks(range(3), ["Bal.", "Rew.", "sgACC"])
    a.set_xticks(range(len(edges)), [e.replace("Hub", "H").replace("Amy", "A").replace("SG", "S") for e in edges],
                 rotation=45, fontsize=6.5)
    a.grid(False)
    fig.colorbar(im, ax=a, fraction=0.05, label="Fisher z")
    style.panel_label(a, "b", "State centroids")

    a = fig.add_subplot(gsp[1, 1])
    C = np.array(d["confusion"])
    a.imshow(C, cmap="Greys", vmin=0, vmax=1)
    for i in range(3):
        for j in range(3):
            a.text(j, i, f"{100 * C[i, j]:.0f}", ha="center", va="center", fontsize=7,
                   color="white" if C[i, j] > 0.5 else style.INK)
    a.set_xticks(range(3), ["Bal.", "Rew.", "sgACC"], fontsize=6.5)
    a.set_yticks(range(3), ["euth.", "manic", "depr."], fontsize=6.5)
    a.set_xlabel("HMM (session majority)")
    a.grid(False)
    style.panel_label(a, "c", "Sessions (%)")

    a = fig.add_subplot(gsp[1, 2])
    x = np.array([1.5, 4.5, 7.5, 10.5])
    for kind, col, base in (("manic", style.BD, "reward"), ("depressed", style.EXTRA, "sgacc")):
        v = [np.nan if b is None else 100 * b for b in d["lead"][kind]["bins"]]
        lbl = "reward-captured before mania" if kind == "manic" else "sgACC-dominant before depression"
        a.plot(-x, v, marker="o", ms=3, color=col, label=lbl)
        a.axhline(100 * d["baseline"][base], color=col, lw=0.7, ls=":")
    a.set_xlabel("days before onset")
    a.set_ylabel("% of windows")
    a.legend(loc="upper left", fontsize=6)
    style.panel_label(a, "d", "Before onset")
    fig.tight_layout()
    style.save(fig, "sim6_tracking")


if __name__ == "__main__":
    main()
