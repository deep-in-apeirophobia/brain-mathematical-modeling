"""Latent-choice models for feedback from a probabilistic selection task.

The public events give the cue pair and win/loss but not the button press. The published
schedule (.8/.2, .7/.3, .6/.4) links them: P(win) = p if the better item was chosen, else 1-p.
Each function returns P(win) for every trial, predicted from EARLIER feedback only, for every
point of a fixed parameter grid. Everything downstream just reweights the grid.

outcome codes: 1 win, 0 loss, -1 feedback trigger missing, -2 no response.
"""
import itertools

import numba as nb
import numpy as np

P_BEST = np.array([0.8, 0.7, 0.6])  # AB, CD, EF


def grid_rl():
    """(alpha_win, alpha_loss, beta, kappa). kappa: logit bonus for the last item chosen in that pair."""
    kappas = [-1.5, -0.75, 0, 0.75, 1.5, 3]
    g = [(a, a, b, k) for a, b, k in itertools.product([.01, .03, .08, .2, .4, .7], [.5, 1, 2, 4, 8, 16], kappas)]
    return np.array(g + [(0, 0, 0, k) for k in kappas], float)


def grid_asym():
    a = [.01, .05, .15, .4, .7]
    return np.array([(w, l, b, 0) for w, l, b in itertools.product(a, a, [1, 2, 4, 8, 16])], float)


def grid_practice():
    """Accuracy logit = s_pair * (b0 + b1 log((n+1)/10)); never looks at feedback."""
    return np.array([(b0, b1, s) for b0, b1, s in itertools.product(
        [-1, -.5, 0, .5, 1, 1.5, 2, 3, 4], [-.5, 0, .25, .5, 1, 2], [0, 1])], float)


def predict_practice(pair, pres, grid):
    b0, b1, s = grid.T[:, :, None]
    scale = np.where(s == 1, (2 * P_BEST[pair] - 1) / .6, 1)
    acc = 1 / (1 + np.exp(-scale * (b0 + b1 * np.log((pres + 1) / 10))))
    return 1 - P_BEST[pair] + (2 * P_BEST[pair] - 1) * acc


@nb.njit(parallel=True, cache=True)
def predict_rl(pair, outcome, grid, n_part, seed):
    """Particle filter over the unseen choices. Returns (P(win), P(better item)), grid x trials."""
    n_g, n_t = len(grid), len(pair)
    pwin, pacc = np.empty((n_g, n_t)), np.empty((n_g, n_t))
    for g in nb.prange(n_g):
        np.random.seed(seed + g)
        aw, al, beta, kappa = grid[g]
        q = np.full((3, n_part, 2), .5)
        last = np.zeros((3, n_part))
        q_new, last_new = np.empty((n_part, 2)), np.empty(n_part)
        c, w = np.empty(n_part), np.empty(n_part)
        for t in range(n_t):
            j, r = pair[t], outcome[t]
            p = P_BEST[j]
            acc = 0.
            for i in range(n_part):
                c[i] = 1 / (1 + np.exp(-beta * (q[j, i, 0] - q[j, i, 1]) - kappa * last[j, i]))
                acc += c[i]
            acc /= n_part
            pacc[g, t] = acc
            pwin[g, t] = 1 - p + (2 * p - 1) * acc
            if r == -2:
                continue
            tot = 0.
            for i in range(n_part):
                win = 1 - p + (2 * p - 1) * c[i]
                w[i] = 1. if r == -1 else (win if r == 1 else 1 - win)
                tot += w[i]
            # Systematic resampling, then draw the choice given the observed feedback.
            u, cum, i = np.random.random(), w[0] / tot * n_part, 0
            for k in range(n_part):
                while u + k > cum and i < n_part - 1:
                    i += 1
                    cum += w[i] / tot * n_part
                if r == -1:
                    post = c[i]
                else:
                    a, b = (p, 1 - p) if r == 1 else (1 - p, p)
                    post = c[i] * a / (c[i] * a + (1 - c[i]) * b)
                best = np.random.random() < post
                rr = r if r >= 0 else int(np.random.random() < (p if best else 1 - p))
                x = 0 if best else 1
                q_new[k, 0], q_new[k, 1] = q[j, i, 0], q[j, i, 1]
                q_new[k, x] += (aw if rr == 1 else al) * (rr - q_new[k, x])
                last_new[k] = 1 if best else -1
            q[j], last[j] = q_new, last_new
    return pwin, pacc


@nb.njit(cache=True)
def choice_probs(pair, choice, outcome, grid):
    """P(better item) per grid point when choices ARE observed (benchmark for simulated data)."""
    out = np.empty((len(grid), len(pair)))
    for g in range(len(grid)):
        aw, al, beta, kappa = grid[g]
        q, last = np.full((3, 2), .5), np.zeros(3)
        for t in range(len(pair)):
            j = pair[t]
            out[g, t] = 1 / (1 + np.exp(-beta * (q[j, 0] - q[j, 1]) - kappa * last[j]))
            if outcome[t] == -2:
                continue
            x = 1 - choice[t]
            q[j, x] += (aw if outcome[t] == 1 else al) * (outcome[t] - q[j, x])
            last[j] = 2 * choice[t] - 1
    return out


def simulate(pair, no_resp, rng, params=None, practice=None, pres=None):
    """One simulated participant; params = (aw, al, beta, kappa) or practice = (b0, b1)."""
    q, last = np.full((3, 2), .5), np.zeros(3)
    choice, outcome = np.zeros(len(pair), int), np.full(len(pair), -2)
    for t, j in enumerate(pair):
        if no_resp[t]:
            continue
        if practice is None:
            z = params[2] * (q[j, 0] - q[j, 1]) + params[3] * last[j]
        else:
            z = (2 * P_BEST[j] - 1) / .6 * (practice[0] + practice[1] * np.log((pres[t] + 1) / 10))
        choice[t] = rng.random() < 1 / (1 + np.exp(-z))
        outcome[t] = rng.random() < (P_BEST[j] if choice[t] else 1 - P_BEST[j])
        if practice is None:
            x = 1 - choice[t]
            q[j, x] += params[0 if outcome[t] else 1] * (outcome[t] - q[j, x])
            last[j] = 2 * choice[t] - 1
    return choice, outcome


def loglik(p, y):
    """Cumulative log-likelihood BEFORE each trial and per-trial terms; unscored trials add zero."""
    ll = np.where(y == 1, np.log(p), np.where(y == 0, np.log1p(-p), 0))
    return np.cumsum(ll, 1) - ll, ll.sum(1)


def em_weights(total_ll, n_iter=300, smooth=1.0):
    """Population distribution over grid points; `smooth` pseudo-participants spread evenly."""
    lik = np.exp(total_ll - total_ll.max(1, keepdims=True))
    w = np.full(lik.shape[1], 1 / lik.shape[1])
    for _ in range(n_iter):
        r = lik * w
        r /= r.sum(1, keepdims=True)
        w = (r.sum(0) + smooth / len(w)) / (len(lik) + smooth)
    return w


def mixture_predict(p, before, w):
    """One-step-ahead prediction for a new person with population prior w."""
    a = before + np.log(w)[:, None]
    a = np.exp(a - a.max(0))
    return (a * p).sum(0) / a.sum(0)
