"""Check the particle filter against brute-force summation over every choice sequence."""
import itertools

import numpy as np

from latent_rl import P_BEST, choice_probs, predict_rl


def exact_loglik(pair, y, g):
    """Sums over unseen choices, and over unseen feedback where y == -1."""
    total, gaps = 0., np.flatnonzero(y == -1)
    for fill in itertools.product([0, 1], repeat=len(gaps)):
        r = y.copy()
        r[gaps] = fill
        for ch in itertools.product([0, 1], repeat=len(pair)):
            ch = np.array(ch)
            pc = choice_probs(pair, ch, r, g[None])[0]
            pw = np.where(ch == 1, P_BEST[pair], 1 - P_BEST[pair])
            total += np.prod(np.where(ch == 1, pc, 1 - pc) * np.where(r == 1, pw, 1 - pw))
    return np.log(total)


def test_matches_enumeration():
    pair = np.array([0, 0, 1, 0, 0, 1, 0, 0, 0, 1])
    y = np.array([1, 0, 1, 1, -1, 0, 1, 1, 0, 1])
    for g in ([.3, .3, 4, 0], [.3, .3, 4, 1.5], [.7, .1, 8, -.75], [0, 0, 0, 3]):
        g = np.array(g, float)
        p = predict_rl(pair, y, g[None], 200_000, 1)[0][0]
        pf = np.where(y == 1, np.log(p), np.where(y == 0, np.log1p(-p), 0)).sum()
        assert abs(pf - exact_loglik(pair, y, g)) < .005


if __name__ == "__main__":
    test_matches_enumeration()
    print("ok: particle filter matches exact enumeration")
