"""Held-out reward benchmark for ds005356. Run one stage at a time:

  python benchmark.py feedback  DATA OUT     latent-choice models of feedback, symptom associations
  python benchmark.py latency   DATA OUT     cue-to-feedback latency models
  python benchmark.py recovery  DATA OUT K   simulation K (independent seeds; can run in parallel)
  python benchmark.py asymmetry DATA OUT K   K=0 real data, K>0 simulations, for win/loss learning rates
  python benchmark.py merge     DATA OUT     writes results.json next to this script

DATA is the directory made by fetch.py. OUT holds stage files with aggregates only.
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

import latent_rl as m

PAIRS = {"AB": 0, "BA": 0, "CD": 1, "DC": 1, "EF": 2, "FE": 2}
SEED, FOLDS, BOOT, PARTICLES, MIN_TRIALS = 20270101, 10, 5000, 128, 120
MAX_LAT = 4.6  # 4 s response limit + 0.5 s jitter + slack


# ---------- data ----------
def load(data):
    trials, audit = [], dict(event_files=0, split_trigger_win_to_loss=0, response_side_events=0,
                             cue_without_usable_feedback=0, no_response=0, feedback_without_cue=0)
    for f in sorted((Path(data) / "events").glob("*.tsv")):
        d = pd.read_csv(f, sep="\t", encoding="utf-8-sig").sort_values("sample")
        d = d[d.trial_type.str.match("cue/|FB/|response/")]
        kind, t = d.trial_type.tolist(), d.onset.tolist()
        audit["event_files"] += 1
        audit["response_side_events"] += sum(k.startswith("response/") and k != "response/no_response" for k in kind)
        # Codes are sums of trigger lines: 8 then 9 one ms later is a loss whose lines rose unevenly.
        keep = []
        for i, k in enumerate(kind):
            if k == "FB/win" and i + 1 < len(kind) and kind[i + 1] == "FB/loss" and t[i + 1] - t[i] < .01:
                audit["split_trigger_win_to_loss"] += 1
                continue
            keep.append((k, t[i]))
        for i, (k, on) in enumerate(keep):
            nxt, tn = keep[i + 1] if i + 1 < len(keep) else ("end", on)
            if k in ("FB/win", "FB/loss") and (i == 0 or not keep[i - 1][0].startswith("cue/")):
                audit["feedback_without_cue"] += 1
            if not k.startswith("cue/"):
                continue
            lat, y = np.nan, -1
            if nxt in ("FB/win", "FB/loss") and tn - on <= MAX_LAT:
                lat, y = tn - on, int(nxt == "FB/win")
            elif nxt == "response/no_response":
                y = -2
                audit["no_response"] += 1
            else:
                audit["cue_without_usable_feedback"] += 1
            trials.append((f.name.split("_")[0].removeprefix("sub-"), on, k[4:], PAIRS[k[4:]], y, lat))
    d = pd.DataFrame(trials, columns="id onset cue pair y lat".split())
    d["pres"] = d.groupby(["id", "pair"]).cumcount()
    usable = (d.y >= 0).groupby(d.id).sum()
    audit["cues"], audit["usable_feedback_trials"] = len(d), int(usable.sum())
    audit["excluded_fewer_than_120_trials"] = int((usable < MIN_TRIALS).sum())
    d = d[d.id.map(usable) >= MIN_TRIALS].reset_index(drop=True)
    q = pd.read_excel(Path(data) / "questionnaires.xlsx")
    q.columns = q.columns.str.strip()
    q.index = "M871" + q.URSI.astype(str).str.zfill(5)
    audit["workbook_rows"] = len(q)
    audit["workbook_rows_without_events"] = int((~q.index.isin(usable.index)).sum())
    q = q.loc[d.id.unique()]
    audit["analysed"] = {"n": len(q), "MDD": int((q.Group == "MDD").sum()), "CTL": int((q.Group == "CTL").sum()),
                         "feedback_trials": int((d.y >= 0).sum())}
    return d, q, audit


def folds(groups, rng):
    """Group-stratified participant folds."""
    f = np.empty(len(groups), int)
    for g in np.unique(groups):
        i = rng.permutation(np.flatnonzero(groups == g))
        f[i] = np.arange(len(i)) % FOLDS
    return f


def boot(x, rng, stat=np.mean):
    """Point estimate and 95% percentile interval, resampling participants."""
    x = np.asarray(x, float)
    b = [stat(x[rng.integers(len(x), size=len(x))]) for _ in range(BOOT)]
    return [round(float(v), 5) for v in (stat(x), *np.percentile(b, [2.5, 97.5]))]


# ---------- feedback ----------
RL, ASYM, PRAC = m.grid_rl(), m.grid_asym(), m.grid_practice()
STATIC = np.linspace(.02, .98, 25)
# Every family is a subset of grid points, so all are fitted and scored identically.
FAMILIES = {
    "static_accuracy": ("static", slice(None)),
    "practice_curve": ("practice", slice(None)),
    "perseveration_only": ("rl", RL[:, 2] == 0),
    "rl": ("rl", RL[:, 3] == 0),
    "rl_plus_perseveration": ("rl", slice(None)),
    "rl_win_loss_rates": ("asym", slice(None)),
}


def all_predictions(subj, n_part=PARTICLES, seed=SEED, only=None):
    """subj: list of (pair, pres, y). Returns {grid: [P(win) array per person]} and P(better item)."""
    need = {FAMILIES[f][0] for f in (only or FAMILIES)}
    P, A = {k: [] for k in need}, []
    for i, (pair, pres, y) in enumerate(subj):
        if "static" in need:
            P["static"].append(1 - m.P_BEST[pair] + (2 * m.P_BEST[pair] - 1) * STATIC[:, None])
        if "practice" in need:
            P["practice"].append(m.predict_practice(pair, pres, PRAC))
        if "rl" in need:
            pw, acc = m.predict_rl(pair, y, RL, n_part, seed + 1000 * i)
            P["rl"].append(pw)
            A.append(acc)
        if "asym" in need:
            P["asym"].append(m.predict_rl(pair, y, ASYM, n_part, seed + 1000 * i + 500)[0])
    return P, A


def cross_validate(P, ys, fold, only=None):
    """Mean held-out log loss per person and family, plus the predictions."""
    loss, pred, totals = {}, {}, {}
    for name in only or FAMILIES:
        key, sub = FAMILIES[name]
        ps = [p[sub] for p in P[key]]
        before, total = zip(*(m.loglik(p, y) for p, y in zip(ps, ys)))
        total = np.array(total)
        pred[name] = [None] * len(ys)
        for f in np.unique(fold):
            w = m.em_weights(total[fold != f])
            for i in np.flatnonzero(fold == f):
                pred[name][i] = m.mixture_predict(ps[i], before[i], w)
        loss[name] = np.array([person_loss(p, y) for p, y in zip(pred[name], ys)])
        totals[name] = total
    return loss, pred, totals


def person_loss(p, y, mask=True):
    ok = (y >= 0) & mask
    return -np.mean(np.where(y[ok] == 1, np.log(p[ok]), np.log1p(-p[ok])))


def holm(p):
    p = np.asarray(p)
    o, out = np.argsort(p), np.empty(len(p))
    out[o] = np.minimum(1, np.maximum.accumulate(p[o] * (len(p) - np.arange(len(p)))))
    return out


def feedback(data):
    d, q, audit = load(data)
    rng = np.random.default_rng(SEED)
    S = [(g.pair.values, g.pres.values, g.y.values) for _, g in d.groupby("id", sort=False)]
    ys = [s[2] for s in S]
    grp = q.Group.values
    fold = folds(grp, rng)
    P, A = all_predictions(S)
    loss, pred, totals = cross_validate(P, ys, fold)
    # Pair-only baseline: one win rate per pair from training people, no knowledge of the schedule.
    wins = np.array([[y[(s[0] == j) & (y >= 0)].sum() for j in range(3)] for s, y in zip(S, ys)])
    ns = np.array([[((s[0] == j) & (y >= 0)).sum() for j in range(3)] for s, y in zip(S, ys)])
    pred["pair_win_rate"] = [(wins[fold != fold[i]].sum(0) / ns[fold != fold[i]].sum(0))[s[0]] for i, s in enumerate(S)]
    loss["pair_win_rate"] = np.array([person_loss(p, y) for p, y in zip(pred["pair_win_rate"], ys)])
    late = [np.arange(len(y)) >= 2 * len(y) // 3 for y in ys]
    cmp = {}
    for a, b in [("static_accuracy", "pair_win_rate"), ("practice_curve", "static_accuracy"),
                 ("rl", "static_accuracy"), ("rl", "practice_curve"), ("rl", "perseveration_only"),
                 ("rl_plus_perseveration", "rl"), ("rl_win_loss_rates", "rl")]:
        diff = loss[b] - loss[a]
        dl = [person_loss(pred[b][i], y, late[i]) - person_loss(pred[a][i], y, late[i]) for i, y in enumerate(ys)]
        cmp[f"{a}_vs_{b}"] = {"gain_nats_per_trial": boot(diff, rng), "last_third_gain": boot(dl, rng),
                              "people_improved": int((diff > 0).sum())}
    # Monte Carlo check: a fresh, larger particle run for the two RL comparisons.
    P2, _ = all_predictions(S, 512, SEED + 9, ["rl_plus_perseveration", "rl"])
    L2, _, _ = cross_validate(P2, ys, fold, ["rl_plus_perseveration", "rl"])
    mc = {"rl_vs_practice_curve": round(float((loss["practice_curve"] - L2["rl"]).mean()), 5),
          "rl_plus_perseveration_vs_rl": round(float((L2["rl"] - L2["rl_plus_perseveration"]).mean()), 5)}

    # Descriptive accuracy implied by feedback, and posterior means for each person.
    w = m.em_weights(totals["rl_plus_perseveration"])
    post = np.exp(totals["rl_plus_perseveration"] - totals["rl_plus_perseveration"].max(1, keepdims=True)) * w
    post /= post.sum(1, keepdims=True)
    lik = np.exp(totals["static_accuracy"] - totals["static_accuracy"].max(1, keepdims=True))
    ws = m.em_weights(totals["static_accuracy"])
    ps = lik * ws / (lik * ws).sum(1, keepdims=True)
    beh = pd.DataFrame({
        "win_rate": wins.sum(1) / ns.sum(1),
        "implied_accuracy": ps @ STATIC,
        "late_implied_accuracy": [(post[i] @ A[i])[late[i]].mean() for i in range(len(S))],
        "log_learning_rate": post[:, :-6] @ np.log(RL[:-6, 0]) / post[:, :-6].sum(1),
        "log_choice_consistency": post[:, :-6] @ np.log(RL[:-6, 2]) / post[:, :-6].sum(1),
        "perseveration": post @ RL[:, 3],
    }, index=q.index)
    marg = {"alpha": RL[:-6, 0], "beta": RL[:-6, 2], "kappa": RL[:, 3]}
    population = {k: {str(v): round(float(w[: len(x)][x == v].sum()), 3) for v in np.unique(x)} for k, x in marg.items()}

    out = {"audit": audit,
           "win_rate_by_pair": {n: {g: boot((wins[:, j] / ns[:, j])[grp == g], rng) for g in ("MDD", "CTL")}
                                for j, n in enumerate(["AB", "CD", "EF"])},
           "fisher_information_kept_without_choices": {
               n: round(float((2 * p - 1) ** 2 * .7 * .3 / ((1 - p + (2 * p - 1) * .7) * (p - (2 * p - 1) * .7))), 3)
               for n, p in zip(["AB", "CD", "EF"], m.P_BEST)},
           "held_out_log_loss": {k: boot(v, rng) for k, v in loss.items()},
           "comparisons": cmp, "monte_carlo_check_512_particles": mc,
           "population_weights_rl_plus_perseveration": population,
           "symptoms": symptoms(beh, q, rng)}
    complete = np.array([(y >= 0).sum() >= 220 for y in ys])
    out["sensitivity_220_plus_trials"] = {"n": int(complete.sum()), **{
        f"{a}_vs_{b}": boot((loss[b] - loss[a])[complete], rng)
        for a, b in [("rl", "practice_curve"), ("rl_plus_perseveration", "rl")]}}
    return out


def design(q):
    return np.column_stack([np.ones(len(q)), q.Age, q.Sex == "M", q.EDUCATION]).astype(float)


def symptoms(beh, q, rng):
    """Adjusted standardised associations (HC3), Holm over the whole table, and prediction of BDI."""
    from scipy.stats import norm
    z = lambda x: (x - x.mean()) / x.std()
    C = design(q)
    targets = {"MDD_vs_CTL": (q.Group == "MDD").values * 1., "BDI": z(q.BDI.values * 1.), "PC1_anhedonia": z(q.PC1.values)}
    rows = []
    for b in beh:
        for t, x in targets.items():
            X = np.column_stack([C, x])
            y, inv = z(beh[b].values), np.linalg.inv(X.T @ X)
            coef = inv @ X.T @ y
            e = (y - X @ coef) / (1 - np.einsum("ij,jk,ik->i", X, inv, X))
            se = np.sqrt((inv @ (X.T * e**2) @ X @ inv)[-1, -1])
            rows.append([b, t, coef[-1], coef[-1] - 1.96 * se, coef[-1] + 1.96 * se, 2 * norm.sf(abs(coef[-1] / se))])
    adj = holm([r[-1] for r in rows])
    table = [dict(behaviour=r[0], symptom=r[1], beta=round(r[2], 3), ci95=[round(r[3], 3), round(r[4], 3)],
                  p=round(r[5], 4), p_holm=round(float(a), 4)) for r, a in zip(rows, adj)]
    # Does behaviour improve held-out BDI beyond age, sex and education? Repeated 10-fold ridge.
    B, y = beh[["implied_accuracy", "log_learning_rate", "log_choice_consistency", "perseveration"]].values, q.BDI.values * 1.
    err = np.zeros((3, len(y)))
    for _ in range(50):
        f = folds(q.Group.values, rng)
        for k in range(FOLDS):
            tr, te = f != k, f == k
            err[0, te] += (y[te] - y[tr].mean()) ** 2
            for h, X in ((1, C[:, 1:]), (2, np.column_stack([C[:, 1:], B]))):
                mu, sd = X[tr].mean(0), X[tr].std(0)
                Z = (X - mu) / sd
                co = np.linalg.solve(Z[tr].T @ Z[tr] + 10 * np.eye(Z.shape[1]), Z[tr].T @ (y[tr] - y[tr].mean()))
                err[h, te] += (y[te] - y[tr].mean() - Z[te] @ co) ** 2
    err /= 50
    return {"table": table, "bdi_prediction": {
        "rmse_mean_only": round(float(np.sqrt(err[0].mean())), 2), "rmse_demographics": round(float(np.sqrt(err[1].mean())), 2),
        "rmse_demographics_plus_behaviour": round(float(np.sqrt(err[2].mean())), 2),
        "mse_gain_from_behaviour": boot(err[1] - err[2], rng)}}


# ---------- latency ----------
def latency(data):
    """Log cue-to-feedback latency = log(response time + 300-500 ms jitter). Predict it in new people."""
    d, q, _ = load(data)
    rng = np.random.default_rng(SEED + 1)
    rows = []
    for i, (_, g) in enumerate(d.groupby("id", sort=False)):
        past, val, prev, last_pair_y = [], np.full(3, .5), None, np.full(3, np.nan)
        for cue, j, y, lat, n, on in zip(g.cue, g.pair, g.y, g.lat, g.pres, g.onset):
            # Score only when this trial and the one just before it both have feedback.
            if y >= 0 and len(past) >= 10 and prev and not np.isnan(last_pair_y[j]):
                rows.append((i, np.log(lat), np.mean(past), past[-1], np.log(n + 1), j == 1, j == 2,
                             prev[0] == cue, prev[1] == j and prev[0] != cue, 1 - prev[2],
                             1 - last_pair_y[j], val[j] - .5))
            if y >= 0:
                past.append(np.log(lat))
                val[j] += .1 * (y - val[j])
                last_pair_y[j] = y
                prev = (cue, j, y)
            else:
                prev = None
    c = "s y person_mean previous_latency log_practice CD EF same_cue swapped_cue previous_loss previous_loss_same_pair recent_win_rate"
    D = pd.DataFrame(rows, columns=c.split()).astype(float)
    base = c.split()[2:7]
    sets = {"baseline": base, "plus_cue_repetition": base + ["same_cue", "swapped_cue"]}
    sets["plus_last_outcome"] = sets["plus_cue_repetition"] + ["previous_loss", "previous_loss_same_pair"]
    sets["plus_outcome_history"] = sets["plus_last_outcome"] + ["recent_win_rate"]
    s = D.s.values.astype(int)
    f, n = folds(q.Group.values, rng)[s], len(q)
    X = {k: np.column_stack([np.ones(len(D)), D[v]]) for k, v in sets.items()}
    mse = {}
    for k, x in X.items():
        e = np.empty(len(D))
        for h in range(FOLDS):
            co = np.linalg.lstsq(x[f != h], D.y.values[f != h], rcond=None)[0]
            e[f == h] = (D.y.values[f == h] - x[f == h] @ co) ** 2
        mse[k] = np.bincount(s, e) / np.bincount(s)
    names = list(sets)
    # Coefficients, and MDD differences in them: bootstrap people through per-person cross-products.
    full, mdd = X[names[-1]], (q.Group == "MDD").values
    XX = np.array([full[s == i].T @ full[s == i] for i in range(n)])
    Xy = np.array([full[s == i].T @ D.y.values[s == i] for i in range(n)])
    fit = lambda idx: np.linalg.solve(XX[idx].sum(0), Xy[idx].sum(0))
    people, (a, b) = np.arange(n), (np.flatnonzero(mdd), np.flatnonzero(~mdd))
    B = np.array([np.r_[fit(rng.choice(people, n)), fit(rng.choice(a, len(a))) - fit(rng.choice(b, len(b)))] for _ in range(2000)])
    est = np.r_[fit(people), fit(a) - fit(b)]
    lo, hi = np.percentile(B, [2.5, 97.5], axis=0)
    cols = ["intercept"] + sets[names[-1]]
    tri = lambda i: [round(float(v[i]), 4) for v in (est, lo, hi)]
    return {"scored_trials": len(D), "people": n,
            "held_out_mse_log_latency": {k: boot(v, rng) for k, v in mse.items()},
            "mse_gain_over_previous_model": {b: boot(mse[a] - mse[b], rng) for a, b in zip(names, names[1:])},
            "log_latency_coefficients": {c: tri(i) for i, c in enumerate(cols) if i},
            "coefficient_difference_MDD_minus_CTL": {c: tri(len(cols) + i) for i, c in enumerate(cols) if i >= 6}}


# ---------- recovery ----------
def recovery(data, rep):
    """Simulate the real cue sequences with known parameters, then run the same pipeline."""
    d, q, _ = load(data)
    out = {}
    fams = ["practice_curve", "rl", "rl_plus_perseveration"]
    for k, scen in enumerate(["rl", "rl_plus_perseveration", "practice"]):
        rng = np.random.default_rng([SEED, rep, k])
        S, choices, true = [], [], []
        for _, g in d.groupby("id", sort=False):
            pair, pres, miss = g.pair.values, g.pres.values, g.y.values
            a, b = np.clip(np.exp(rng.normal(np.log(.12), .9)), .005, .9), np.exp(rng.normal(np.log(4), .7))
            kap = rng.normal(.8, .6) if scen == "rl_plus_perseveration" else 0.
            pr = (rng.normal(1, .8), abs(rng.normal(.5, .3))) if scen == "practice" else None
            c, y = m.simulate(pair, miss == -2, rng, (a, a, b, kap), pr, pres)
            choices.append((c, y))
            true.append((np.log(a), np.log(b), kap))
            S.append((pair, pres, np.where(miss == -1, -1, y)))
        ys, true = [s[2] for s in S], np.array(true)
        fold = folds(q.Group.values, rng)
        P, _ = all_predictions(S, seed=SEED + 77 * rep, only=fams)
        loss, _, tot = cross_validate(P, ys, fold, fams)
        # Same grid, same scoring, but with the choices visible.
        cp = [m.choice_probs(s[0], c, y, RL) for s, (c, y) in zip(S, choices)]
        cy = [np.where(y == -2, -1, c) for c, y in choices]
        closs, _, ctot = cross_validate({"rl": cp}, cy, fold, fams[1:])
        r = {}
        for lab, L, T in (("choices_hidden", loss, tot), ("choices_visible", closs, ctot)):
            T = T["rl_plus_perseveration"]
            g = np.exp(T - T.max(1, keepdims=True)) * m.em_weights(T)
            g /= g.sum(1, keepdims=True)
            x = [g[:, :-6] @ np.log(RL[:-6, 0]) / g[:, :-6].sum(1), g[:, :-6] @ np.log(RL[:-6, 2]) / g[:, :-6].sum(1), g @ RL[:, 3]]
            gain = {"rl_plus_perseveration_vs_rl": L["rl"] - L["rl_plus_perseveration"]}
            if lab == "choices_hidden":
                gain["rl_vs_practice_curve"] = L["practice_curve"] - L["rl"]
            r[lab] = {"gain": {n: [float(v.mean()), float(v.mean() / (v.std(ddof=1) / np.sqrt(len(v))))] for n, v in gain.items()}}
            if scen != "practice":
                r[lab]["recovery_r"] = {n: float(np.corrcoef(x[i], true[:, i])[0, 1])
                                        for i, n in enumerate(["log_alpha", "log_beta", "kappa"]) if true[:, i].std() > 0}
        r["win_rate"] = [float(np.mean([s[2][(s[0] == j) & (s[2] >= 0)].mean() for s in S])) for j in range(3)]
        out[scen] = r
    return out


def asymmetry(data, rep):
    """Is the gain from separate win/loss learning rates larger than chance and grid differences produce?"""
    d, q, _ = load(data)
    fams, out = ["rl", "rl_win_loss_rates"], {}
    rl_grid = RL[FAMILIES["rl"][1]]
    for k, scen in enumerate(["real"] if rep == 0 else ["equal_rates", "win_rate_6x_loss_rate"]):
        rng, S = np.random.default_rng([SEED, 5, rep, k]), []
        for _, g in d.groupby("id", sort=False):
            pair, pres, y = g.pair.values, g.pres.values, g.y.values
            if rep:
                a, b = np.exp(rng.normal(np.log(.12), .9)), np.exp(rng.normal(np.log(4), .7))
                r = np.sqrt(6) if k else 1
                _, ys = m.simulate(pair, y == -2, rng, (min(a * r, .9), min(a / r, .9), b, 0))
                y = np.where(y == -1, -1, ys)
            S.append((pair, pres, y))
        ys, n, seed = [s[2] for s in S], 128 if rep else 512, SEED + 991 * rep + k
        P = {"rl": [], "asym": []}
        for i, (pair, _, y) in enumerate(S):
            P["rl"].append(m.predict_rl(pair, y, rl_grid, n, seed + 1000 * i)[0])
            P["asym"].append(m.predict_rl(pair, y, ASYM, n, seed + 1000 * i + 500)[0])
        gains = []
        for _ in range(1 if rep else 20):  # real data: also average over fold assignments
            fold, loss = folds(q.Group.values, rng), []
            for key in ("rl", "asym"):
                before, total = zip(*(m.loglik(p, y) for p, y in zip(P[key], ys)))
                total, x = np.array(total), np.empty(len(ys))
                for f in range(FOLDS):
                    w = m.em_weights(total[fold != f])
                    for i in np.flatnonzero(fold == f):
                        x[i] = person_loss(m.mixture_predict(P[key][i], before[i], w), ys[i])
                loss.append(x)
            gains.append(loss[0] - loss[1])
        g = np.mean(gains, 0)
        post = np.exp(total - total.max(1, keepdims=True)) * m.em_weights(total)
        ratio = post / post.sum(1, keepdims=True) @ np.log(ASYM[:, 0] / ASYM[:, 1])
        if rep:
            out[scen] = {"gain": [float(g.mean()), float(g.mean() / (g.std(ddof=1) / np.sqrt(len(g))))],
                         "mean_log_win_over_loss_rate": float(ratio.mean())}
        else:
            ab = np.array([y[(p == 0) & (y >= 0)].mean() for p, _, y in S])  # 0.5 is what random choice earns
            out = {"gain_512_particles_20_fold_splits": boot(g, rng), "median_gain": round(float(np.median(g)), 5),
                   "share_of_total_gain_from_top_3_people": round(float(np.sort(g)[-3:].sum() / g.sum()), 2),
                   "people_with_AB_win_rate_below_0.4": int((ab < .4).sum()),
                   "gain_among_them": round(float(g[ab < .4].mean()), 5),
                   "gain_without_them": boot(g[ab >= .4], rng),
                   "mean_log_win_over_loss_rate": boot(ratio, rng)}
    return out


def merge(data, out):
    res = {"dataset": {"id": "OpenNeuro ds005356", "doi": "10.18112/openneuro.ds005356.v1.5.0", "license": "CC0",
                       **json.loads((Path(data) / "manifest.json").read_text())},
           "sources": {"dataset": "https://openneuro.org/datasets/ds005356",
                       "paper": "https://doi.org/10.1016/j.bpsc.2024.11.002",
                       "task_schedule_read_from_preprint": "https://www.biorxiv.org/content/10.1101/2024.04.18.590159v1.full"},
           "methods": {"seed": SEED, "folds": FOLDS, "bootstrap": BOOT, "particles": PARTICLES,
                       "min_trials": MIN_TRIALS, "intervals": "estimate, 2.5%, 97.5%; participants resampled; models not refitted",
                       "gain": "baseline minus model loss; positive favours the first-named model", "detail": "README.md"}}
    for s in ("feedback", "latency"):
        res[s] = json.loads((Path(out) / f"{s}.json").read_text())
    reps = [json.loads(f.read_text()) for f in sorted(Path(out).glob("recovery_*.json"))]

    def pool(xs):
        if isinstance(xs[0], dict):
            return {k: pool([x[k] for x in xs]) for k in xs[0]}
        if isinstance(xs[0], list) and len(xs[0]) == 2:  # [mean gain, z]
            a = np.array(xs)
            return {"mean_gain": round(a[:, 0].mean(), 5), "share_of_runs_z_above_1.96": round(float((a[:, 1] > 1.96).mean()), 2)}
        a = np.array(xs)
        if a.ndim == 2:
            return a.mean(0).round(3).tolist()
        return {"mean": round(a.mean(), 3), "min": round(a.min(), 3), "max": round(a.max(), 3)}
    res["recovery"] = {"runs": len(reps), "people_per_run": res["feedback"]["audit"]["analysed"]["n"], **pool(reps)}
    reps = [json.loads(f.read_text()) for f in sorted(Path(out).glob("asymmetry_*.json"))]
    gains = [r["equal_rates"]["gain"][0] for r in reps[1:]]
    res["win_loss_rate_check"] = {"real": reps[0], "simulated_runs": len(gains), **pool(reps[1:]),
                                  "largest_equal_rates_gain": round(max(gains), 5)}
    (Path(__file__).parent / "results.json").write_text(json.dumps(res, indent=1) + "\n")


if __name__ == "__main__":
    stage, data, out = sys.argv[1:4]
    if stage == "merge":
        merge(data, out)
    else:
        Path(out).mkdir(parents=True, exist_ok=True)
        fn = {"feedback": feedback, "latency": latency, "recovery": recovery, "asymmetry": asymmetry}[stage]
        seed = [int(k) for k in sys.argv[4:]]
        tag = "_".join([stage, *(f"{k:02d}" for k in seed)])
        (Path(out) / f"{tag}.json").write_text(json.dumps(fn(data, *seed), indent=1))
