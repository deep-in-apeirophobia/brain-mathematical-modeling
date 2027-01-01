"""One-day threshold crossings. No event labels inferred across diary gaps."""
import numpy as np


def tags(y, cut):
    high = y >= cut
    return np.concatenate([high, high.all(2, keepdims=True)], 2)


def crossing_rates(train, cut):
    """Smoothed historical crossing risk, five pseudo-days at pooled rate."""
    high = tags(train, cut)
    ok = np.isfinite(train).all(2)
    eligible = (ok[:, :-1] & ok[:, 1:])[..., None] & ~high[:, :-1]
    n = eligible.sum(1)
    events = (eligible & high[:, 1:]).sum(1)
    pool = (events.sum(0)+.5)/(n.sum(0)+1)
    return (events+5*pool)/(n+5)


def auc(prob, outcome):
    """Probability that an event day outranks a non-event day. Ties count half."""
    from scipy.stats import rankdata
    outcome = np.asarray(outcome, bool)
    pos, neg = outcome.sum(), (~outcome).sum()
    if not pos or not neg:
        return None
    ranks = rankdata(prob)
    return float((ranks[outcome].sum() - pos*(pos+1)/2) / (pos*neg))


def ratio(num, den):
    return float(num/den) if den else None


def alarm_counts(prob, outcome, risk, observed, threshold):
    issued = risk & (prob >= threshold)
    ok = risk & observed
    positives = (ok & outcome).sum()
    tp = (issued & observed & outcome).sum()
    fp = (issued & observed & ~outcome).sum()
    missing = (issued & ~observed).sum()
    return dict(cut=threshold, tp=tp, fp=fp, fn=positives-tp, tn=ok.sum()-positives-fp,
                unverified=missing, sensitivity=ratio(tp, positives),
                precision=ratio(tp, tp+fp), fpr=ratio(fp, ok.sum()-positives),
                false_per_100=ratio(100*fp, ok.sum()),
                precision_bounds=[ratio(n, tp+fp+missing) for n in (tp, tp+missing)])


def assess(y, outputs, train_end=28):
    from controls import logistic_risk
    from forecasts import LEVELS, interval, person_mean

    block = y[:, train_end-1:]
    valid = np.isfinite(block).all(2)
    observed = valid[:, 1:]
    both = valid[:, :-1] & observed
    result = []
    for i, cut in enumerate(LEVELS):
        high = tags(block, cut)
        historical = crossing_rates(y[:, :train_end], cut)
        logistic = logistic_risk(y, train_end, cut)
        records = {}
        for j, name in enumerate(['D', 'M', 'both']):
            risk = valid[:, :-1] & ~high[:, :-1, j]
            at_risk = risk & observed
            outcome = high[:, 1:, j]
            rates = {k:v[1][:, train_end-1:-1, 2+3*i+j] for k,v in outputs.items()}
            rates['historical'] = np.broadcast_to(historical[:, j, None], risk.shape)
            rates['logistic'] = logistic[..., j]
            rates['never'] = np.zeros_like(risk, dtype=float)
            score = {}
            baseline = person_mean((rates['historical']-outcome)**2, at_risk)
            reference = person_mean((rates['logistic']-outcome)**2, at_risk)
            for k, prob in rates.items():
                brier = person_mean((prob-outcome)**2, at_risk)
                calibration = []
                for lo, hi in [(0,.1),(.1,.2),(.2,.3),(.3,.5),(.5,1.01)]:
                    group = at_risk & (prob >= lo) & (prob < hi)
                    calibration.append(dict(lo=lo, n=group.sum(), events=outcome[group].sum(),
                                            expected=prob[group].sum()))
                filtered = k in outputs
                score[k] = dict(expected=prob[at_risk].sum(), brier=brier.mean(),
                                auc=auc(prob[at_risk], outcome[at_risk]),
                                # Same probabilities, scored on every day including days already high.
                                auc_all=auc(prob[both], outcome[both]) if filtered else None,
                                alarms_all=[alarm_counts(prob, outcome, valid[:, :-1], observed, p)
                                            for p in (.2, .1, .3)] if filtered else None,
                                vs_historical=interval(brier-baseline), vs_logistic=interval(brier-reference),
                                all_expected=prob[both].sum() if k not in ('historical','never','logistic') else None,
                                calibration=calibration,
                                alarms=[alarm_counts(prob, outcome, risk, observed, p)
                                        for p in (.2, .1, .3)])
            today = high[:, :-1, j]
            records[name] = dict(carry_forward=alarm_counts(today.astype(float), outcome, valid[:, :-1],
                                                            observed, .5),
                                 n=at_risk.sum(), events=outcome[at_risk].sum(),
                                 people=at_risk.any(1).sum(), missing=(risk & ~observed).sum(),
                                 all_days=both.sum(), all_high=outcome[both].sum(), models=score)
        full = tags(y, cut)
        measured = np.isfinite(y).all(2)
        result.append(dict(cut=cut, days=measured.sum(), high=full[measured].sum(0),
                           people=(full & measured[..., None]).any(1).sum(0), targets=records))
    return result
