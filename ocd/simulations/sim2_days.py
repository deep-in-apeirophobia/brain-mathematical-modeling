"""Simulation 2: noisy days of the CSTC loop and a 20-week virtual treatment course.

Single-treatment effect sizes are calibrated to one response rate each (Foa 2005; Gadot 2022). The
combined arm and the DBS-off weeks are not calibrated, so they are predictions.
Run with --calibrate to search the three effect sizes again.
"""

import sys
from multiprocessing import Pool

import numpy as np

import cstc
import style

DT = 0.05
DAY_MIN = 960                 # a 16-hour waking day
CUE_RATE = 1 / 30             # 2 cues per hour
CUE_SD = 0.10                 # cue-to-cue spread around a patient's salience
NOISE_SD, NOISE_TAU = 0.05, 1.0
RITUAL_LEVEL, RITUAL_WAIT = 0.6, 4.0
RITUAL_MEAN, RITUAL_SD = 0.6, 0.15
LOCK_LEVEL = 0.44             # the tipping point

PATIENTS = 200                # per arm
WEEKS = 20
SESSIONS, ERP_WEEKS = 16, 12
SSRI_DAYS = 21.0
DBS_RAMP, DBS_OFF = 4, (14, 15)

TARGETS = {"ssri": 0.42, "erp": 0.62, "dbs": 0.66}
# Mean per-patient effect found by --calibrate; each patient draws max(0, N(mean, mean / 2)).
EFFECT = {"ssri": 0.0601, "erp": 0.0164, "dbs": 0.122}
ARMS = ["Untreated", "SSRI", "ERP", "SSRI + ERP", "DBS"]


def day(beta, theta_C, cue, rng, minutes=DAY_MIN, trace=False):
    """One day for every patient. Returns hours locked, rituals, mean cortex, and optionally C(t)."""
    n = beta.size
    p = dict(cstc.OCD, beta=beta, theta_C=theta_C)
    x = np.tile(cstc.rest_state(cstc.HEALTHY)[:, None], (1, n))
    z = rng.normal(0.0, NOISE_SD, n)
    cue_left, cue_now = np.zeros(n), np.zeros(n)
    above, left, relief = np.zeros(n), np.zeros(n), np.zeros(n)
    locked, rituals, total = np.zeros(n), np.zeros(n), np.zeros(n)
    steps = int(round(minutes / DT))
    gain = NOISE_SD * np.sqrt(2 * DT / NOISE_TAU)
    keep = np.zeros((n, steps // 20)) if trace else None
    marks = []
    for k in range(steps):
        z += -z * DT / NOISE_TAU + gain * rng.standard_normal(n)
        new = rng.random(n) < CUE_RATE * DT
        cue_left = np.where(new, cstc.CUE_MIN, cue_left)
        cue_now = np.where(new, np.maximum(0.0, rng.normal(cue, CUE_SD)), cue_now)
        now = cue_left > 0
        cue_left = cue_left - DT
        free = left <= 0
        relief = np.where(free, 0.0, relief)
        above = np.where(free & (x[0] > RITUAL_LEVEL), above + DT, 0.0)
        begin = above >= RITUAL_WAIT
        if begin.any():
            relief = np.where(begin, np.maximum(0.0, rng.normal(RITUAL_MEAN, RITUAL_SD, n)), relief)
            left = np.where(begin, cstc.RITUAL_MIN, left)
            above = np.where(begin, 0.0, above)
            rituals = rituals + begin
            if trace:
                marks.extend((int(i), k * DT) for i in np.nonzero(begin)[0])
        left = left - DT
        u = z + np.where(now, cue_now, 0.0) - relief
        x = np.clip(x + DT * cstc.rhs(x, p, u), 0.0, 1.0)
        locked += x[0] > LOCK_LEVEL
        total += x[0]
        if trace and k % 20 == 0 and k // 20 < keep.shape[1]:
            keep[:, k // 20] = x[0]
    out = locked * DT / 60, rituals, total / steps
    return out + (keep, marks) if trace else out


def draw(rng, mean, n):
    return np.maximum(0.0, rng.normal(mean, mean / 2, n))


def course(arm, seed, n=PATIENTS, weeks=None, effect=EFFECT):
    """Hours locked per day for each patient: two baseline days, then one day per week."""
    rng = np.random.default_rng(seed)
    beta0, cue0 = rng.normal(1.3, 0.05, n), rng.normal(0.5, 0.04, n)
    d_theta = draw(rng, effect["ssri"], n)
    d_cue = draw(rng, effect["erp"], n)
    d_beta = draw(rng, effect["dbs"], n)
    weeks = list(range(1, WEEKS + 1)) if weeks is None else weeks
    theta0 = np.full(n, 0.4)
    base = np.mean([day(beta0, theta0, cue0, rng)[0] for _ in range(2)], axis=0)
    hours = np.zeros((n, len(weeks)))
    rituals = np.zeros((n, len(weeks)))
    for j, week in enumerate(weeks):
        theta, cue, beta = theta0, cue0, beta0
        if arm in ("SSRI", "SSRI + ERP"):
            theta = theta0 + d_theta * (1 - np.exp(-7 * week / SSRI_DAYS))
        if arm in ("ERP", "SSRI + ERP"):
            done = min(SESSIONS, round(SESSIONS * week / ERP_WEEKS))
            cue = cue0 * (1 - np.minimum(d_cue, 0.9)) ** done
        if arm == "DBS" and not DBS_OFF[0] <= week <= DBS_OFF[1]:
            beta = beta0 * (1 - np.minimum(d_beta, 0.9) * min(1.0, week / DBS_RAMP))
        hours[:, j], rituals[:, j], _ = day(beta, theta, cue, rng)
    return base, hours, rituals


def response(base, hours):
    return float(np.mean(hours <= 0.65 * base))


def calibrate():
    found = dict(EFFECT)
    for key, arm, lo, hi in [("ssri", "SSRI", 0.0, 0.4), ("erp", "ERP", 0.0, 0.1), ("dbs", "DBS", 0.0, 0.4)]:
        for _ in range(11):
            mid = 0.5 * (lo + hi)
            base, hours, _ = course(arm, 11, n=800, weeks=[12],
                                    effect=dict(found, **{key: mid}))
            rate = response(base, hours[:, 0])
            lo, hi = (mid, hi) if rate < TARGETS[key] else (lo, mid)
        found[key] = round(0.5 * (lo + hi), 4)
        print(key, found[key], rate)
    return found


def run_arm(args):
    index, arm = args
    return course(arm, 100 + index)


def main():
    if "--calibrate" in sys.argv:
        print(calibrate())
        return
    if "--plot" in sys.argv:
        plot()
        return
    rng = np.random.default_rng(7)
    n = 200
    healthy = day(np.full(n, 1.0), np.full(n, 0.4), np.full(n, 0.5), rng)
    ocd = day(rng.normal(1.3, 0.05, n), np.full(n, 0.4), rng.normal(0.5, 0.04, n), rng)
    ocd_low = day(np.full(n, 1.3), np.full(n, 0.4), np.full(n, 0.5), rng)
    *_, trace, marks = day(np.full(1, 1.3), np.full(1, 0.4), np.full(1, 0.5),
                                np.random.default_rng(3), minutes=180, trace=True)
    *_, trace_h, _ = day(np.full(1, 1.0), np.full(1, 0.4), np.full(1, 0.5),
                              np.random.default_rng(3), minutes=180, trace=True)

    with Pool(5) as pool:
        results = pool.map(run_arm, list(enumerate(ARMS)))
    summary = {}
    for arm, (base, hours, rituals) in zip(ARMS, results):
        week = 12
        summary[arm] = {
            "baseline": float(np.mean(base)), "base_median": float(np.median(base)),
            "week12": float(np.median(hours[:, week - 1])),
            "response": response(base, hours[:, week - 1]),
            "rituals12": float(np.mean(rituals[:, week - 1])),
            "median_hours": np.median(hours, axis=0).tolist(),
            "q25": np.percentile(hours, 25, axis=0).tolist(),
            "q75": np.percentile(hours, 75, axis=0).tolist(),
        }
    dbs_base = np.mean(results[ARMS.index("DBS")][0])
    style.save_results("sim2_days", {
        "settings": {"patients": PATIENTS, "weeks": WEEKS, "sessions": SESSIONS, "day_hours": DAY_MIN / 60,
                     "cues_per_hour": CUE_RATE * 60, "cue_sd": CUE_SD, "noise_sd": NOISE_SD,
                     "noise_tau": NOISE_TAU, "ritual_level": RITUAL_LEVEL, "ritual_wait": RITUAL_WAIT,
                     "ritual_mean": RITUAL_MEAN, "ritual_sd": RITUAL_SD, "ssri_days": SSRI_DAYS,
                     "dbs_ramp": DBS_RAMP, "effect": EFFECT, "targets": TARGETS},
        "days": {"healthy_hours": float(np.mean(healthy[0])), "ocd_hours": float(np.mean(ocd[0])),
                 "healthy_rituals": float(np.mean(healthy[1])), "ocd_rituals": float(np.mean(ocd[1])),
                 "healthy_mean_C": float(np.mean(healthy[2])), "ocd_mean_C": float(np.mean(ocd[2])),
                 "ocd_hours_fixed": float(np.mean(ocd_low[0]))},
        "arms": summary,
        "dbs_off_hours": summary["DBS"]["median_hours"][14], "dbs_base": float(dbs_base),
        "trace": {"t": (np.arange(trace.shape[1]) * DT * 20).tolist(), "healthy": trace_h[0].tolist(),
                  "ocd": trace[0].tolist(), "rituals": [m[1] for m in marks]},
    })

    plot()


def plot():
    data = style.load_results("sim2_days")
    summary = data["arms"]
    t = np.array(data["trace"]["t"])
    marks = data["trace"]["rituals"]
    weeks = np.arange(1, WEEKS + 1)
    fig = style.plt.figure(figsize=(7.4, 2.6), layout="constrained")
    grid = fig.add_gridspec(1, 3, width_ratios=[1.15, 1.25, 0.9])
    a, b, c = (fig.add_subplot(grid[0, k]) for k in range(3))
    a.plot(t, data["trace"]["healthy"], color=style.HEALTHY, label="Healthy-like", lw=1.0)
    a.plot(t, data["trace"]["ocd"], color=style.OCD, label="OCD-like", lw=1.0)
    a.plot(marks, [1.04] * len(marks), "|", color=style.INK_2, ms=5)
    a.axhline(LOCK_LEVEL, color=style.MUTED, lw=0.7, ls=":")
    a.set(xlabel="Time (min)", ylabel="Cortex $C$", ylim=(0, 1.08), xlim=(0, 180))
    a.legend(loc="lower center", ncol=2, handlelength=1.1, columnspacing=0.8, bbox_to_anchor=(0.5, 1.0))
    a.text(-0.02, 1.2, "(a)", transform=a.transAxes, fontsize=9, fontweight="bold")

    colours = {"Untreated": style.MUTED, "SSRI": style.TREATED, "ERP": style.EXTRA,
               "SSRI + ERP": style.OCD, "DBS": style.HEALTHY}
    for arm in ARMS:
        row = summary[arm]
        b.fill_between(weeks, row["q25"], row["q75"], color=colours[arm], alpha=0.14, lw=0)
        b.plot(weeks, row["median_hours"], color=colours[arm], label=arm)
    b.axvspan(DBS_OFF[0] - 0.5, DBS_OFF[1] + 0.5, color=style.BAND, lw=0, zorder=0)
    b.set(xlabel="Week", ylabel="Hours locked per day", xlim=(1, WEEKS), ylim=(0, None))
    b.legend(loc="lower center", ncol=3, handlelength=1.1, columnspacing=0.8, bbox_to_anchor=(0.5, 1.0))
    b.text(-0.02, 1.2, "(b)", transform=b.transAxes, fontsize=9, fontweight="bold")

    rows = [("SSRI", 42), ("ERP", 62), ("SSRI + ERP", 70), ("DBS", 66)]
    pos = np.arange(len(rows))
    c.barh(pos + 0.17, [100 * summary[r[0]]["response"] for r in rows], 0.3, color=style.OCD, label="Model")
    c.barh(pos - 0.17, [r[1] for r in rows], 0.3, color=style.HEALTHY, label="Trial")
    c.set_yticks(pos, [r[0] for r in rows], fontsize=7)
    c.set(xlabel="Responders (%)", xlim=(0, 100))
    c.invert_yaxis()
    c.grid(axis="y", visible=False)
    c.legend(loc="lower center", ncol=2, handlelength=1.0, columnspacing=0.8, bbox_to_anchor=(0.5, 1.0))
    c.text(-0.02, 1.2, "(c)", transform=c.transAxes, fontsize=9, fontweight="bold")
    style.save(fig, "sim2_days")


if __name__ == "__main__":
    main()
