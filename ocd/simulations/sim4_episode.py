"""Simulation 4: one intrusion through the three networks, with and without rituals and noise."""

import numpy as np

import style
import triple as m

NOISE = 0.12
RUNS = 2000
T_END = 400.0


def event_times(t, y):
    k = int(np.argmax(y))
    return float(y[k]), float(t[k])


def landmarks(t, xs):
    D, S, E, A = xs[:, 0]
    after = t > 10
    k_min = int(np.argmin(np.where(after, D, 9.0)))
    return {"peak_A": event_times(t, A), "peak_S": event_times(t, S), "peak_E": event_times(t, E),
            "min_D": (float(D[k_min]), float(t[k_min]))}


def table_row(p, x):
    return {"D": float(x[0]), "S": float(x[1]), "E": float(x[2]), "A": float(x[3]),
            "rate": m.growth_rate(x, p)}


def noisy(p, rituals, seed, runs=RUNS):
    """Alarm settling time and ritual counts across runs with noise."""
    rng = np.random.default_rng(seed)
    t, xs, _, starts = m.integrate(p, T_END, people=runs, sigma=NOISE, rng=rng, rituals=rituals,
                                   relief_sd=m.RITUAL_SD, every=5)
    A = xs[3]
    high = A >= m.RESOLVED
    last = high.shape[1] - 1 - np.argmax(high[:, ::-1], axis=1)
    settled = ~high[:, -60:].any(axis=1)              # quiet through the last 6 s
    times = t[last] - m.ONSET
    counts = np.bincount([s[0] for s in starts], minlength=runs)
    return settled, times, counts, starts


def ritual_outcomes(counts):
    """Share of rituals that end the episode, by position in the sequence."""
    total = counts.sum()
    first_ok = np.mean(counts[counts > 0] == 1)
    later = counts[counts >= 2]
    later_ok = later.size / max(1, later.sum() - later.size)
    return float(first_ok), float(later_ok), float(np.sum(counts > 0) / max(1, total))


def main():
    h, o = m.HEALTHY, m.OCD
    t_h, x_h, _, _ = m.integrate(h, 110.0)
    t_o, x_o, _, s_o = m.integrate(o, 110.0, rituals=True)
    t_n, x_n, _, _ = m.integrate(o, 300.0)
    res_h = float(m.resolution_time(t_h, x_h[3, 0]))
    res_o = float(m.resolution_time(t_o, x_o[3, 0]))

    states = m.steady_states(o)
    rest_h, rest_o = m.rest_state(h)[:, 0], m.rest_state(o)[:, 0]
    tip, stuck = m.full_state(states[0], o), m.full_state(states[1], o)
    eig = m.eigenvalues(stuck, o)
    pair = eig[np.argmax(eig.real)]

    x_ho = m.stuck_state(m.HANDOVER_ONLY)
    min_in = m.bisect(lambda s: m.gets_stuck(o, s), 0.01, 2.0, 1e-3)
    min_in_ho = m.bisect(lambda s: m.gets_stuck(m.HANDOVER_ONLY, s), 0.01, 2.0, 1e-3)
    settled_relief = float(m.weakest_release(o, stuck[:, None])[0])
    settled_relief_ho = float(m.weakest_release(m.HANDOVER_ONLY, x_ho[:, None])[0])

    # The strength of ritual needed depends on when it starts in the spiral.
    times = np.arange(s_o[0][1], 80.0, 0.5)
    needed = m.weakest_release(o, x_n[:, 0, np.round(times / m.DT).astype(int)])
    first_needed = float(needed[0])

    settled_h, times_h, _, _ = noisy(h, False, 1)
    settled_n, _, _, _ = noisy(o, False, 2)
    settled_r, times_r, counts, _ = noisy(o, True, 3)
    first_ok, later_ok, any_ok = ritual_outcomes(counts)
    settled_rate_ms = times_r[settled_r]

    style.save_results("sim4_episode", {
        "healthy": dict(landmarks(t_h, x_h), resolution=res_h, rest=table_row(h, rest_h),
                        back_above_08=float(t_h[(t_h > 15) & (x_h[0, 0] > 0.8)][0])),
        "ocd": dict(landmarks(t_o[t_o < s_o[0][1]], x_o[:, :, t_o < s_o[0][1]]), resolution=res_o,
                    ritual_start=s_o[0][1], rest=table_row(o, rest_o), tip=table_row(o, tip),
                    stuck=table_row(o, stuck), pair=[float(pair.real), float(abs(pair.imag))],
                    alarm_30=float(x_o[3, 0][int(30 / m.DT)]), alarm_60=float(x_o[3, 0][int(60 / m.DT)]),
                    no_ritual_end=float(x_n[3, 0, -1])),
        "ratio": res_o / res_h,
        "thresholds": {"min_intrusion": min_in, "min_intrusion_handover": min_in_ho,
                       "relief_settled": settled_relief, "relief_settled_handover": settled_relief_ho,
                       "relief_first": first_needed, "relief_low": float(np.min(needed)),
                       "relief_high": float(np.max(needed))},
        "phase": {"times": times.tolist(), "needed": needed.tolist()},
        "noise": {"runs": RUNS, "sigma": NOISE, "t_end": T_END,
                  "healthy_median": float(np.median(times_h[settled_h])),
                  "healthy_share": float(np.mean(settled_h)),
                  "no_ritual_settled": float(np.mean(settled_n)),
                  "ritual_settled": float(np.mean(settled_r)),
                  "rituals_median": float(np.median(counts)),
                  "rituals_q25": float(np.percentile(counts, 25)),
                  "rituals_q75": float(np.percentile(counts, 75)),
                  "rituals_mean": float(np.mean(counts)),
                  "settle_median": float(np.median(settled_rate_ms)),
                  "settle_q25": float(np.percentile(settled_rate_ms, 25)),
                  "settle_q75": float(np.percentile(settled_rate_ms, 75)),
                  "first_ritual_ends": first_ok, "later_ritual_ends": later_ok,
                  "ritual_ends": any_ok},
    })

    fig, axes = style.plt.subplots(2, 2, figsize=(7.4, 4.4), layout="constrained")
    (a, b), (c, d) = axes
    names = [("$D$ default mode", style.DMN), ("$S$ salience", style.SN), ("$E$ executive", style.CEN),
             ("$A$ alarm", style.ALARM)]
    for ax, t, xs, letter in ((a, t_h, x_h, "a"), (b, t_o, x_o, "b")):
        ax.axvspan(10, 12, color=style.BAND, lw=0, zorder=0)
        for k, (name, colour) in enumerate(names):
            ax.plot(t, xs[k, 0], color=colour, label=name)
        ax.set(xlabel="Time (s)", ylabel="Activity", ylim=(-0.03, 1.03))
        style.panel_label(ax, letter)
    a.set_xlim(0, 40)
    a.legend(loc="center right", handlelength=1.2)
    for start, _ in [(s_o[0][1], None)]:
        b.axvspan(start, start + m.RITUAL_S, color=style.RITUAL, lw=0, zorder=0)
    keep = t_n <= 90
    b.plot(t_n[keep], x_n[3, 0][keep], color=style.ALARM, ls=":", lw=1.1)
    b.set_xlim(0, 90)

    grid = np.linspace(0.001, 0.75, 500)
    for p, colour, name in ((h, style.HEALTHY, "Healthy-like"), (o, style.OCD, "OCD-like")):
        build, remove = m.alarm_rate(grid, p)
        c.plot(grid, build, color=colour, ls="--", lw=1.1)
        c.plot(grid, remove, color=colour, lw=1.5, label=name)
    build, remove = m.alarm_rate(grid, o)
    c.fill_between(grid, remove, build, where=build > remove, color=style.OCD, alpha=0.18, lw=0)
    c.plot(states[0], m.alarm_rate(states[0], o)[0], "o", mfc="white", mec=style.OCD, ms=5)
    c.plot(states[1], m.alarm_rate(states[1], o)[0], "o", color=style.OCD, ms=5)
    c.set(xlabel="Alarm $A$", ylabel="Rate, networks settled", xlim=(0, 0.75), ylim=(0, 4.2))
    c.legend(loc="upper left", title="Solid: removal; dashed: build-up", title_fontsize=7, handlelength=1.2)
    style.panel_label(c, "c")

    d.axhspan(m.RITUAL_RELIEF - m.RITUAL_SD, m.RITUAL_RELIEF + m.RITUAL_SD, color=style.RITUAL, lw=0, zorder=0)
    d.axhline(m.RITUAL_RELIEF, color=style.MUTED, lw=0.8)
    d.axhline(settled_relief, color=style.INK_2, lw=0.8, ls=":")
    d.plot(times, needed, color=style.OCD)
    d.text(79, m.RITUAL_RELIEF - 0.09, "mean relief 1.1 (band: ±1 SD)", fontsize=7, color=style.INK_2, ha="right")
    d.text(79, settled_relief + 0.05, "settled state", fontsize=7, color=style.INK_2, ha="right")
    d.set(xlabel="Ritual start (s)", ylabel="Weakest 3-s ritual that releases", xlim=(times[0], 80), ylim=(0.5, 2.1))
    style.panel_label(d, "d")
    style.save(fig, "sim4_episode")


if __name__ == "__main__":
    main()
