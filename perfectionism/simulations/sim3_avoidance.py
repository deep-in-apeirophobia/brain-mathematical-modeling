"""Avoidance threshold, frozen beliefs, parameter interventions and a toy cohort.

The cohort is a mechanism check, not a fit to meta-analytic correlations.
Published effect sizes are stored with their estimands and provenance.
"""

import numpy as np
import style
from style import plt, HEALTHY, PERFECTIONIST, TREATED, EXTRA, INK_2
from model import avoidance, expectile, success_rate, correlation


PUBLISHED = {
    "sirois2017": {
        "doi": "10.1002/per.2098", "source": "publisher abstract",
        "strivings_procrastination_r": -.22, "concerns_procrastination_r": .23,
        "strivings_ci": [-.26, -.18], "concerns_ci": [.19, .27],
        "note": "Zero-order pooled correlations; paper also reports semi-partial analyses, not our partial r."},
    "smith2016": {
        "doi": "10.1002/per.2053", "source": "accepted manuscript, Results and Table 3",
        "personal_standards_depression_r": .21, "self_oriented_depression_r": .18,
        "socially_prescribed_depression_r": .26, "self_criticism_depression_r": .34,
        "personal_standards_longitudinal_beta": .10, "self_oriented_longitudinal_beta": .08,
        "socially_prescribed_longitudinal_beta": .13,
        "note": "Baseline r and prospective beta are different estimands; prospective beta controls baseline depression and neuroticism. Facets are not pooled higher-order dimensions."},
    "limburg2017": {
        "doi": "10.1002/jclp.22435", "source": "author-uploaded manuscript, Table 2, depressive symptoms row; published version Table 3",
        "verified_fulltext": "https://www.researchgate.net/publication/311939754_The_Relationship_Between_Perfectionism_and_Psychopathology_A_Meta-Analysis_Perfectionism_and_Psychopathology",
        "concerns_depression_r": .39, "strivings_depression_r": .11,
        "concerns_adjusted_beta": .42, "strivings_adjusted_beta": -.08,
        "note": "Cross-sectional symptoms, not diagnosis; adjusted beta from two-predictor regression is not partial r."}}


def cohort(rng, cost=.8, n=2000, tasks=800):
    tau = rng.uniform(.5, .95, n)
    lam = rng.uniform(.1, 3.0, n)
    def z(x):
        return (x - x.mean()) / x.std()
    strivings = z(tau) + .5 * rng.standard_normal(n)
    concerns = z(lam) + .5 * rng.standard_normal(n)
    h = avoidance(rng.standard_normal((tasks, n)), tau, lam, cost=cost)
    depression = -h["mood"][-200:].mean(axis=0)
    procrastination = 1 - h["attempt"].mean(axis=0)
    correlations = {}
    for predictor, x, control in [("strivings", strivings, concerns), ("concerns", concerns, strivings)]:
        for target, y in [("depression", depression), ("procrastination", procrastination)]:
            correlations[predictor + "_" + target] = {
                "r": correlation(x, y), "partial_r": correlation(x, y, control)}
    return {"settings": {"n": n, "tasks": tasks, "tau_range": [.5, .95], "lambda_range": [.1, 3.0],
                         "cost": cost, "questionnaire_noise_sd": .5, "mood_average_last": 200,
                         "independent_latent_traits": True, "outcomes": "negative mean mood; fraction of all tasks avoided"},
            "correlations": correlations, "score_overlap_r": correlation(strivings, concerns),
            "mean_avoidance": float(procrastination.mean()),
            "data": {"tau": tau.tolist(), "lambda": lam.tolist(), "strivings": strivings.tolist(),
                     "concerns": concerns.tolist(), "depression_proxy": depression.tolist(),
                     "procrastination_proxy": procrastination.tolist()}}


def main():
    rng = np.random.default_rng(306)
    cost, tasks, reps = .8, 600, 96
    grid = np.linspace(0, 3.2, 65)
    fig, axes = plt.subplots(3, 1, figsize=(6.0, 6.8), constrained_layout=True)
    sweep = []
    for tau, color, label in [(.5, HEALTHY, "Balanced"), (.9, PERFECTIONIST, "Perfectionist")]:
        lambdas = np.repeat(grid, reps)
        h = avoidance(rng.standard_normal((tasks, len(lambdas))), tau, lambdas, cost=cost)
        rates = h["attempt"].mean(axis=0).reshape(len(grid), reps).mean(axis=1)
        threshold = float((success_rate(tau) + cost) / (1 - success_rate(tau)))
        axes[0].plot(grid, rates, color=color, label=rf"{label}, $\tau={tau:g}$")
        axes[0].axvline(threshold, color=color, ls=":", lw=1)
        sweep.append({"tau": tau, "lambda": grid.tolist(), "attempt_rate": rates.tolist(),
                      "initial_belief_tipping_lambda": threshold})
    axes[0].set(title="(a) Attempt fraction and failure weight", xlabel=r"Failure weight $\lambda$",
                ylabel="Attempt fraction", ylim=(-.03, 1.07))
    axes[0].legend(loc="center left", fontsize=7)
    axes[0].text(.03, .06, "Dotted: initial-belief threshold", transform=axes[0].transAxes, fontsize=7)

    demo = avoidance(np.random.default_rng(307).standard_normal((500, 1)), .9, 1.8,
                     initial_s=expectile(.9), initial_p=.6, cost=cost)
    t = np.arange(1, 501)
    axes[1].plot(t, demo["standard"][:, 0], color=PERFECTIONIST, label="Standard S")
    axes[1].plot(t, demo["belief"][:, 0], color=EXTRA, label="Success belief p̂")
    avoided = np.flatnonzero(demo["attempt"][:, 0] == 0)
    first_avoid = int(avoided[0]) if len(avoided) else None
    if first_avoid is not None:
        axes[1].axvspan(first_avoid + 1, 500, color=PERFECTIONIST, alpha=.10)
        axes[1].text(first_avoid + 10, .8, "No attempts:\nS and p̂ freeze", fontsize=8)
        assert np.ptp(demo["standard"][first_avoid:, 0]) == 0
        assert np.ptp(demo["belief"][first_avoid:, 0]) == 0
    axes[1].set(title="(b) Standard and success belief in one run", xlabel="Task", ylabel="Standard / belief")
    axes[1].legend(loc="center right", fontsize=7)

    intervention_task, length, people = 100, 700, 600
    noise = rng.standard_normal((length, people))
    interventions = {}
    for name, post_tau, post_lam, color in [("No change", .9, 2, INK_2),
                                           ("Flexible standards", .5, 2, HEALTHY),
                                           ("Self-compassion", .9, .1, TREATED)]:
        tau = np.full((length, 1), .9)
        lam = np.full((length, 1), 2.0)
        tau[intervention_task:] = post_tau
        lam[intervention_task:] = post_lam
        h = avoidance(noise, tau, lam, initial_s=expectile(.9), initial_p=.2,
                      initial_m=-cost, cost=cost)
        curve = h["mood"].mean(axis=1)
        # Dashed flexible-standards line coincides with the unchanged case.
        axes[2].plot(np.arange(length), curve, color=color,
                     ls="--" if name == "Flexible standards" else "-", label=name)
        interventions[name] = {"post_tau": post_tau, "post_lambda": post_lam,
                                "late_mood": float(h["mood"][-200:].mean()),
                                "post_attempt_rate": float(h["attempt"][intervention_task:].mean()),
                                "mood_curve": curve.tolist()}
    axes[2].axvline(intervention_task, color=INK_2, ls=":", lw=.9)
    axes[2].set(title="(c) Mean mood after a parameter change", xlabel="Task",
                ylabel="Mean mood", ylim=(-.92, .55))
    axes[2].legend(loc="upper left", fontsize=7)
    style.save(fig, "sim3_avoidance")

    c = cohort(np.random.default_rng(308))
    # A small sensitivity check. No parameter was optimized against literature.
    sensitivity = []
    for extra_cost in [.6, 1.2]:
        cc = cohort(np.random.default_rng(308), cost=extra_cost)
        sensitivity.append({"cost": extra_cost, "correlations": cc["correlations"]})

    fig, axes = plt.subplots(2, 1, figsize=(5.5, 5.0), constrained_layout=True)
    for ax, target, title in [(axes[0], "depression", "(a) Low mood"),
                               (axes[1], "procrastination", "(b) Avoidance and procrastination")]:
        for i, (trait, color) in enumerate([("strivings", HEALTHY), ("concerns", PERFECTIONIST)]):
            row = c["correlations"][trait + "_" + target]
            ax.plot([row["r"], row["partial_r"]], [i + .10, i - .10], color=color, lw=.8)
            ax.scatter(row["r"], i + .10, marker="o", color=color, s=35, label="Synthetic cohort r" if i == 0 else None)
            ax.scatter(row["partial_r"], i - .10, marker="s", facecolor="white", edgecolor=color,
                       s=30, label="Synthetic cohort partial r" if i == 0 else None)
            if target == "procrastination":
                published = PUBLISHED["sirois2017"][trait + "_procrastination_r"]
                ci = PUBLISHED["sirois2017"][trait + "_ci"]
            else:
                published = PUBLISHED["limburg2017"][trait + "_depression_r"]
                ci = [.09, .14] if trait == "strivings" else [.37, .41]
            ax.errorbar(published, i, xerr=[[published-ci[0]], [ci[1]-published]],
                        marker="D", color=INK_2, ms=4, capsize=2,
                        label="Published pooled r (95% CI)" if i == 0 else None)
        ax.axvline(0, color=INK_2, ls=":", lw=.9)
        ax.set(title=title, yticks=[0, 1], yticklabels=["Strivings", "Concerns"],
               xlim=(-.35, .85), ylim=(-.5, 1.5), xlabel="Correlation")
    axes[0].legend(loc="upper center", fontsize=6.8, ncol=1, bbox_to_anchor=(.55, 1.04))
    style.save(fig, "sim3_cohort")
    style.save_results("sim3_avoidance", {
        "settings": {"seed": 306, "cohort_seed": 308, "gain": .04, "eta": .03, "prior_tasks": 40,
                     "cost": cost, "sweep_tasks": tasks, "sweep_reps": reps,
                     "intervention_task": intervention_task, "intervention_people": people,
                     "stuck_p": .2, "stuck_tau": .9, "stuck_lambda": 2,
                     "self_compassion_lambda": .1, "flexible_tau": .5,
                     "avoidance_mood_outcome": "-c"},
        "sweep": sweep, "freeze_first_task": first_avoid + 1 if first_avoid is not None else None,
        "freeze_demo": {k: v[:, 0].tolist() for k, v in demo.items()},
        "interventions": interventions, "cohort": c, "sensitivity": sensitivity,
        "published": PUBLISHED,
        "limitations": ["No fitted parameters or validated questionnaire/depression model.",
                        "Independent latent traits omit the empirical overlap of strivings and concerns.",
                        "Deterministic gate is absorbing; lowering tau alone cannot resume attempts.",
                        "Avoidance payoff -c caps low mood in people who stop completely.",
                        "Fixed-gain analytic comparisons are small-gain approximations."]})


if __name__ == "__main__":
    main()
