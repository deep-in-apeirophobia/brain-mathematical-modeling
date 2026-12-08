"""Reproduce figures/JSON and generate every report number. No external downloads.

Run: cd simulations && nix-shell --run "python run_all.py"
Use --macros to regenerate only LaTeX numbers from existing JSON.
"""

import importlib
import json
import sys
import time
import style

SIMS = ["sim1_ratchet", "sim2_mood", "sim3_avoidance", "model_schematic"]


def load(name):
    return json.loads((style.RES_DIR / f"{name}.json").read_text())


def f2(x):
    return f"{x:.2f}".replace("-", "−")


def write_macros():
    s1, s2, s3 = (load(name) for name in SIMS[:3])
    m = {}
    for tag, name in [("Balanced", "balanced"), ("Perfectionist", "perfectionist")]:
        row = s1["groups"][name]
        for key, suffix in [("tau", "Tau"), ("analytic_p", "P"), ("expectile", "Expectile"),
                            ("pre_success", "Pre"), ("boost_success", "Boost"), ("late_success", "Late")]:
            m["Sim" + tag + suffix] = f2(row[key])
    for key, value in [("SimJumpTask", s1["settings"]["jump_task"]),
                        ("SimTasks", s1["settings"]["tasks"]),
                        ("SimTrajectoryPeople", s1["settings"]["people"]),
                        ("SimCohortN", s3["cohort"]["settings"]["n"]),
                        ("SimCohortTasks", s3["cohort"]["settings"]["tasks"]),
                        ("SimPriorTasks", s3["settings"]["prior_tasks"]),
                        ("SimInterventionTask", s3["settings"]["intervention_task"]),
                        ("SimFreezeTask", s3["freeze_first_task"])]:
        m[key] = str(value)
    m.update({"SimSkillJump": f2(s1["settings"]["mu_after"]),
              "SimBaseMu": f2(s1["settings"]["mu_before"]),
              "SimBaseSigma": f2(s1["settings"]["sigma"]),
              "SimBoostWindow": str(s1["settings"]["boost_window"]),
              "SimLateWindow": str(s1["settings"]["late_window"]),
              "SimStationaryTasks": str(s1["settings"]["stationary_tasks"]),
              "SimTrajectoryGain": f2(s1["settings"]["gain"]),
              "SimSweepGain": f2(s2["settings"]["gain"]),
              "SimAvoidGain": f2(s3["settings"]["gain"]),
              "SimMoodEta": f2(s3["settings"]["eta"]),
              "SimCost": f2(s3["settings"]["cost"]),
              "SimScaleError": f"{s2['max_abs_error']:.3f}",
              "SimScaleCombos": str(len(s2["dots"])),
              "SimSweepTasks": str(s2["settings"]["tasks"]),
              "SimSweepBurn": str(s2["settings"]["burn_in"]),
              "SimSweepPeople": str(s2["settings"]["people_per_dot"]),
              "SimQuestionnaireNoise": f2(s3["cohort"]["settings"]["questionnaire_noise_sd"]),
              "SimCohortMeanAvoid": f2(s3["cohort"]["mean_avoidance"]),
              "SimScoreOverlap": f2(s3["cohort"]["score_overlap_r"]),
              "SimStuckP": f2(s3["settings"]["stuck_p"]),
              "SimStuckLambda": f2(s3["settings"]["stuck_lambda"]),
              "SimCompassionLambda": f2(s3["settings"]["self_compassion_lambda"]),
              "SimFlexibleTau": f2(s3["settings"]["flexible_tau"]),
              "SimAvoidSweepTasks": str(s3["settings"]["sweep_tasks"]),
              "SimAvoidSweepReps": str(s3["settings"]["sweep_reps"]),
              "SimCohortTauLo": f2(s3["cohort"]["settings"]["tau_range"][0]),
              "SimCohortTauHi": f2(s3["cohort"]["settings"]["tau_range"][1]),
              "SimCohortLambdaLo": f2(s3["cohort"]["settings"]["lambda_range"][0]),
              "SimCohortLambdaHi": f2(s3["cohort"]["settings"]["lambda_range"][1])})
    for tag, row in zip(["Balanced", "Perfectionist"], s3["sweep"]):
        m["Sim" + tag + "AvoidThreshold"] = f2(row["initial_belief_tipping_lambda"])
    for name, tag in [("No change", "NoChange"), ("Flexible standards", "Flexible"), ("Self-compassion", "Compassion")]:
        row = s3["interventions"][name]
        m["Sim" + tag + "Mood"] = f2(row["late_mood"])
        m["Sim" + tag + "Attempt"] = f2(row["post_attempt_rate"])
    for trait, short in [("strivings", "Strivings"), ("concerns", "Concerns")]:
        for outcome, tag in [("depression", "Mood"), ("procrastination", "Avoid")]:
            row = s3["cohort"]["correlations"][trait + "_" + outcome]
            m["Sim" + short + tag + "R"] = f2(row["r"])
            m["Sim" + short + tag + "Partial"] = f2(row["partial_r"])
    # Published values are macros too, but remain clearly labelled as literature.
    pub = s3["published"]
    for macro, study, key in [
        ("SimPublishedStrivingsAvoid", "sirois2017", "strivings_procrastination_r"),
        ("SimPublishedConcernsAvoid", "sirois2017", "concerns_procrastination_r"),
        ("SimPublishedStrivingsMood", "limburg2017", "strivings_depression_r"),
        ("SimPublishedConcernsMood", "limburg2017", "concerns_depression_r"),
        ("SimPublishedStrivingsBeta", "limburg2017", "strivings_adjusted_beta"),
        ("SimPublishedConcernsBeta", "limburg2017", "concerns_adjusted_beta"),
        ("SimSmithStandardsR", "smith2016", "personal_standards_depression_r"),
        ("SimSmithCriticismR", "smith2016", "self_criticism_depression_r"),
        ("SimSmithStandardsBeta", "smith2016", "personal_standards_longitudinal_beta"),
        ("SimSmithSocialBeta", "smith2016", "socially_prescribed_longitudinal_beta")]:
        m[macro] = f2(pub[study][key])
    assert all(k.isalpha() for k in m)
    lines = ["% Generated from JSON by simulations/run_all.py. Do not edit."]
    lines += [f"\\newcommand{{\\{k}}}{{{v}}}" for k, v in m.items()]
    (style.RES_DIR / "macros.tex").write_text("\n".join(lines) + "\n")
    style.save_results("macro_values", m)
    print(f"Wrote {len(m)} macros.")


def main():
    start = time.perf_counter()
    if "--macros" not in sys.argv:
        for name in SIMS:
            print(f"Running {name}...", flush=True)
            importlib.import_module(name).main()
    write_macros()
    print(f"Finished in {time.perf_counter() - start:.1f} s.")


if __name__ == "__main__":
    main()
