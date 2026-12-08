"""Post-hoc diagnostic variant U1.1 (CHANGES.md #1): nominal eta x 3, all other values frozen.

The readout thresholds and the sgACC fold shift are re-derived with the frozen rules (calibrate.py: H3 and the
healthy-reference thresholds) because they are rules applied to the model's own healthy population.
Writes params_U1.1.json and results/calibration_report_U1.1.json.

Usage: nix-shell --run "python prototype/u1_1_params.py"
"""

import json
import os
import sys
from pathlib import Path

sys.dont_write_bytecode = True
os.environ.setdefault("OMP_NUM_THREADS", "1")
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import calibrate as cal  # noqa: E402
import model_u1 as u1  # noqa: E402


def main():
    P = u1.load_params()
    P["version"] = "U1.1"
    P["frozen_sha256_of_U1"] = u1.sha256(HERE / "frozen_params.json")
    P["traits"]["eta"] = 3.0 * P["traits"]["eta"]
    P["fast"]["th_S"] = P["fast"]["th_S_modelB_geometry"]
    P, h3 = cal.healthy_branch_rule(P)
    P, rep = cal.checks(P)
    rep["H3_healthy_population_branch"] = h3
    rep["S_fold_positions_at_rest_trait_mean"] = cal.fold_positions_at_rest(P)
    P["derived"]["S_fold_at_rest"] = rep["S_fold_positions_at_rest_trait_mean"]
    P, summ = cal.thresholds(P)
    rep["healthy_reference_population"] = summ
    rep["healthy_trait_mean_15y"] = cal.healthy_course_check(P)
    P["calibration_notes"] = P.get("calibration_notes", []) + [
        "U1.1 (post-hoc, CHANGES.md #1): eta x 3; H3 shift and thresholds re-derived with the frozen rules."]
    (HERE / "params_U1.1.json").write_text(json.dumps(P, indent=1, sort_keys=True))
    (HERE / "results" / "calibration_report_U1.1.json").write_text(json.dumps(rep, indent=1))
    print(json.dumps(dict(readout=P["readout"], derived=P["derived"], th_S=P["fast"]["th_S"], h3=h3,
                          healthy=rep["healthy_trait_mean_15y"], rodent=rep["rodent"],
                          ref_rates=summ["readout_rates_in_reference_population"],
                          single_N=rep["single_stressor_N_excursion_fraction_day+1..+3"],
                          slow_spread=rep["slow_final_spread_u0.05"]), indent=1))


if __name__ == "__main__":
    main()
