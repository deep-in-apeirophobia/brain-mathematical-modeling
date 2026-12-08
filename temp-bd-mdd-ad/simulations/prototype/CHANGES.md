# Post-hoc changes log

Changes to the model, a parameter or a readout made after an outcome simulation had been seen. Each entry gives what
changed, why, and which result prompted it. Results of a changed model are labelled U1.1, U1.2, …. Results of U1 stay
in the report.

Changes made during calibration, before any outcome run, are not post-hoc. They are listed in PROVENANCE.md
("Calibration iterations").

| # | Version | What changed | Why | Prompted by |
| --- | --- | --- | --- | --- |
| 1 | U1.1 (diagnostic variant, not a prediction) | Nominal sensitisation gain η × 3 (0.403 → 1.209). Everything else frozen. The readout thresholds (θ_N, θ_V, θ_D) and the sgACC fold shift (rule H3) are re-derived under the same frozen rules, because they are rules applied to the model's own healthy population, not values. | Simulation 1 found no persistence of threat output after stress in U1 (return below θ_N on day +1 in every cell). Without persistence, the AD → MDD question cannot be posed. η × 3 is the largest round multiplier that keeps the trait-mean subject monostable (bistability at the trait mean needs × 3.36). About 29 % of η draws then have a second, anxious rest state. | Simulation 1 (U1) results: S1.1 and S1.2 failed. Logged before any Simulation 2 or 3 result of U1 was seen. |
| 2 | U1 (analysis change, model unchanged) | Post-hoc mediation analysis (`sim2_mediation_posthoc.py`): the four replays start on the AD onset day, in subjects whose first depressive episode comes after AD onset (≥ 2 years follow-up). | The pre-registered mediation (start on the day AD becomes diagnosable, in subjects with no prior depressive episode) matched no subject. All 198 AD subjects had a depressive episode before that day: 100 before AD onset, 98 within the 180-day qualifying run. | Simulation 2 (U1) mediation output: n_matched = 0. |

Consequences of change 1, stated before running it:

- It breaks a calibration constraint. η·q(10 d) becomes ≈ 0.9 or more instead of 0.30, i.e. BLA-relayed drive rises by
  90 %+ after 10 days of immobilisation stress, against the ~30 % morphology-derived value.
- The rodent kinetics of q (t90, 21-day retention) are not re-fitted, so they no longer hold exactly.
- U1.1 is therefore target-informed for target 1 (persistent anxiety exists by construction of the choice). Its
  Simulation 2 results (order of onset, conversion, mediation) are a conditional diagnostic: "if anxiety persisted,
  what would the rest of U1 do?". They are not out-of-sample predictions.
- U1.1 runs: Simulation 1 (trait mean and sampled traits; full, q frozen, avoidance off, feedback-cut null) and
  Simulation 2 primary configuration with mediation. Simulation 3 is not re-run, because η does not enter the reward
  controller.

Re-derivation under U1.1 (`u1_1_params.py` → `params_U1.1.json`, `results/calibration_report_U1.1.json`):

- About 30 % of the unstressed reference population (hassles only, no chronic stress) settles in the anxious state.
  Reference N: mean 0.33, SD 0.31, bimodal, against 0.09 and 0.07 in U1. The frozen percentile rule therefore puts the
  threat threshold at the anxious level: θ_N = 0.874 (U1: 0.266).
- Rule H3 needs a larger sgACC shift (δ = 0.346; U1: 0.098) to keep 97.5 % of unstressed draws on the low S branch.
- Trait-mean subject: still a unique state and no readout in 15 years. Single 1-day stressor: 4.1 % of the threat
  excursion left on day +1 (U1: 1.4 %). Rodent checks: η·q(10 d) = 0.95, 83 % of q retained 21 d after stress.
- No further change was made to U1.1. Its Simulation 1 and 2 results use these re-derived thresholds, as stated above.
