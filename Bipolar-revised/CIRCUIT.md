# The revised fast circuit

`circuit.py` turns two slow drives into two symptom levels.

```python
from circuit import readout
symptoms = readout(drives)   # (..., 2) -> (..., 2), columns (D, M), all in [0, 1]
```

- `drives[..., 0]` is the depression drive d. It is Model B's `s`: a current 0.8 d into sgACC.
- `drives[..., 1]` is the activation drive a. It is Model B's `m`: a current a into VTA.
- Drives outside [0, 1] are clipped. NaN or infinite drives raise `ValueError`.
- The first call solves the circuit on a 201 × 201 grid (a few seconds). Later calls interpolate: 4–14 million readouts per second in batches of 10,000 on this laptop.

The fast circuit is Model B's ten populations, equations and bipolar parameters, imported from `bpd/simulations/model_b.py` without changes to that file. The revision changes one number: the three inhibitory outputs of sgACC are multiplied by 0.15.

| Weight | Target | Original | Revised |
| --- | --- | --- | --- |
| `w_SD` | VTA | 0.60 | 0.090 |
| `w_SV` | ventral striatum (VS) | 0.50 | 0.075 |
| `w_SI` | shared hub interneurons | 0.90 | 0.135 |

## Why the original cannot express a mixed state

**The slow layer keeps the two drives apart.** Activation suppresses `s` with weight `w_ms` = 6. In the 16 default two-year courses, `m` > 0.35 and `s` > 0.5 never occur together. While `m` > 0.35, `s` never exceeds 0.265.

**The fast circuit silences the reward loop.** With both drives set to 1 by hand, VTA still fires (0.752, against 0.960 under activation alone), but VS falls to 0.056 and the hub valuation pool to 0.009. Both are below their resting rates of 0.208 and 0.164. Joint M is 0.03.

**The published mood index cancels.** It subtracts sgACC from VTA. Its value at the joint corner of the original circuit is 0.30, close to rest (0.15), against −2.03 for depression and 2.34 for activation.

Both suppressions have to go. With the revised brakes but the original slow layer, `m` > 0.35 and `s` > 0.5 coincide on only 0.18 % of simulated time.

## Symptom scale

- **D** is sgACC activity above rest, divided by its range over the drive square.
- **M** is the mean of VTA, VS and hub valuation activity. Each is measured above rest and divided by its rise under activation alone.
- Both are floored at 0. Activity below rest counts as no symptom.

VTA alone would be a poor M, because it receives the activation drive directly and would report activation while the rest of the reward loop is silent.

## Calibration

The brake factor is the largest multiple of 0.05 (the smallest departure from Model B) for which joint M stays at or above 0.5 in 95 % of circuits with perturbed weights. I drew 300 circuits, with independent log-normal factors (SD 0.1) on the ten named fast weights. The weights that `model_b.py` writes as literal numbers were not perturbed.

| Brake factor | M at (1, 1) | 5th to 95th percentile |
| --- | --- | --- |
| 1 (original) | 0.03 | −0.11 to 0.06 |
| 0.6 | 0.14 | 0.09 to 0.16 |
| 0.4 | 0.24 | 0.20 to 0.30 |
| 0.3 | 0.35 | 0.29 to 0.72 |
| 0.25 | 0.46 | 0.35 to 0.86 |
| 0.2 | 0.68 | 0.43 to 0.92 |
| **0.15** | **0.85** | **0.55 to 0.95** |
| 0.1 | 0.92 | 0.71 to 0.98 |
| 0 | 1.00 | 0.98 to 1.01 |

The rule is a design requirement, chosen so that the model can express co-occurrence. I set it after looking at a first scan of brake values. No patient data entered it, and nothing here measures the brake in people.

## Behaviour

Rates at the corners of the drive square, revised circuit:

| Drives (d, a) | D | M | sgACC | VTA | VS | Hub valuation | Hub regulatory | Amygdala |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Rest (0, 0) | 0 | 0 | 0.119 | 0.350 | 0.277 | 0.244 | 0.312 | 0.054 |
| Depression (1, 0) | 0.975 | 0 | 0.922 | 0.288 | 0.202 | 0.141 | 0.364 | 0.155 |
| Activation (0, 1) | 0.031 | 1 | 0.145 | 0.970 | 0.792 | 0.890 | 0.146 | 0.178 |
| Both (1, 1) | 1 | 0.846 | 0.943 | 0.962 | 0.686 | 0.734 | 0.243 | 0.352 |

- **Graded.** D rises with d and M rises with a everywhere on the grid, without jumps. At (0.5, 0.5) the output is (0.61, 0.47).
- **Interaction.** Depression lowers M by up to 0.43. Activation raises D by up to 0.13, through hub inhibition and the amygdala.
- **Silent region.** Under depression, a weak activation drive only brings the reward loop back to rest. M leaves 0 at a = 0.11 for d = 0.5 and at a = 0.19 for d = 1. M is 0 on 10 % of the square, so a cannot be recovered from the symptoms there.
- **Depression alone still blunts reward activity,** less than before. It lowers VTA by 18 %, VS by 27 % and hub valuation by 42 %. The original lowers them by 82 %, 82 % and 96 %.

## Is the equilibrium a fair summary of the fast dynamics?

- **One equilibrium found.** From 32 starting states at each of 441 drive pairs, all runs ended within 1e-9 of each other. This is a numerical search. It is not a proof.
- **Stable.** The largest real part of the Jacobian's eigenvalues is −0.18 per τ_r over a 101 × 101 grid. With τ_r = 20 ms, the slowest mode decays in 110 ms. Giving each population its own time constant (0.2 to 5 times τ_r, 1000 draws at 36 drive pairs) produced no instability.
- **Fast.** After a step between corners, D settles to within 5 % in 68–89 ms and M in 98–274 ms. Overshoot stays below 0.2 %. Treating the circuit as instantaneous on a scale of days is safe.
- **Noisy windows agree.** With Model B's scan noise (0.05), 30-second averages differ from the equilibrium by at most 0.005 in D and 0.019 in M over a 5 × 5 grid. Much of the M difference is a small bias from curvature of the response function, so longer windows do not remove it.
- **Interpolation error** is at most 2.4e-5 over 4000 random drive pairs.

## Which connections matter

M at (1, 1), in units of the revised circuit's activity ranges:

| Circuit | Activation alone | Both drives |
| --- | --- | --- |
| Original | 0.95 | 0.07 |
| Only the VTA brake weakened | 0.93 | 0.14 |
| Only the VS brake weakened | 1.02 | 0.16 |
| Only the hub brake weakened | 1.01 | 0.10 |
| All but the VTA brake weakened | 1.04 | 0.39 |
| All but the VS brake weakened | 0.98 | 0.17 |
| All but the hub brake weakened | 0.99 | 0.26 |
| **Revised: all three** | **1.00** | **0.85** |
| Revised, no dopamine gain on VS | 0.33 | 0.28 |
| Revised, no VS → hub connection | 0.39 | 0.33 |
| Revised, no shared hub inhibition | 0.58 | 0.55 |
| Revised, healthy parameters | 1.03 | 0.86 |

No single brake explains the failure, and weakening any two is not enough. The reward loop does real work: without dopamine gain or the VS → hub connection, activation produces about a third of the response. The healthy parameters behave almost the same, so the bipolar parameter set is not what makes the mix possible.

The original's 0.07 here and 0.03 above are the same circuit on two scales. The smaller value divides by the original's own activity ranges.

**Task inputs.** Model B's reward cue (0.3 to VS, 0.2 to insula) raises VS by 0.137 at (1, 1) in the original and 0.249 in the revision. Hub valuation rises by 0.016 and 0.198. The faces response of the amygdala is similar (0.184 and 0.188).

## Original model, reproduced

Fresh runs match the saved results: simulation 1 exactly, and the stability limit and 16-course averages to the printed digits.

| Autonomous slow layer | Value |
| --- | --- |
| Reward-loop gain `g` | 1.6 |
| `tau_m`, `tau_a`, `tau_s` | 3, 15, 4 days |
| `k_a`, `w_s`, `theta_s`, `w_ms`, `stress` | 2, 5.5, 4, 6, 0 |
| Life events `tau_xi`, `sigma_xi` | 10 days, 0.12 |
| Bipolar fast parameters `b_VTA`, `g_AI`, `v_H`, `v_T` | 0.16, 1.3, 0.977, 0.985 |

| Output (16 courses of 2 years) | Original | Revised brakes, same slow layer |
| --- | --- | --- |
| Time manic / depressed | 16.9 % / 38.5 % | 28.5 % / 28.8 % |
| Episodes per year | 11.25 | 18.3 |
| Mean manic / depressed run | 10.2 / 28.0 days | 10.3 / 12.7 days |
| Correlation of `m` and `s` | −0.52 | −0.45 |
| Time with `m` > 0.35 and `s` > 0.5 | 0 | 0.18 % |

The euthymic point loses stability at g = 1.469 with a 32.1-day local period. The right-hand column is a control: the revised circuit cycles faster under the old slow layer and should not be paired with it.

## Limits

- **The circuit permits mixed states. It does not predict them.** How often they occur depends on the slow dynamics that supply d and a.
- **The brake factor is not identified.** Joint M changes quickly between factors of 0.3 and 0.1. A large, uniform cut is the simplest change that works; a brake that weakens only when activation is high would be an alternative.
- **The cost is weaker reward blunting in depression,** a feature the original was built to show. If that blunting is as strong as the original assumes, this revision understates it.
- **For forecasting, the circuit acts as a fixed smooth map** from two drives to two scores. Daily ratings alone are unlikely to tell it apart from a generic curve of similar shape, so compare against direct drives.
- **D and M are model activity on a 0–1 scale.** They are not rating-scale points and need an observation model.

## Reproduce

From `Bipolar-revised/`:

```sh
./run circuit.py                          # writes results/circuit.json, about a minute
./run -m pytest -q tests/test_circuit.py  # 17 tests
```
