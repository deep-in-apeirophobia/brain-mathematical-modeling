# MDD-revised

A revision of the eight-region Wilson–Cowan depression model in `../mdd/`. The original code and its saved results are imported read-only and left unchanged.

The readable report is `report/index.html`. This file is the map of the code and the short version of the results. Nothing here is clinical advice.

## What changed and why

The original report treated λ ≈ .74 as the point where the circuit can hold a depressive state. It is the boundary for one readout: the amygdala staying above .15 after a 3.0 pulse, with no noise, at a 0.5 ms Euler step. Three questions were being answered with one number:

| Question | Answer in the original circuit |
|---|---|
| Can a pulse get the amygdala into a high state, without noise? | From λ = .7142 (1.5 pulse) or .7342 (3.0 pulse) |
| Is the joint ACC and amygdala state locally stable? | From λ = .2543, at a Hopf point |
| Does the state last under the model's own noise? | ACC late-high in half of trials near λ = .85, amygdala near .91 |

The revision adds one recovery variable `a` (see below), an explicit observation model, and tests against published amygdala curves and open participant-level mood data.

## Revised equations

```
tau_E dE_j/dt = -E_j + (1 - E_j) S_E(h_j) + tau_E sigma xi_j      (E, I clipped to [0, 1])
h_j           = c_j E_j - 10 I_j + P_j + sum_k W_jk E_k + u_j(t) - g a [j in {ACC, AMY}]
tau_I dI_j/dt = -I_j + (1 - I_j) S_I(8 E_j - 3 I_j + sum_k V_jk E_k)
tau_a da/dt   = max(0, max(E_ACC, E_AMY) - 0.05) - a
```

`g = 0` is the original circuit. `g = 2`, `tau_a = 5 s` and the `.05` dead zone are hand-set. Everything else is inherited from `mdd/simulations/wc_mdd.py`.

Observation model for BOLD: AMY activity convolved with a double-gamma kernel, sampled at scan midpoints, passed through a five-point `[1,2,3,2,1]/9` temporal filter, with each trial referenced to its own first scan and one non-negative scale fitted.

## Results in brief

- **Access, stability and persistence are three boundaries** (`results/access.json`, `deterministic.json`, `grid.json`, `stability/`). At λ = .50 there are 319 equilibria, 10 stable (rest, 2 ACC-only, 3 AMY-only, 4 joint), plus a stable 5.8 Hz oscillation.
- **Stable is not lasting** (`results/from_high.json`). Started on the joint equilibrium at λ = .50, all 192 noisy trials were quiet within 9 s, mean joint spell 0.18 s.
- **A stronger pulse can do less** (`results/swap.json`). At λ = .72 the 1.5 pulse leaves AMY high and the 3.0 pulse does not. Swapping only AMY's inhibitory activity at pulse offset reverses both. The effect is gone at the model's full noise.
- **Offset shape matters** (`results/extras.json`). At λ = .50 a tapered offset reaches the joint state, its time reverse does not.
- **Recurrence makes persistence, tonic drive sets whether it needs an event** (`results/factorial.json`). Reward gain is independent of persistence by construction.
- **Weak local inhibition can imitate recurrence on training signatures** (`results/rivals.json`). Distraction separates them, a repeat pulse does not.
- **The recovery variable shortens noisy dwell from 9.0 s to 2.7 s** (`results/single.json`) and predicts a second-pulse deficit beyond a ceiling account (`results/paired.json`, `reset.json`). It does not remove the stable joint equilibrium at g = 2 (`revised_branches/`).
- **Siegle 2007, digitized** (`results/rescore.json`). Late-scan error under the back-to-back trial train: brief 200 ms response .006, revised .042, original .195, against a sampling error of at least .03. The simplest candidate fits best under the default assumptions. The ranking of brief, decay and revised depends on the kernel peak and on sub-scan timing (`results/timing.json`); the original is last throughout.
- **Siegle 2002, digitized** (`results/transfer.json`). The depressed-minus-control response grows late (+.196). With the 2007 trial-train scales the revised model predicts −.008, the brief and decay responses about zero, and the original circuit +.86. No candidate reproduces it, and it is a failure of the revision.
- **Mood recovery, 51 participants** (`recovery_data/`). One leaky integrator forecasts the held-out block. A second time constant adds −.004 RMSE. No group difference in held-out error. Group-level time constant 114 s (MDD) against 66 s (HV), ratio 1.7 [1.0, 2.6]; other fits give 1.6 to 2.6 and two of four intervals exclude 1. Input is confounded with group, and with the `rpe` column as input the integrator does not beat the block-1 mean.
- **Reward task, 83 participants** (`reward/`). Choices are not in the public files, so reward sensitivity, learning and perseveration cannot be separated. No circuit parameter was set from it.
- **Slow loop** (`results/extras.json`, `slow.json`). With ρ = .7 the session-to-session loop becomes self-sustaining only above α ≈ .34 [.26, .48]. ρ and α are unconstrained by data.

## Files

| Path | Content |
|---|---|
| `circuit.py`, `kernel.c` | Simulator (Euler–Maruyama in C through ctypes), parameter overrides, intervals |
| `mapping.py` | Access thresholds by step size, entry and dwell grid, factorial, convergence, legacy reproduction |
| `deterministic.py`, `swap.py`, `offset.py`, `extras.py` | Adaptive access boundary, pulse sweep, inhibition swap, pulse-shape controls, slow-loop condition, coupled step check |
| `paired.py`, `rivals.py`, `slow.py`, `revised_stability.py` | Repeat pulse, distraction, weak-inhibition rival, slow loop, escape from the joint state |
| `rescore.py`, `timing.py` | Headline test on Siegle 2007 under the trial train, and its sub-scan timing check |
| `empirical.py` | Digitization, kernel, and the first isolated-trial comparison (superseded, kept for the record) |
| `transfer.py` | Siegle 2002 cross-study challenge |
| `validate.py` | Independent check of all 319 equilibria at λ = .50 against the original vector field |
| `stability/` | Equilibrium continuation of the original circuit, with its own README and tests |
| `revised_branches/` | Equilibria of the 17-variable revised circuit, with its own README and tests |
| `evidence/`, `benchmark/` | Figure digitization of Siegle 2002 and 2007 with provenance |
| `recovery_data/` | OpenNeuro ds003709 mood recovery, group analysis and participant-level held-out test |
| `reward/` | OpenNeuro ds005356 reward benchmark |
| `results/` | Aggregate JSON outputs |
| `report/` | `build.py` assembles `index.html` from `template.html`, `lib.js`, `app.js` and the results |
| `DESIGN.md` | Design choices made before running, and the corrections after independent review |

## Run

```sh
./run -m unittest test_circuit test_rescore
./run mapping.py; ./run deterministic.py; ./run swap.py; ./run offset.py
./run paired.py; ./run rivals.py; ./run slow.py; ./run revised_stability.py
./run empirical.py; ./run rescore.py; ./run timing.py; ./run transfer.py; ./run extras.py; ./run validate.py
./run report/build.py
```

`./run` is `uv run --no-project --with numpy==2.6.0 --with scipy==1.18.1 python` with single-threaded BLAS. A C compiler must be on the path. `stability/`, `revised_branches/`, `recovery_data/` and `reward/` have their own run notes.

## Data handling

Participant-level files from OpenNeuro are downloaded to a temporary directory outside the repository. Only aggregates are written here. The Siegle targets are group means digitized from published figures.

## Limits

- Exploratory. The published figures and the original results were visible when design choices were made.
- The amygdala targets are two group-mean curves without per-scan error bars.
- Noise amplitude, the kernel and the recovery parameters are not calibrated to data, and each moves the empirical score.
- Circuit time is in seconds. Nothing here estimates the length of a depressive episode.
