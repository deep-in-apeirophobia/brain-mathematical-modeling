# Reward benchmark: OpenNeuro ds005356

**The public files cannot separate reward sensitivity, learning and choice perseveration, because they do not record which item was chosen.** Feedback still shows that people learned the task. Held-out feedback does not favour reinforcement learning (RL) over a practice curve that ignores feedback, and no link to depression survives correction.

All numbers are in `results.json` (aggregates only). Brackets are 95% intervals from resampling participants. The analysis is exploratory and was not preregistered.

## What is in the data

- 84 event files. One has 4 usable trials and is excluded, leaving 83 people (47 MDD, 36 control) and 18,885 feedback trials. The workbook lists 90 people; 6 have no event file. The paper analyses 81, and I did not reproduce its exclusions.
- Each trial has a cue pair (AB, CD or EF, in either screen order) and win or loss. There are **no left/right response events**. The authors' scripts read choices from `*_PST_MEG_BEH.mat` files that are not in the dataset. The unscanned test phase is missing too.
- The [preprint](https://www.biorxiv.org/content/10.1101/2024.04.18.590159v1.full) gives the schedule: .8/.2, .7/.3, .6/.4. So P(win) = 1 − p + (2p − 1) × P(better item chosen), and choice can be treated as hidden. This assumes independent draws from that schedule.
- 940 of 19,908 cues (4.7%) have no usable feedback. The models average over the missing outcome.
- 13 wins followed 1 ms later by a loss are read as losses (8 then 9 as trigger lines rise).

## What can be identified

- **Reward sensitivity and choice consistency:** not separable in this model, even with choices. Multiplying reward size by ρ and dividing β by ρ leaves every choice probability unchanged. β below means their product.
- **Choices:** at 70% accuracy, feedback carries 32% (AB), 14% (CD) and 3% (EF) of the information about accuracy that the choices would.
- **Recovery:** 8 simulated cohorts using the real cue sequences.

| Correlation of true and estimated value | Choices hidden (as here) | Choices visible |
|---|---|---|
| Learning rate | .30 | .70 |
| β | .62 | .84 |
| Perseveration | .25 | .89 |
| Runs detecting real perseveration | 2 of 8 | 8 of 8 |

When RL without perseveration was true, it beat the practice curve clearly in only 3 of 8 runs. The null results below are therefore weak evidence of absence.

## Held-out feedback

Ten participant folds. Each trial is predicted from that person's earlier feedback and a population distribution fitted to other people. Gains are log loss in nats per trial; positive favours the first model.

| Comparison | Gain |
|---|---|
| Constant accuracy per person vs one win rate per pair | .0053 [.0030, .0078] |
| Practice curve vs constant accuracy | .0015 [.0008, .0023] |
| RL vs constant accuracy | .0016 [.0005, .0028] |
| **RL vs practice curve** | **.0001 [−.0008, .0011]** |
| **RL + perseveration vs RL** | **.0005 [−.0002, .0016]** |
| Separate win/loss learning rates vs one rate | .0013 [.0001, .0029] |

The last row is not a robust finding. Two people with AB win rates below .4 drive it; without them it is .0006 [−.0001, .0017]. That exclusion was chosen after seeing the result.

## Depression

Models adjust for age, sex and education. MDD had lower feedback-implied accuracy, −.46 SD [−.91, −.00], with p = .048 before and .77 after Holm correction over 18 tests. Nothing survived correction. Adding behaviour to demographics changed held-out BDI error from 14.06 to 13.83 points; the gain's interval includes zero.

## Cue-to-feedback latency

This is response time plus the published 300–500 ms jitter, so it is an observed behaviour. It is not a measure of choice or learning rate.

- Responses were about 5% faster after a loss than after a win (log coefficient −.051 [−.063, −.038]), and faster when the same display repeated (−.052 [−.073, −.031]). The second effect is stimulus repetition, not choice perseveration.
- The last outcome improved prediction in new people (MSE gain .0006 [.0003, .0009] on a baseline of .066). Longer outcome history was borderline (.0003 [.0000, .0005]).
- None of these effects clearly differed between MDD and control.

## Use in the circuit model

These results do not support setting a ventral striatal Wilson–Cowan parameter. They contain no neural measurement, and α, β and perseveration are not individually recoverable here. The authors' `BEH.mat` files would supply the choices. Separating reward sensitivity from β would also need varied reward sizes or a separate liking measure.

## Method notes

- RL: Q starts at .5, updates the chosen item, and uses a softmax on the Q difference plus κ for the last item chosen in that pair. Hidden choices are summed over with a 128-particle filter, which `test_latent_rl.py` checks against exact enumeration. A 512-particle rerun gave the same conclusions.
- Population distributions are weights on a fixed parameter grid, fitted by EM. Grid limits affect individual estimates.
- Intervals do not include the uncertainty from refitting, and the latency intervals ignore fold choice.
- The win/loss-rate check used 12 simulated cohorts per scenario.

## Run

Participant files must stay outside git; `fetch.py` refuses a destination inside a work tree. It downloads event tables and the questionnaire workbook only.

```sh
export NUMBA_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
export SSL_CERT_FILE=/etc/ssl/certs/ca-certificates.crt   # NixOS with uv's Python
D=$(mktemp -d)
py() { uv run --no-project --python 3.12 --with numba --with numpy --with pandas --with openpyxl --with scipy python "$@"; }
py test_latent_rl.py
py fetch.py $D/data
py benchmark.py feedback $D/data $D/out
py benchmark.py latency $D/data $D/out
for k in 0 1 2 3 4 5 6 7; do py benchmark.py recovery $D/data $D/out $k; done
for k in 0 1 2 3 4 5 6 7 8 9 10 11 12; do py benchmark.py asymmetry $D/data $D/out $k; done
py benchmark.py merge $D/data $D/out
```

Stages are independent before `merge`. Each process peaked below 400 MB when checked.

Sources: [dataset, CC0](https://doi.org/10.18112/openneuro.ds005356.v1.5.0), [paper](https://doi.org/10.1016/j.bpsc.2024.11.002) (task details were read in the preprint, because the journal version was not accessible).
