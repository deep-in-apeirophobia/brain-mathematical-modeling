# Equilibria and stability of the original eight-region MDD model

Deterministic analysis of `mdd/simulations/wc_mdd.py` (`mdd(lam)`, no noise, no stimulus), λ in [0, 1].
The original code is imported read-only. Pulse access and stochastic dwell times are not covered here.

## Result

**The review's λ = .50 claim holds.** Its high state is (ACC, AMY, AI, mPFC) = (.480, .429, .413, .406) with leading
eigenvalue real part −30.53 /s. Rest has −50.41 /s. Both are stable.

**That high state is one of nine.** At λ = .50 the search finds 319 equilibria, 10 of them stable:

| Limbic class | Stable pattern (regions with E > .15, excluding MDT and VS) | max Re, 1/s | Stable for λ |
|---|---|---|---|
| neither | rest | −50.41 | 0 to 1 |
| ACC-only | ACC | −21.44 | .37935 to 1 |
| ACC-only | ACC + mPFC | −32.44 | .08678 to 1 |
| AMY-only | AMY | −2.14 | .48849 to 1 |
| AMY-only | AMY + AI | −8.20 | .34047 to 1 |
| AMY-only | AMY + AI + dlPFC | −8.80 | .40106 to 1 |
| joint | ACC + AMY + mPFC | −7.76 | .45883 to 1 |
| joint | **ACC + AMY + AI + mPFC (the review's state)** | −30.53 | .25430 to 1 |
| joint | ACC + AMY + mPFC + HPC | −2.88 | .39597 to 1 |
| joint | ACC + AMY + AI + mPFC + HPC | −3.22 | .28657 to 1 |

**A sustained oscillation also coexists at λ = .50.** It runs at 5.79 Hz. ACC, AMY, AI and dlPFC stay high and nearly
constant while mPFC swings by .36 around a mean of .16. It was followed by integration from λ ≈ .291 to ≈ .70. A
four-region test on time averages above .15 would count it as joint activity. Equilibria are therefore not the whole
attractor set.

**Boundaries.** There are 19 stable segments over [0, 1] (`results/stable_segments.csv`).

- Every active state that ends inside [0, 1] at its lower λ end does so at a Hopf point, not at a fold. All 19
  stability-bounding Hopf points are subcritical, at 13.5–17.2 Hz. Beyond 18 of them the test trajectories dropped to a
  different stable equilibrium. Beyond the lower end of S14 (λ = .67967) they entered the oscillation above.
- The review's brackets .488/.489 (AMY), .379/.380 (ACC) and .254/.255 (joint) are confirmed, and the joint one is a Hopf
  point at λ = .254304, 15.2 Hz. They belong to those specific patterns. ACC + mPFC stays stable down to .0868.
- Only two stable segments end at folds: S12 (ACC + AMY + AI, λ = .0537 to .0895) and S13 (ACC + AMY + AI + dlPFC,
  λ = .1969 to .2498). Both are joint states that exist only in those narrow windows.
- At λ = 0 (healthy) a dlPFC-active state is stable as well as rest, up to λ = .1663.

**The original time step shifts the boundaries.** `simulate()` uses Euler steps of .5 ms, which destabilises weakly damped
oscillatory modes. In that map AMY-only is stable from .4987 instead of .4885, the joint state from .2695 instead of .2543,
and ACC + AMY + AI + mPFC + HPC from .4037 instead of .2866. All ten λ = .50 states remain stable, but AMY-only only just
(spectral radius .99989).

## Method

1. **Model.** Vector field and analytic 16×16 Jacobian written separately and tested against one step of `simulate()` and
   central differences. λ enters affinely, so dF/dλ is exact.
2. **Enumeration.** At 21 λ values, two independent searches gave identical sets: Newton from 9561 starts, and a
   branch-and-prune search of the whole box E in [0, .5]^8 with a Krawczyk uniqueness test. No box was left undecided.
3. **Continuation.** Pseudo-arclength, from every root at λ = 0 and 1, plus roots every .01 to catch closed loops: 171 open
   curves and 8 loops. Every root at the 21 grid values lies on a curve, as does every root found by multi-start at 100
   further λ values not used for seeding.
4. **Boundaries.** Folds solved as an extended system (F = 0, Jv = 0) with transversality and quadratic coefficients. Hopf
   points found by bisection along the curve, with the first Lyapunov coefficient.
5. **Direct integration.** Perturbation tests of all ten λ = .50 states, trajectories beyond each Hopf point, 1000 starts at
   each of six λ values.

Labels: limbic class uses E > .15 (the original `UP`) in ACC and AMY. The core label lists active regions among the six with
strong recurrence. MDT and VS are left out because their activity is graded and crosses .15 along a branch.

## Limits

- The interval bounds are padded by 1e-10, not outward-rounded. The count of 319 is strong numerical evidence, not a proof.
- Between grid values the check is multi-start only. A closed loop shorter than about .005 in λ could be missed.
- Periodic orbits were not enumerated or continued. The oscillation range comes from integration, so its ends are
  approximate, and other oscillations may exist. The unstable cycles at the subcritical Hopf points were not computed.
- The shares in `attractor_sampling.json` depend on the chosen starting states. They are not occupancy probabilities, and
  some stable states were never reached by the samples.
- Stability is local and noise-free. AMY-only at .50 decays at only 2.1 /s and sits .012 above its boundary, so noise may
  dislodge it easily. That was not tested here.
- Patterns at other parameter values, or under separate variation of the ten changes, are not covered.

## Files

- `wc_stability.py`: model, enumeration, continuation, boundary solvers. `run_stability.py`: the pipeline.
- `results/stable_segments.csv`: one row per stable segment. `results/stability.json`: full results.
- `results/equilibria_lambda_050.csv`: all 319 states. `results/branches.csv`: points on every curve with a stable segment.
- `results/gap_check.json`, `attractor_sampling.json`, `oscillation_S14.json`: supporting checks.

## Run

    uv run --no-project --with numpy==2.6.0,scipy==1.18.1 python -B run_stability.py
    uv run --no-project --with numpy==2.6.0,scipy==1.18.1,pytest python -B -m pytest -q -p no:cacheprovider

Each stage (`enumerate seeds trace fates gaps attractors cycle summary`) can be run alone by name, in that order. Stages take
10–90 s each on a busy 16-core laptop.
