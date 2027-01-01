# Where the revised circuit keeps a stable high limbic state

Deterministic equilibria of the 17-variable circuit in `../kernel.c` (`circuit.params(lam, gain=g, tau=tau)`), no noise, no input.
"High" means E > .15 in ACC, AMY or both. Patterns list regions above .15 among ACC, AMY, AI, dlPFC, mPFC and HPC.

## Result

**No stable high equilibrium was found above these gains (τ = 5 s).** Each is a Hopf point.

| λ | Type | Last stable pattern | g | E_ACC, E_AMY | Residual, 1/s | Critical pair, 1/s |
|---|---|---|---|---|---|---|
| 1 | ACC-only (**last of all**) | ACC+AI+mPFC | **3.2796** | .413, .002 | 2e-14 | 0 ± 80.4i |
| 1 | joint | ACC+AMY+AI+mPFC+HPC | 2.1956 | .481, .410 | 2e-14 | 0 ± 85.3i |
| 1 | AMY-only | AMY+AI | 2.0696 | .006, .411 | 1e-14 | 0 ± 80.7i |
| .5 | ACC-only (**last of all**) | ACC+mPFC | **1.2409** | .393, .006 | 1e-14 | 0 ± 83.6i |
| .5 | joint | ACC+AMY+AI+mPFC+HPC | .7207 | .474, .397 | 2e-14 | 0 ± 87.3i |
| .5 | AMY-only | AMY+AI | .5327 | .019, .398 | 2e-14 | 0 ± 85.0i |

- **The default g = 2 sits just below the edge at λ = 1.** Six high states are stable there: two joint, three ACC-only, one
  AMY-only. The joint state that `revised_stability.py` followed (ACC .480, AMY .414, leading −.214) ends at g = 2.0707, 3.5%
  above the default. Its leading eigenvalue is only the slow brake mode. The mode that fails is a 14 Hz pair at −6.9/s.
- **At g = 2 no stable high state was found below λ = .720.** Joint states need λ ≥ .9347, AMY-only λ ≥ .9774.
- **The reviewer's order is right, with the joint limit lower.** Joint gives way at g = 2.07 to 2.20, not 2.5 to 3. Past it the
  trajectories settle in ACC+AI+mPFC. Quiet follows at 3.28.
- **Unstable high equilibria continue further**, to folds at g = 3.597 (joint), 5.013 (ACC-only) and 3.155 (AMY-only) for
  λ = 1, and 1.923, 2.616 and 1.533 for λ = .5. Losing stability and ceasing to exist are different events here.

### Stable ranges in g

All start at g = 0 unless a lower end is given. Every upper end is a Hopf point.

| Pattern | λ = 1 | λ = .5 |
|---|---|---|
| ACC+AMY+AI+mPFC+HPC | 2.1956 | .7207 |
| ACC+AMY+AI+mPFC | 2.0707 | .6444 |
| ACC+AMY+AI+dlPFC+mPFC | 1.9832 | |
| ACC+AMY+mPFC+HPC | 1.6266 | .2678 |
| ACC+AMY+mPFC | 1.4873 | .1067 |
| ACC+AI+mPFC | 3.2796 | |
| ACC+mPFC | 2.8350 | 1.2409 |
| ACC+AI | 2.3570 | |
| ACC+AI+dlPFC | 1.9680 | |
| ACC | 1.7906 | .3356 |
| AMY+AI | 2.0696 | .5327 |
| AMY+AI+dlPFC | 1.9011 | .3063 |
| AMY+AI+mPFC+HPC | .7882 (Hopf) to 1.8315 | |
| AMY | 1.4408 | .0313 |
| AMY+mPFC+HPC | .2683 (fold) to 1.1758 | |
| AMY+mPFC | 1.0264 | |

### Stable ranges in λ at g = 2

Each runs from a Hopf point to λ = 1: ACC+AI+mPFC .72012, ACC+mPFC .74125, ACC+AI .90401, ACC+AMY+AI+mPFC+HPC .93469,
ACC+AMY+AI+mPFC .97626, AMY+AI .97737.

### Largest stable g by λ

| λ | .3 | .4 | .5 | .6 | .7 | .8 | .9 | 1 |
|---|---|---|---|---|---|---|---|---|
| joint | .117 | .401 | .721 | 1.021 | 1.312 | 1.603 | 1.897 | 2.196 |
| ACC-only | .630 | .933 | 1.241 | 1.553 | 1.869 | 2.487 | 2.913 | 3.280 |
| AMY-only | none | .206 | .533 | .845 | 1.152 | 1.457 | 1.763 | 2.070 |

The grid of 21 λ values is in `results.json` under `two_parameter_boundary`.

### Hopf points and oscillations

- **Loss of stability with rising g comes from the fast circuit.** The critical pair has period 67 to 80 ms at λ = .5 and 1.
  With the brake held constant, the same pair is already within .08/s of zero. The slow brake moves the circuit to that point.
- **At λ = 1 four of these points shed a stable small oscillation**, in ACC+AI+dlPFC, ACC+AI, ACC+mPFC and ACC+AI+mPFC (first
  Lyapunov coefficient negative). It lasts only .0003 to .002 in g, with ACC swings of about .02 or less. The one that matters is
  ACC+AI+mPFC: a 78 ms oscillation survived 300 s at g = 3.2811 and had collapsed to rest at 3.2816. So the last high attractor
  found ends near 3.282. The other Hopf points at λ = .5 and 1 are subcritical.
- **One Hopf point is created by the slow feedback.** It is the lower end of AMY+AI+mPFC+HPC, next to a fold of the clamped
  circuit: g = .7882 and period 89 s at λ = 1, falling to 30 s at λ = .8. It is subcritical, so no stable slow oscillation
  results. Just below it, runs go to the joint state.
- **The original circuit's 5.8 Hz joint oscillation survives weak adaptation.** At λ = .5 it was still present at g = .50 and gone
  at .55, within the range where equilibria are stable.

### τ and time step

- **τ barely matters for stability.** For τ = 2.5, 5 and 10 s every limit at λ = .5 and 1 moves by less than .002 in g. The same
  six states are stable at λ = 1, g = 2, and the leading eigenvalue scales as about −1.05 to −1.4 over τ.
- **Euler steps lower the limits.** At the project's .25 ms step the λ = 1 limits are 2.1785 (joint), 2.0616 (the followed joint
  state) and 3.2603 (ACC-only), and the λ = .5 limit is 1.2247. The g = 2 conclusion holds at that step.

## Method

1. **Field.** Written separately from `kernel.c`, with weights from `circuit.params`. One noise-free kernel step agrees to 1e-14,
   and four trajectories converge at first order in the step.
2. **Equilibria.** Write s = g·a for the brake. With s fixed, the other 16 variables form a smooth system without g or τ. Each of
   its equilibria is an equilibrium of the revised circuit at g = s / (max(E_ACC, E_AMY) − .05). One pseudo-arclength curve in s
   therefore covers all g and never meets the kink. The λ sweep uses the coupled equations on one side of the max.
3. **Seeds.** Newton from 6561 patterned starts, plus 1500 random ones at λ = .5 and 1, at s = 0 to 1.6.
4. **Stability.** Full 17×17 analytic Jacobian. Limits refined by bisection along the curve.
5. **Checks.** A direct solve at 16 (λ, g) pairs finds exactly the same stable states. Sweeping λ and sweeping g give the same
   Hopf points to 1e-5. At g = 0, λ = .5 the count (319) and the ten stable states match `../stability/`. Perturbed runs return
   2% below each headline limit and leave 2% above it.

**Switching surface.** No saved stable branch or direct solution has E_ACC = E_AMY (smallest gap .015). For λ from .4 to 1 the
inputs rule it out for any g, by a bound evaluated on a grid (`surface_margin`). Below .4 that bound decides nothing.

## Limits

- The enumeration is numerical, not a proof. A stable island between seeds in s could be missed. Random starts (48 at each of 12 g
  values, λ = .5 and 1) found no other kind of attractor, and no high state from g = 3.5 (λ = 1) or 1.5 (λ = .5).
- Unstable branches were followed only from the last solutions on the g grid. The existence folds could miss a narrower peak.
- Cycles were integrated, not continued, so their end points are brackets. The λ table is exact in g but only sampled in λ.
- Everything here is local and noise-free. It says nothing about dwell times, and states near a limit are weakly damped.
- g = 2 and τ = 5 s are hand-set, so 3.28 and 1.24 are properties of this model, not estimates for people.

## Files and use

- `results.json`, `branch_points.csv`: aggregate results and every branch end. `cache_*.json`: stage output that the tests read.
- `model.py`, `run_branches.py`, `summarize.py`, `test_branches.py`.

From `MDD-revised/`: `revised_branches/run_all.sh` (about 5 minutes, at most 4 workers) and
`./run revised_branches/test_branches.py [test name ...]` (about 15 s).
