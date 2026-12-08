# Perfectionism simulations

From this directory:

```sh
nix-shell --run "python run_all.py && python check_model.py"
```

The complete simulation run takes about eight seconds on the implementation
machine. It needs NumPy, SciPy and Matplotlib, already declared in `shell.nix`.
It downloads no data. Each simulation also runs on its own. Run
`python run_all.py --macros` to regenerate macros from existing JSON without
rerunning the simulations.

`model.py` implements the equations in `../SPEC.md`. The four scripts write JSON
under `results/`; `style.save()` writes PDF and PNG files to `../figures/sim/`.
`run_all.py` writes `results/macros.tex` and `results/macro_values.json`.
The checks verify the expectile equation by independent numerical integration,
location/scale invariance, absorbing avoidance, recovery after reducing the
failure weight, and completeness of figures, citations and macros.

## Assumptions that matter

- Performance noise is independent standard Gaussian noise. Skill and noise
  scale are fixed except for the explicitly scheduled skill jump in simulation 1.
- Learning rates are `alpha_plus = gain*tau` and
  `alpha_minus = gain*(1-tau)`. Fixed rates give stationary fluctuations around
  the zero-drift expectile. The analytic success/mood formulas use its small-gain
  limit. Location/scale invariance is exact with matched initial conditions.
- All tasks are attempted in simulations 1 and 2.
- Simulation 3 attempts only if the expected feeling exceeds `-cost`. Ties avoid.
  The success estimate is a running fraction, initialized with 40 pseudo-tasks.
  Avoidance freezes the standard and that estimate. For mood bookkeeping only,
  an avoided task has outcome `-cost`. That choice is explicit because the spec
  does not specify a mood outcome on avoided tasks.
- The avoidance gate depends on the success estimate and failure weight, not the
  mood variable. It is absorbing with fixed parameters. Lowering tau alone cannot
  reopen it. The intervention figure keeps this prediction. It is not a test of
  real CBT or self-compassion therapy.
- The cohort starts with learned standards and beliefs. Its two latent traits
  are independent uniforms. Questionnaire proxies add independent Gaussian noise
  with SD 0.5 to standardized latent traits. The depression proxy is negative mean
  mood over the last 200 tasks. The procrastination proxy is the fraction of all
  800 available tasks avoided. Neither is a validated clinical measure.
- No parameter was fitted to published effect sizes. Changing the avoidance
  cost from 0.8 to 0.6 or 1.2 preserves the wrong positive strivings/avoidance sign.

## Published comparisons

`sim3_avoidance.py:PUBLISHED` records values, estimands and provenance. Values
agree with `../notes/effect_sizes.md` where that note covers the same quantities.

- Sirois et al. 2017, DOI `10.1002/per.2098`: concerns/procrastination pooled
  Pearson r = .23; strivings/procrastination r = −.22. Their adjusted analyses are
  semi-partial, not the partial correlations computed here.
- Limburg et al. 2017, DOI `10.1002/jclp.22435`: depressive-symptom Pearson
  r = .39 for concerns and .11 for strivings. Adjusted standardized coefficients
  are .42 and −.08. They are not partial r. Verified in the author-uploaded
  manuscript's Table 2, which is Table 3 in the published version.
- Smith et al. 2016, DOI `10.1002/per.2053`: baseline personal-standards r = .21
  and self-criticism r = .34. Prospective personal-standards beta = .10 and
  socially-prescribed beta = .13 control baseline depression and neuroticism.
  Prospective beta, baseline Pearson r, and partial r are distinct estimands.

The toy cohort predicts much stronger concerns associations than these studies
and the wrong sign for strivings/procrastination. Those disagreements are
reported in the figure and English section, rather than tuned away.
