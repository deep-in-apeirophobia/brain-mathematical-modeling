# Findings (2027-01-01)

The single source for what the reports say. Numbers are copied from `results/*.json`; the reports must read them
from those files (HTML: `report/build_report.py`; LaTeX: `macros.tex` from `tools/make_macros.py`), never retype.
R2 is held-out forecast R2 two seconds (one frame) ahead unless stated. Intervals are 95% bootstrap intervals over
people. "Wins" counts people. All of this is real data except where "simulation" is written.

## Cohorts

| | COBRE (developed on) | UCLA CNP (tested on) |
| --- | --- | --- |
| People | 42 patients, 55 controls | 43 patients, 119 controls (of 50 and 122 with resting derivatives; 60-frame rule) |
| Scanner | one | two: 35343 (19 patients, 97 controls), 35426 (24 patients, 22 controls) |
| TR, frames | 2 s, 150 | 2 s, 152 |
| Regions | 100 Schaefer parcels + 14 deep structures, 6 mm volumes (NIAK) | the same 100 parcels on the fsaverage5 surface (fMRIPrep), cortex only |
| Kept frames, patients / controls | 105 / 124 | 132 / 140 |
| Mean framewise displacement, patients / controls | 0.23 / 0.21 mm | 0.14 / 0.11 mm |

The plan for UCLA was frozen in `PLAN_FROZEN.md` with code hashes (file last saved 20:01:34 UTC, before the first
UCLA run at 20:02). The folder is not in git, so this order rests on file times. The four hashed files are unchanged.

**Corrected 20:45 UTC after an independent adversarial review (`REVIEW_FINDINGS.md`).** Lines that changed are
marked [rev]. Numbers marked [supp] come from `results/supplement_ucla.json` (written 20:43 UTC by
`supplement.py`; post hoc: added after the UCLA outcomes were seen, and to be called post hoc wherever quoted).

## 1. Is the gain real? (COBRE, `results/controls_cobre.json`, cortex only in `controls_cobre100.json`)

Reproduced from the review: AR(2) .245, VAR(2) .274, gain +.0287 [.0234, .0342], 83 of 97 people.

| Simple explanation | Result on COBRE (114 regions) | Verdict |
| --- | --- | --- |
| Global signal: own history + global mean | +.0046 [.0031, .0061], 16% of the tuned-VAR gain (+.0298) [rev] | does not explain it |
| A few shared components: own history + 1 / 3 / 5 / 10 / 20 / 40 principal components | +.005 / +.010 / +.017 / +.024 / +.030 / +.034 | needs about 20 components to match VAR; 40 beats it (tuned VAR minus tuned components -.0042 [-.0070, -.0014]) |
| Pooled (separable) model: every source acts with the target's own lag profile | +.0366 [.0333, .0398], 93 of 97; tuned VAR minus pooled -.0068 [-.0107, -.0029] | beats VAR on COBRE |
| Longer own history | AR(6) .265 against AR(2) .252 on the same frames (95 people have enough windows), but 20 shared components add +.0264 [.0228, .0301] to AR(6) (+.0285 to AR(2)) [rev] | the gain is additive to own history |
| Spatial blur: only regions nearer than 40 mm / only farther | near +.0170 [.0142, .0199]; far +.0273 [.0221, .0326] | distant regions are sufficient for most of it; near regions alone give more than half [rev] |
| Global signal regressed out first | VAR(2) gain +.0208 [.0165, .0252]; pooled +.0326 | survives |
| Direction of time | forward fit +.0306 over AR; fit on time-reversed scans -.039; direction-blind fit +.0211 [.0160, .0263]; forward minus direction-blind +.0095 [.0069, .0122], 75 of 97 | on COBRE two thirds of the gain is the same in both time directions and one third (31%) needs who leads whom; the lead-lag share is 19% in the UCLA transfer and 29% within UCLA [rev] |
| Motion, kept frames, global-signal amplitude as predictors of the gain | pooled gain: correlation with motion +.05, with kept frames -.03. VAR gain: +.20 with motion, -.19 with kept frames (UCLA +.15 and -.22) [rev] | data quality may affect the size of the VAR gain, not its existence (83 of 97 people) |

Reading. Other regions do carry information about a region's next 2 s that its own past does not, and it is not
the global signal, not spatial blur and not short memory of the own-history model. It cannot be called directed
coupling: (a) a low-rank or pooled description is as good as or better than the free model on COBRE at 2 s; this
did not hold on UCLA (H3) or at 4 s, so the argument rests on (b) and (c) [rev]; (b) most of the gain (two thirds
on COBRE, more on UCLA) is symmetric in time, which is what shared slow signals plus independent noise produce;
(c) the rest is a real lead-lag pattern, but lead-lag in BOLD can come from neural propagation, from arousal
waves, from regional differences in blood arrival and haemodynamic delay, or from residual slice-timing offsets,
and these data cannot separate them [rev]. The lead-lag pattern is one dominant mode (first singular pair 79% of the antisymmetric lag-1 covariance; 82%
on cortex): somatomotor and salience regions lead; visual regions follow most, then limbic and frontoparietal
regions (and the thalamus, with 114 regions) [rev]. Split-half correlation across people .87; patients against
controls .83.

4 s ahead (secondary, fixed in the plan; `h2` in the controls files) [rev]: the gain is smaller, COBRE +.0097
[.0039, .0156], 61 of 97; UCLA within +.0316 [.0270, .0363], 145 of 162. In COBRE patients alone the fixed VAR(2)
gain at 4 s is not distinguishable from zero (+.0045 [-.0040, +.0131]). At 4 s the tuned VAR beats the pooled
model in both cohorts (COBRE +.0083 [.0045, .0122]; UCLA +.0062 [.0042, .0083]), so "pooled beats VAR" is specific
to the 2 s forecast on COBRE. The transfer test was not scored at 4 s.

Review by an independent delegate (44 tests in `tests/test_core.py`, all pass): no leakage between people or over
time. Two corrections adopted: the gain is reported against own history of matched length, and a tie of the pooled
model with VAR is not evidence against delayed influence (its spatial weights multiply past frames). One limit
kept: confound regression used the whole scan, so absolute R2 is not a real-time forecast; on white noise this
inflates AR R2 by about .014 and creates no gain from other regions (-.001) in a simulation with the COBRE scan
length and 15 confounds, no scrubbing [supp] [rev].

## 2. Replication on UCLA CNP (`results/replication_ucla.json`, `results/controls_ucla.json`)

| # | Claim | COBRE (cortex) | UCLA transfer (models fitted on COBRE only) | UCLA within (5 folds of people) | Verdict |
| --- | --- | --- | --- | --- | --- |
| H1 primary | VAR(2) beats AR(2) | +.0295 [.0241, .0350], 84/97 | **+.0408 [.0365, .0455], 154/162**; scanner 35343 +.0366, scanner 35426 +.0515 | +.0800 [.0750, .0851], 162/162 | replicated. Part of the transfer gain is a weak baseline: AR(2) fitted on COBRE scores .155 on UCLA against .180 for AR(2) fitted on UCLA. Against the UCLA-fitted AR(2) the COBRE-fitted VAR(2) still gains +.0157 [.0103, .0211], 116/162; in controls +.0189 [.0124, .0254], in patients alone +.0068 [-.0027, +.0157], 29/43, an interval that includes zero [supp]. Without the seven low-autocorrelation scans the transfer gain is +.0379 [.0339, .0417], 147/155 [supp] [rev] |
| H2 | not the global signal | 14% of the gain | +.0075 of +.0497 (15%) | 15%; gain after global signal regression +.0705 [.0663, .0748] | replicated |
| H3 | a simpler model is as good as the free one | pooled beats VAR by .0062 | tuned VAR beats pooled by +.0196 [.0165, .0228] and 20 components by +.0125 [.0100, .0151] | tuned VAR beats the pre-specified 20 components by +.0112 [.0092, .0131], 133/162 [supp], the tuned components (40 in every fold) by +.0030 [.0017, .0044] and pooled by +.0058 [.0038, .0078] [rev] | **dropped in transfer by the pre-stated rule** (lower bounds .0165 and .0100, both above .005). Within UCLA the rule is not met, because the pooled model stays inside the .005 margin, although the free model is still better [rev] |
| H4 | beyond own history of matched length | +.0279 over AR(6) | not run (needs refit) | +.0648 [.0604, .0694] over AR(6), 161/162 | replicated |
| H5 | distant regions carry it | far +.0278, near +.0164 | not run | far +.0750 [.0700, .0800], near +.0293 | replicated |
| H6 | part of the gain needs the direction of time; stable lead-lag pattern | +.0103 [.0077, .0130] | +.0093 [.0076, .0109], 130/162 | +.0230 [.0201, .0258], 146/162 | replicated |
| H6 pattern | who leads whom | split-half r = .88 | correlation of the COBRE and UCLA lead-lag matrices over 4,950 region pairs **r = .81** (permutation p = .0002, null 95th percentile .13); by scanner .80 and .77; region lag scores r = .84 | | replicated |
| H7a | patients less forecastable, AR(2) R2 | d = -0.69; adjusted -.041, p = .024 | d = -0.83; adjusted for age, sex, motion, frames, scanner -.068, p = .002 | adjusted -.047, p = .003; inside scanner 35343 -.033 (p = .07, 19 v 97), inside 35426 -.075 (p = .02, 24 v 22); quieter half -.051, p = .046 | replicated under the rule, same sign in both scanners; with global-signal amplitude added it shrinks to -.029 (p = .03) in UCLA and -.030 (p = .12) in COBRE. Qualifiers [rev]: the quieter half of UCLA has only 11 patients (70 controls); for the better model, VAR(2) R2, the within-UCLA difference is not significant in the quieter half (p = .11), with global-signal amplitude (p = .10) or inside either scanner (p = .10 and .07); on the transfer scores the AR(2) difference is -.046 (p = .08) inside scanner 35343 and -.112 (p = .011) inside 35426 [supp]; with the ghost flag as a covariate the within-UCLA difference is -.039 (p = .014), and without the seven low-autocorrelation scans -.033 (p = .020) [supp]; neither cohort separates this from medication |
| H7b | the gain does not differ between groups | pooled gain adjusted +.0003, p = .94 | pooled gain adjusted +.0017, p = .68; VAR gain unadjusted +.017 (p = .001), adjusted +.0096, p = .09 | pooled adjusted +.0027, p = .65; VAR adjusted +.0064, p = .33 | **unresolved, not a clean null** [rev]. No group difference in the pooled gain in either cohort. For the VAR gain the answer depends on model and scanner: transfer adjusted +.0096 (p = .09) overall; inside scanner 35343 +.0015 (p = .81), inside scanner 35426 +.0327 (p = .009); tuned VAR gain adjusted +.0130 (p = .035) overall, +.0047 (p = .49) and +.0367 (p = .005) inside the scanners; pooled gain -.0036 (p = .44) and +.0164 (p = .06); in the quieter half none differs (p = .45, .25, .98) [supp]. Within UCLA the tuned VAR's advantage over the pooled model is larger in patients (adjusted +.0055, p = .026; quieter half +.0124, p = .005); COBRE does not show it (p = .75). These are uncorrected secondary tests, and a non-significant test is not evidence of equality |

Why the UCLA gain is larger than COBRE's: a likely reason, not tested, is that unsmoothed surface parcels are
noisier (AR(2) R2 .18 against .26) [rev]. The cohorts also differ in pipeline, scanner and sample size. The
symmetric part grows most (+.057 against +.020).

H9 (mechanistic models) was not run on UCLA, so no mechanistic claim has been tested on the second cohort [rev].

Lead-lag gain does not differ between groups in either cohort (COBRE p = .72 with 114 regions, .48 on cortex; UCLA p = .68) [rev].

## 3. Mechanistic models

Full account and tables: `MECHANISTIC.md` section 1; numbers in `results/mechanistic_cobre.json` (114 regions) and
`results/mechanistic_cobre_cortex.json` (cortex). COBRE only, by a delegate blind to UCLA; not run on UCLA. All
models are scored on the same held-out people and frames. Forecast scores are real data; the mean field model's
internal quantities (what its gain is made of, the one-parameter changes) are simulation.

| Model | Free parameters | R2 | Against AR(2) | Against VAR(2) |
| --- | --- | --- | --- | --- |
| AR(2), own history | 228 | .245 | | -.0287 |
| VAR(2), unconstrained | 25,992 | .274 | +.0287 [.0234, .0342], 83/97 | |
| b1: one gain on the connectome-weighted input | 230 | .248 | +.0031 [.0015, .0045] | -.0257 |
| b2: one gain per region on the same input | 456 | .250 | +.0052 [.0035, .0068] | -.0235 |
| b3: free coefficients on connectome edges only (26% of pairs) | 6,952 | .272 | +.0269 [.0229, .0310], 90/97 | -.0019 [-.0043, +.0006] |
| Dynamic mean field model (8 parameters fitted to training covariances, none to the forecast) | 8 | .201 | -.0444 [-.0547, -.0349], 17/97 | -.0731 |

- The unconstrained linear model stays the best forecast. b3 ties it on 114 regions and is reliably below it on
  cortex (-.0038 [-.0063, -.0013]).
- The connectome helps, by very little. The real connectome beats every null in b1, b2 and b3, but a random 26% of
  pairs already gives 77% of the VAR gain and a distance-matched 26% gives 88%; anatomy beyond distance adds about
  6% of the gain (+.0016 [.0009, .0023] over the distance-matched mask).
- b1 and b2 recover a tenth to a fifth of the gain, the same as own history plus the global signal with no anatomy
  (+.0046), so they mostly measure a shared signal.
- The mean field model forecasts worse than own history. This is a negative result. With the connectome's labels
  permuted it forecasts slightly better (.209), so in this model anatomy does not help the forecast. It reproduces
  the controls' connectivity only moderately (r = .49 over region pairs at lag 0, .39 at lag 1).
- Simulation: in the fitted mean field model the gain of all regions over own history is +.049 with its measurement
  noise and +.0002 with the noise removed. There the whole gain is averaging out independent noise on shared slow
  signals. That does not prove the data's gain is denoising; it shows a gain of this size needs no directed coupling.
- Patients against controls (observed: AR(2) R2 -.070, VAR(2) R2 -.066, gain +.003): adding white measurement noise
  to the controls' data, with no brain model, reproduces both numbers and the unchanged gain best (fit error .003).
  Every biological one-parameter change in the mean field model fits worse (.018 to .038): coupling, recurrent
  excitation (all regions or association areas) and inhibition predict a smaller gain in patients, less local noise
  a larger one. None predicts the pattern of connectivity change it was not fitted to: no biological change has
  an interval above zero; added noise does (r = +.33 [+.06, +.49]), but its permutation p is .14 and it falls to
  +.10 on cortex [rev]. All but local noise give the wrong sign for
  thalamus-somatomotor connectivity (observed +.087, interval -.007 to +.181). So no parameter change is supported
  as the reason patients are less forecastable; noise is the simplest account of that, and the connectivity
  difference holds something neither noise nor a single parameter of this model explains.
- Weak points: 8 parameters not well identified (G and w0 move between fits); one haemodynamic filter for all
  regions; the patient part has no covariates and is not cross-validated; the mean field null has 9 permutations.

## 4. Thalamus (`THALAMUS.md`, `results/thalamus_cobre.json`, `results/thalamus_ucla.json`)

One signed contrast fixed in advance: T = thalamus signal, S = sensorimotor signal.

- COBRE: patients have a more positive thalamus-sensorimotor correlation, raw .42 against .30 (d = +0.43, p = .033)
  and after centring -.06 against -.24 (d = +0.67, p = .002). This is the published hyperconnectivity direction.
- Opposition occupancy and dwell are lower in patients, but exactly as much as each person's own correlation
  predicts: the excess over phase-randomised surrogates shows no group difference (occupancy p = .73, dwell p = .31
  raw; .58 and .29 centred). Nothing state-like beyond connectivity. Drop rule (i) is triggered on COBRE.
- The difference does not exist only after centring: it is there raw, weaker.
- UCLA (Zenodo release with the thalamus, 48 patients, 118 controls, global grey-matter signal already regressed by
  the release's authors, so comparable with COBRE's centred version only; no scrubbing and no 60-frame rule in that
  release [rev]): same sign, smaller, not significant. As released: -.04 against -.12, d = +0.29, p = .08; with
  scanner as covariate p = .26; inside scanners d = +0.27 and +0.07. Centred again: -.13 against -.19, d = +0.22,
  p = .43 with scanner; inside scanners d = +0.18 and -0.03 [rev].
  Excess occupancy and dwell again show no group difference (p = .45 and .23 with scanner).
- Vigilance proxies (global-signal amplitude, first against second half of the scan) do not explain the COBRE
  difference, but they cannot rule out a constant difference in alertness.

Verdict: the state claim is dropped. The connectivity difference is present in COBRE and **did not replicate** in
UCLA: same sign, p = .26 with scanner as covariate, on globally regressed, unscrubbed data [rev].

## 5. Limits that travel with every claim

- A 2 s forecast of the blood-oxygen signal mixes neural activity, haemodynamic delay, motion and arousal.
- Antipsychotic medication, vascular differences and sleepiness may differ between patients and controls. No data
  on any of them entered the models. UCLA publishes a medication table: 39 of the 43 analysed patients have at least
  one named medication (38 an antipsychotic) and none of the 119 controls does [supp], so an illness effect cannot be
  separated from a medication effect there. The COBRE table used here has no medication column [rev].
- Patients move more and keep fewer frames in both cohorts. Adjustment is linear; residual motion effects are likely.
- Forecastability tracks global-signal amplitude (r = +.29 COBRE, +.45 UCLA), which is also mean connectivity and
  a vigilance proxy. The patient difference shrinks when it is added.
- Confound regression used whole scans, so R2 values are not real-time forecast skill.
- UCLA differs in pipeline, sampling (surface, unsmoothed) and covers cortex only; its thalamus data come from a
  different release with global signal regression and no scrubbing.
- In UCLA 16 of 43 patients (37%) and 14 of 119 controls (12%) carry the dataset's ghosting flag, and seven scans
  have abnormally low autocorrelation (5 patients, 2 controls). All were kept, as the plan fixed; leaving the seven
  out changes no verdict (H1 and H7a above) [supp] [rev].
- The transfer interval resamples UCLA people with the COBRE fit held fixed, so it leaves out the uncertainty of
  the COBRE training sample. The permutation p of the lead-lag pattern shuffles regions freely and ignores spatial
  smoothness, so it is probably too small; the correlation of .81 is the result [rev].
- Nothing here is clinical advice or a diagnostic tool.

## Deviations from the frozen plan

- H3 was judged separately for transfer and within-cohort because they disagree. The within-cohort comparison
  first used tuned components (40) in place of the pre-specified 20; both are now given.
- H9: `mechanistic.run` was not run on UCLA. `mechanistic.py` has no hash in the plan.
- Group tests on the transfer scores were not repeated inside each scanner by `replicate.py`; they were added post
  hoc in `supplement.py` ([supp]).
- 4 s results were missing from the first version of this file; the transfer test was not scored at 4 s.
- `supplement.py` and everything marked [supp] was added after the UCLA outcomes were seen, in answer to the review.
- `thalamus.py` ran on the Zenodo release (the only one with the thalamus that could be fetched); its "raw" version
  there already has a global signal removed.
- The bootstrap interval printed for the cross-cohort pattern correlation resamples people with replacement and is
  biased low, so the report gives the correlation, its permutation p and the null's 95th percentile instead.
- No cloud machine was used: the Cactus `doctl` context returned 401, so all downloads ran on the laptop.
