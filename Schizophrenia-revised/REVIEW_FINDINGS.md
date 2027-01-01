# Adversarial review of FINDINGS.md

Reviewed 2027-01-01, from 20:24 UTC, against the FINDINGS.md saved at 20:25:10 UTC. Later edits are not covered.

## Verdict

**Fix before the reports ship.** The primary result holds: the COBRE-fitted VAR(2) beats AR(2) on UCLA, and I
reproduced it from the data. No leakage was found and all four frozen code files are unchanged. Most numbers are
right: 264 checked, 7 mismatches, none of which changes a conclusion.

The text around them has five problems that matter:

1. It says medication was not measured in either cohort. UCLA has a public medication table.
2. "The gain does not differ between groups" is stated more firmly than the data allow. On scanner 35426 it does differ.
3. The H3 row replaces the pre-specified 20-component model with a tuned 40-component one, which shrinks the UCLA failure.
4. The secondary 4 s forecasts, promised in the plan, are missing. They contradict one COBRE conclusion.
5. The planned UCLA run of the mechanistic models was not done, and the deviations list does not say so.

"My check" below marks numbers I computed from the same data with the project's own functions. They are not in
`results/`, so add them to a results file before any report quotes them.

## High severity

### 1. Medication: a factual error in the limits

FINDINGS §5 says medication, vascular differences and sleepiness "are not measured in either cohort". For UCLA
medication this is false. The dataset has `phenotype/medication.tsv`
(https://raw.githubusercontent.com/OpenNeuroDatasets/ds000030/1.0.0/phenotype/medication.tsv). My check: **39 of the
43 included patients have at least one named medication, and 0 of the 119 included controls do.** The names include
olanzapine, risperidone, quetiapine and ziprasidone. I counted any named medication, not antipsychotics alone.

Medication therefore almost coincides with diagnosis, which makes the limit stronger.

> Corrected: "Medication, vascular differences and sleepiness may differ between patients and controls. We used no
> data on any of them. UCLA publishes a medication table: 39 of the 43 patients analysed have at least one named
> medication and none of the 119 controls do, so an illness effect cannot be separated from a medication effect
> there. The COBRE table used here has no medication column."

### 2. H7b "null replicated" is too favourable

The pooled-gain numbers are right, and under the plan's p < .05 rule the null stands for both the pooled and the
VAR(2) gain. But the plan also requires every UCLA group comparison to be repeated inside each scanner.
`replicate.py` does not do that for the transfer scores, and FINDINGS does not admit it. When it is done:

| Transfer gain over AR(2), patients minus controls | Adjusted beta | p | Source |
| --- | --- | --- | --- |
| Pooled, both scanners | +.0017 | .68 | `transfer.group_tests.gain_pooled.adjusted` |
| VAR(2), both scanners | +.0096 | .093 | `transfer.group_tests.gain_var.adjusted` |
| VAR(2), scanner 35343 | +.0015 | .81 | my check |
| **VAR(2), scanner 35426** | **+.0327** | **.009** | my check |
| **Tuned VAR, both scanners** | **+.0130** | **.035** | my check |

Adding global-signal amplitude weakens the tuned-VAR result (+.0097, p = .11), and the low-motion half shows no
difference (VAR(2) p = .45, tuned VAR p = .25).

A related result in the files is also unreported. In UCLA the advantage of the tuned VAR over the pooled model is
larger in patients: adjusted +.0055, p = .026; low-motion half +.0124, p = .005
(`controls_ucla.json`, `person_level.var_minus_pooled`). COBRE does not show it (p = .75).

These are uncorrected, secondary tests. They do not establish a group difference, but they rule out a clean "null
replicated". The plan never names the pooled gain as the H7b test; only its d = +0.04 implies it.

> Corrected verdict: "No group difference in the pooled gain in either cohort. For the VAR gain the answer depends on
> model and scanner: in transfer the adjusted difference is +.0096 (p = .09) overall, near zero on scanner 35343 and
> +.033 (p = .009) on scanner 35426. A non-significant test is not evidence of equality. Unresolved."

### 3. H3: the baseline changed between columns

The plan names "the pooled (separable) model and **20** shared components". The transfer cell uses 20. The within-UCLA
cell says "components" but uses `pc_tuned`, which chose **40** in all five folds (`controls_ucla.json`, `h1.tuned.pc_rank`).

- Reported: tuned VAR minus tuned components +.0030 [.0017, .0044].
- Pre-specified: tuned VAR minus 20 components **+.0112 [.0092, .0131], 133 of 162** (my check; the means are in `h1.models`).

FINDINGS also never applies the drop rule, which is to drop if tuned VAR beats both simpler models with a lower bound above .005:

- Transfer: lower bounds .0165 and .0100. **Triggered.**
- Within UCLA: .0092 against 20 components, .0038 against pooled. **Not triggered**, because the pooled model stays inside the margin.

> Corrected within cell: "tuned VAR beats 20 components by +.0112 [.0092, .0131], the tuned 40 components by +.0030
> [.0017, .0044] and pooled by +.0058 [.0038, .0078]"

> Corrected verdict: "**Dropped in transfer** by the pre-stated rule. Within UCLA the rule is not met, because the
> pooled model stays within the .005 margin, although the free model is still better."

§1 needs the same correction. Its reason (a) against directed coupling, that a simpler model is as good as or better,
holds only on COBRE. Add: "This did not hold on UCLA (H3), so the argument rests on (b) and (c)."

### 4. The 4 s forecasts are missing

The plan fixes "4 s is reported as secondary". FINDINGS reports none and does not list this as a deviation. From `h2` in each controls file:

| 4 s ahead | COBRE, 114 regions | UCLA within |
| --- | --- | --- |
| VAR(2) gain over AR(2) | +.0097 [.0039, .0156], 61/97 | +.0316 [.0270, .0363], 145/162 |
| Same, patients only | +.0045 [-.0040, +.0131] | +.0285 [.0190, .0374] |
| Tuned VAR minus pooled | **+.0083 [.0045, .0122]** | +.0062 [.0042, .0083] |

At 4 s the tuned VAR beats the pooled model even on COBRE, the reverse of the 2 s result. In COBRE patients the
fixed VAR(2) gain is not distinguishable from zero. The transfer test was not run at 4 s.

> Add: "At 4 s the gain is smaller (COBRE +.0097 [.0039, .0156]; UCLA within +.0316 [.0270, .0363]) and the
> tuned VAR beats the pooled model in both cohorts, so 'pooled beats VAR' is specific to the 2 s forecast. Transfer
> was not scored at 4 s."

## Medium severity

### 5. H9 (mechanistic models): the missing UCLA run is not listed as a deviation

FINDINGS §3 was rewritten at 20:25:10, during this review. The new text reports the negative mean field result and the
small connectome effect correctly, and I found no wrong number in it. It also says the models were "not run on UCLA".
Three gaps remain:

- The plan says `mechanistic.run` is run on UCLA (section "What is run", item 3, and H9). "Deviations" still omits this, and §2 has no H9 row.
- `mechanistic.py` was last modified at 20:12:40, after the UCLA outcomes (20:02:29) and after its last results file
  (20:10:38). It has no hash in the plan, so "unchanged" cannot be shown for a later UCLA run.
- §3 says "no interval clearly above zero" for the connectivity pattern. The interval for noise added to the controls'
  data is [+.06, +.49], which is above zero (`patient_control.mechanisms`, `fc_r_lo` and `fc_r_hi`). Its permutation p is .14.

> Add to Deviations: "H9 was not run on UCLA, so no mechanistic claim has been tested on the second cohort."

> Corrected in §3: "No biological change has an interval above zero. Added noise does (r = +.33 [+.06, +.49]), but its
> permutation p is .14 and it falls to +.10 on cortex."

### 6. Motion row in §1 reports only the favourable model

The row says the gain is "not explained by data quality" and quotes the pooled gain (+.05 with motion, -.03 with
frames). The headline gain is the VAR's, and it does correlate with data quality:

| VAR(2) gain, correlation with | COBRE | UCLA within |
| --- | --- | --- |
| Motion | +.20 | +.15 |
| Kept frames | -.19 | -.22 |

Source: `person_level.gain_var.corr`. The tuned VAR's advantage over the pooled model tracks quality more strongly in
COBRE (+.43 and -.46). These correlations are too small to explain a gain seen in 83 of 97 people.

> Corrected: "The pooled gain is unrelated to motion (+.05) and kept frames (-.03). The VAR gain is weakly larger in
> people with more motion (+.20) and fewer frames (-.19), so data quality may affect its size, though not its existence."

### 7. H7a: correct under the rule, but three qualifiers are missing

The rule (adjusted p < .05 and the same sign in each scanner) is met. Missing:

- The low-motion half of UCLA has only **11 patients** against 70 controls.
- The result is weaker for the better model. For within-UCLA VAR(2) R2: low-motion p = .11, with global-signal
  amplitude p = .10, scanner 35426 p = .07 (`person_level.r2_var2`).
- The transfer result was not tested within scanner. My check: -.046 (p = .08) on 35343, -.112 (p = .011) on 35426.

> Add: "The low-motion half has 11 patients. Neither cohort separates this from medication. Within UCLA the VAR(2) R2
> difference is not significant in the low-motion half (p = .11) or with global-signal amplitude added (p = .10)."

### 8. Thalamus (H8): the verdict wording is soft and the data limits are incomplete

- "Only same-sign in UCLA" should say **not replicated**: p = .26 with scanner as covariate, d = +0.07 on 35426.
- FINDINGS says these data compare only with COBRE's centred version, then quotes the UCLA "raw" version without
  naming it. The UCLA "centred" version is weaker: -.13 against -.19, d = +0.22, p = .43 with scanner. On 35426 its
  unadjusted sign reverses (d = -0.03; adjusted beta +.023).
- The UCLA thalamus data had **no scrubbing and no 60-frame rule**. The README flags two people the release's authors
  would exclude for motion (both controls), and both are included. The ids are in `data/ucla/qc_with_ids/`, which is not in git.

> Corrected verdict: "The state claim is dropped. The connectivity difference is present in COBRE and **did not
> replicate** in UCLA: same sign, p = .26 with scanner as covariate. That test used globally regressed, unscrubbed data."

### 9. UCLA artefact flag and abnormal scans are not in the limits

- **Ghost flag.** Among the people analysed, 16 of 43 patients (37%) and 14 of 119 controls (12%) carry it. The plan
  forbids excluding them, but the imbalance should be stated. It does not remove H7a: with the flag as an extra
  covariate the within-UCLA AR(2) difference is -.039, p = .014 (my check).
- **Abnormal scans.** `data/README_ucla.md` reports 7 of the 162 with median lag-1 autocorrelation below .2, and asked
  for a decision before outcomes. They were kept.
- **White-matter regression.** The same README warns it may act partly like global-signal regression in UCLA.

> Add to limits: "In UCLA 37% of patients and 12% of controls carry the dataset's ghosting flag, and seven scans have
> abnormally low autocorrelation. All were kept, as planned."

### 10. The size of the transfer gain depends on a weak baseline

AR(2) fitted on COBRE scores .155 on UCLA, while AR(2) fitted within UCLA scores .180. Part of the +.0408 is therefore
own-history coefficients that transfer badly. My check of the harder comparison: the COBRE-fitted VAR(2) still beats
the **UCLA-fitted** AR(2) by **+.0157 [.0103, .0211], 116 of 162**. H1 survives, with a smaller margin.

> Add: "Against own history fitted on UCLA itself, the COBRE-fitted VAR(2) still gains +.0157 [.0103, .0211]."

### 11. Explanation stated as fact

"Unsmoothed surface parcels are noisier ..., **so** other regions help more" was not tested. The cohorts also differ
in pipeline, tissue regression, scanner and sample size.

> Corrected: "A likely reason, not tested, is that unsmoothed surface parcels are noisier (AR(2) R2 .18 against .26)."

## Low severity

### 12. Number mismatches

| Text in FINDINGS | File and path | File value | Correct text |
| --- | --- | --- | --- |
| global signal 15% of the gain (§1) | `controls_cobre.json` `verdict.global_signal_share_of_gain` | .1558 | 16% |
| AR(6) .262 | same, `long_history.models.ar6.mean` | .26528 | .265 |
| AR(2) .248 on the same frames | same, `long_history.models.ar2.mean` | .25185 | .252 |
| +.0265 | same, `long_history.shared_gain_at_order.6.mean` | .02640 | +.0264 |
| upper bound .0303 | same, `.6.hi` | .03006 | .0301 |
| +.0286 to AR(2) | same, `.2.mean` | .02849 | +.0285 |
| COBRE -.031 with global-signal amplitude (H7a) | `controls_cobre100.json` `person_level.r2_ar2.adjusted_plus_gs.beta` | -.03047 | -.030 |

The long-history numbers look like leftovers from an earlier run. They now cover 95 people, not 97; say so.

Scope: 201 numbers from §1, §2, §4, §5 and the cohort table, plus 63 from the new §3, compared at the precision
printed (256 by script, 8 by eye). All 63 in §3 match.
I also confirmed 44 tests, all passing. "Inflates AR R2 by about .02" on white noise has no source in the folder;
a quick simulation gave .015, so the size is plausible. Save the calculation or drop the number.

### 13. Smaller wording points

- **"Distant regions carry it."** Each region has about 88 far sources and 11 near ones, and near regions alone give
  more than half the COBRE gain. Write "distant regions are sufficient for most of it".
- **"Two thirds / one third."** True on COBRE. The time-direction share is 19% in transfer (.0093 of .0497) and 29% within UCLA.
- **"Visual and lateral prefrontal regions follow."** On COBRE, limbic (and thalamus, with 114 regions) lag more than
  lateral prefrontal. The phrase fits UCLA better.
- **Pattern p = .0002.** The null shuffles regions freely and ignores spatial smoothness and left-right symmetry, so p
  is probably too small. The r of .81 is the result to quote.
- **Slice timing** is not listed among the non-neural sources of lead-lag. UCLA was slice-time corrected; I did not
  find the COBRE setting documented here.
- **Lead-lag group p values** (.72 and .68) mix 114 and 100 regions. The cortex-only COBRE value is .48.

## Frozen plan

### Code hashes

Nothing changed since the freeze. The full hashes match, not only the first 16 digits.

| File | Now | Plan |
| --- | --- | --- |
| core.py | 81893f70bc902cd2 | same |
| controls.py | fe1bef19eb22e76a | same |
| replicate.py | 2fac42fd96c265cb | same |
| thalamus.py | 58db626798529210 | same |

**The freeze time is not independently provable.** FINDINGS says 20:00 UTC. The plan was created at 20:00:06 but last
modified at 20:01:34, and the folder is not committed to git. That is still before the replication log was created
(20:02:11), so the order holds on file times. Write "last saved 20:01:34 UTC, before the first UCLA run at 20:02".
`ucla_ts.npz` was rewritten at 20:02:43, just after the transfer results. I recomputed the AR(2), VAR(2) and tuned-VAR
transfer scores from the current file and they match the saved ones.

### Claims

| Claim | Outcome reported? | Correct against the rule? | More favourable than the numbers? |
| --- | --- | --- | --- |
| H1 | yes | yes, interval excludes 0 | no; add finding 10 |
| H2 | yes | yes, 15% is under half and the gain survives regression | no |
| H3 | yes | incomplete, rule not applied | yes, baseline switched (3) |
| H4 | yes | yes | no |
| H5 | yes | yes | slightly, "carry" (13) |
| H6 | yes | yes, both parts | no |
| H7a | yes | yes | slightly, qualifiers missing (7) |
| H7b | yes | yes for the two tests run | yes (2) |
| H8 | yes | yes, rule (i) triggered in both cohorts | yes, "only same-sign" (8) |
| H9 | COBRE only | not run on UCLA | no, but missing from Deviations (5) |

### Deviations not admitted

1. H9 was not run on UCLA (§3 says so, Deviations does not).
2. The 4 s results are not reported, and transfer was not scored at 4 s.
3. Transfer group tests were not repeated inside each scanner.
4. The H3 within-UCLA cell uses tuned components in place of the pre-specified 20.

## Overclaims and limits

- **Directed coupling:** not claimed. §1 rejects it explicitly.
- **Illness mechanism:** not claimed. The new §3 says no parameter change is supported.
- **Patient-control differences:** H7a is supported under the rule, H7b is overstated as a null, and the thalamic difference is not replicated.

| Limit | Carried? |
| --- | --- |
| Medication | yes, but wrong for UCLA (1) |
| Motion | yes; the unscrubbed UCLA thalamus data are missing (8) |
| Vascular differences | yes |
| Sleepiness | yes |
| Global-signal-regressed UCLA thalamus data | yes |
| Cortex-only UCLA forecast | yes |
| Ghost flag and abnormal scans | no (9) |

## Code paths

I found no leakage, by reading the code.

- **Transfer:** every `fit` in `replicate.transfer` receives COBRE windows only. UCLA windows are used only in
  `predict` and scoring. The tuned penalties are chosen on inner folds of COBRE people.
- **Within cohort:** `cross_validate` fits and tunes on training people only, and components are computed inside `fit`.
- **Normalisation:** z-scoring and confound regression use each person's own whole scan. This is not leakage between
  people, and FINDINGS already states the limit.
- **Interpretation:** the transfer interval resamples UCLA people with the COBRE fit held fixed, so it leaves out
  uncertainty from the COBRE training sample.
