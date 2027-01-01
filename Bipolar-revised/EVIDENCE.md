# Bipolar longitudinal benchmarks: evidence for simulation comparisons

Checked 2027-01-01. Machine-readable values are in [results/benchmarks.json](results/benchmarks.json).

This file lists published aggregates that a simulated mood course can be compared with. It is a research reference about modelling targets. It says nothing about any individual's care.

## How each source was checked

| Label | Meaning |
|---|---|
| **full text** | I read the open-access article text (Europe PMC or NCBI BioC) and took values from the methods, results and tables. |
| **abstract** | Only the PubMed abstract was read. The full text is paywalled, so detailed definitions are not confirmed. |
| **prior review** | Value comes from the earlier `mood-models.html` review. I did not recompute it. |

No participant-level records were downloaded for this file.

## Main findings

1. **No longer public record with separate depressive and manic scores was found.** digiBP (43 people, 6 weeks, MIT licence) is still the only openly downloadable one. Every longer record is on request or under a data-use agreement.
2. **Cochran's bimonthly oscillation test cannot see a 49-day cycle.** It covers 0.25 to 3 cycles per year. A 49-day cycle is 7.45 cycles per year, above the 3 per year Nyquist limit, so it would alias. Only the weekly subset (15 people, periods of 2 to 24 weeks) covers that period.
3. **The Judd and Solomon figures differ by definition, and the authors say so.** Judd counts weeks with any symptom, including subsyndromal ones (47.3% of weeks). Solomon excludes subsyndromal weeks (mean 31% of follow-up time). Both come from the same Collaborative Depression Study.
4. **Solomon's 13-week median is a Kaplan-Meier estimate over first-to-fifth recurrent episodes**, with recovery defined as 8 consecutive well weeks. A simulation needs the same recovery rule and the same censoring before its durations are comparable.
5. **BipoSense gives a second, independent occupancy benchmark from interview diagnoses:** 6.9% of days depressed, 2.7% hypomanic, 0.5% manic, in people who were in full remission at entry.

## Screening scores and diagnoses are different endpoints

A simulation should be thresholded the same way as the study it is compared with.

| Endpoint type | Used by | What it is |
|---|---|---|
| Self-report cut-off (screening) | Cochran: ASRM ≥ 6, PHQ-9 ≥ 10. Bos: ASRM or QIDS-SR rise ≥ 6 in one week | A questionnaire score above a threshold. It flags possible episodes and does not establish one. |
| Interviewer weekly severity rating | Judd, Solomon: LIFE psychiatric status ratings under Research Diagnostic Criteria | A clinician rates each week retrospectively at 6- or 12-month interviews. |
| Interview diagnosis of an episode | BipoSense: SCID-I section A, DSM-5, every two weeks. STEP-BD: DSM-IV clinical status | A structured interview decides whether episode criteria are met. |
| Continuous symptom score | digiBP m and d scores, BipoSense daily visual analogue scale | No threshold. Compare distributions and forecasts directly. |

All cohorts below enrolled people with an interview-confirmed bipolar diagnosis. The distinction above concerns how mood states were measured during follow-up.

## Benchmarks

### 1. Cochran et al. 2018 · oscillation, multistability and one-dimensionality (full text)

*Testing frameworks for personalizing bipolar disorder.* Transl Psychiatry 8:36. [doi:10.1038/s41398-017-0084-4](https://doi.org/10.1038/s41398-017-0084-4) · [PMC5804032](https://pmc.ncbi.nlm.nih.gov/articles/PMC5804032/)

**Samples (Prechter Longitudinal Study, University of Michigan)**

| | Bimonthly dataset | Weekly dataset |
|---|---|---|
| N | 178 (138 BP-I, 28 BP-II, 12 BP-NOS; 134 female) | 15 (9 BP-I, 6 BP-II; 12 female) |
| Follow-up | at least 4 years | at least 24 weekly ratings |
| Manic measure | ASRM, self-report | YMRS, interviewer |
| Depressive measure | PHQ-9, self-report | SIGH-D, interviewer |
| Sampling | every 2 months | weekly |
| Missing | 3.5% PHQ-9, 0.55% ASRM | 9.2% SIGH-D, 9.7% YMRS |

Ten people are in both datasets.

**Endpoints and values**

| Test | Definition | Result |
|---|---|---|
| Concurrent correlation | Kendall rank correlation between PHQ-9 and ASRM within each person, bimonthly | mean −0.13, range −0.60 to 0.75 |
| Mania while depressed | share of a person's surveys with ASRM ≥ 6 among those with PHQ-9 ≥ 10, averaged over people | 15% |
| Mania while not depressed | same with PHQ-9 < 10 | 23% |
| Oscillation, single frequency | Thomson multitaper harmonic F test, 30 frequencies from 1/24 to 1/2 of the sampling rate, mean p across people | Bimonthly manic scores: 1.13 and 1.78 cycles/year (p = .028, .020). Bimonthly depressive scores: 2.53 and 2.72 cycles/year (p = .012, .017). No non-fundamental frequency in the weekly data. |
| Oscillation, corrected | minimum p over the 30 frequencies per person, averaged, against its null | not significant in either dataset (p > .19) |
| Multimodality | Hartigan dip test per person on jittered scores, mean p across people | unimodality not rejected (p > .50) |
| Affective instability model fit | goodness of fit against model-simulated data | Density: manic p = .29, depressive p = .003 (rejected). Weekly transitions: manic p = .46, depressive p = .31. |

The authors' summary of the oscillation result is "unclear", not absent.

**Tested frequency bands**

| Dataset | Band | Periods covered |
|---|---|---|
| Bimonthly | 0.25 to 3 cycles per year | 4 months to 4 years |
| Weekly | 1/24 to 1/2 cycles per week | 2 to 24 weeks |

**Limits for comparison**

- Self-report cut-offs, 2-month spacing. Missing values were interpolated before spectral estimation.
- The weekly test has 15 people and short records, so its power against a weak or irregular cycle is low.
- The sample is 75% female and 86% white, from one research cohort.
- The authors' own model simulation used a threshold of 3 on dimensionless mood variables and a one-week minimum episode. Those are model settings, not observed data.
- The Figure 2 caption swaps the N labels of the two datasets. The methods text is unambiguous.
- Data are available through the Prechter programme by request, not publicly.

### 2. Judd et al. 2002 and 2003 · weekly symptom status (abstract)

*The long-term natural history of the weekly symptomatic status of bipolar I disorder.* Arch Gen Psychiatry 59:530–537. [PubMed 12044195](https://pubmed.ncbi.nlm.nih.gov/12044195/)

*A prospective investigation of the natural history of the long-term weekly symptomatic status of bipolar II disorder.* Arch Gen Psychiatry 60:261–269. [PubMed 12622659](https://pubmed.ncbi.nlm.nih.gov/12622659/)

| | BP-I (2002) | BP-II (2003) |
|---|---|---|
| N | 146 | 86 |
| Mean follow-up | 12.8 years | 13.4 years |
| Weeks with any affective symptom | 47.3% | 53.9% |
| Depressive symptoms | 31.9% | 50.3% |
| Manic or hypomanic symptoms | 8.9% | 1.3% |
| Cycling or mixed | 5.9% | 2.3% |
| Asymptomatic (100 minus symptomatic) | 52.7% | 46.1% |

Further BP-I values: subsyndromal, minor depressive and hypomanic weeks 29.9%; syndromal major depressive and manic weeks 11.2%; about 6 changes of symptom status and more than 3 changes of polarity per year.

**Definition.** Denominator is all follow-up weeks pooled over patients. Each week has an interviewer severity rating by polarity, from asymptomatic through subthreshold to full major depression or mania. Ratings were reconstructed at interviews every 6 or 12 months. Diagnosis by Research Diagnostic Criteria at entry to the Collaborative Depression Study, 1978 to 1981.

**Limits for comparison**

- A symptomatic week includes subsyndromal symptoms. Solomon et al. describe these as 1 or 2 mild symptoms with no impairment.
- The three BP-I polarity categories sum to 46.7%, not 47.3%. The abstract does not explain the 0.6-point gap.
- The exact rating-to-category mapping is in the paywalled full text and was not confirmed here.
- Retrospective weekly ratings over 6 to 12 months carry recall error. Treatment was uncontrolled. Most patients entered as inpatients at academic centres in the late 1970s.
- These are pooled week percentages. They are not the share of people, and not a per-person mean.

### 3. Solomon et al. 2010 · episode duration and recovery (full text)

*Longitudinal course of bipolar I disorder: duration of mood episodes.* Arch Gen Psychiatry 67:339–347. [doi:10.1001/archgenpsychiatry.2010.15](https://doi.org/10.1001/archgenpsychiatry.2010.15) · [PMC3677763](https://pmc.ncbi.nlm.nih.gov/articles/PMC3677763/)

**Sample.** 219 people from the Collaborative Depression Study who met criteria for a major mood episode at enrolment, had bipolar I disorder (or schizoaffective disorder, mainly affective; 24 people) at intake or during follow-up, recovered from the intake episode, and had at least one recurrence. Follow-up mean 17.3 years (SD 7.9), median 20, maximum 25. 89% were inpatients at intake. Intake polarity: 65% mania, 28% major depression, 7% mixed.

**Rules**

| Rule | Definition |
|---|---|
| Recovery | at least 8 consecutive weeks with no symptoms, or only 1 or 2 mild symptoms and no impairment |
| Onset or recurrence | major depression at full criteria for 2 consecutive weeks; mania for 1 week; minor depression (definite) for 2 weeks; hypomania (definite) for 1 week. Only after recovery from the preceding episode. |
| Duration | weeks from the first week of the episode until recovery. Well periods shorter than 8 weeks stay inside the episode. |
| Cycling episode | alternating depression and elevation, contiguous or separated by fewer than 8 well weeks, counted as one episode |
| Censoring | at end of follow-up (25 years), withdrawal or death. Kaplan-Meier product-limit estimates. |
| Excluded | the intake episode, and episodes after the fifth recurrence in the Kaplan-Meier analyses |

**Values**

- 1,208 prospectively observed episodes. Per person: median 4 (range 1 to 21), mean 5.5 (SD 4.6), 0.4 per year (SD 0.3).
- Share of follow-up time in an episode: mean 31% (SD 27%), median 23%.
- First five recurrent episodes (768 episodes): quartiles of duration 5, 13 and 38 weeks.
- Within-person consistency of episode duration: intraclass correlation 0.124.

Cumulative probability of recovery, Kaplan-Meier, by episode number:

| Episode | N | 1 mo | 3 mo | 6 mo | 1 y | 2 y | 5 y |
|---|---|---|---|---|---|---|---|
| 1 | 219 | .15 | .47 | .67 | .79 | .89 | .95 |
| 2 | 181 | .15 | .48 | .63 | .76 | .85 | .90 |
| 3 | 146 | .18 | .45 | .65 | .77 | .87 | .95 |
| 4 | 120 | .26 | .59 | .70 | .78 | .87 | .91 |
| 5 | 102 | .12 | .41 | .71 | .90 | n/a | n/a |

Duration by episode type, weeks (quartiles, standard error in brackets):

| Type | Episodes (share) | 25% | 50% | 75% |
|---|---|---|---|---|
| Major depression | 373 (31%) | 6 (0.6) | 15 (1.1) | 35 (3.7) |
| Minor depression | 157 (13%) | 3 (0.3) | 7 (0.8) | 15 (2.0) |
| Mania | 246 (20%) | 4 (0.3) | 7 (0.7) | 15 (2.0) |
| Hypomania | 126 (10%) | 2 (0.2) | 3 (0.4) | 6 (0.9) |
| Major cycling | 182 (15%) | 21 (1.4) | 42 (4.2) | 111 (23.5) |
| Mixed major cycling | 94 (8%) | 25 (4.6) | 61 (19.9) | 368 (104.7) |
| Minor cycling | 28 (2%) | 9 (1.4) | 13 (4.9) | 35 (20.7) |
| Mixed | 2 (<1%) | 7 | 7 | 76 |

Hazard ratios for recovery against major depression (mixed-effects grouped-time survival, 1,178 episodes): minor depression 2.03, mania 1.71, hypomania 4.50, major cycling 0.44, mixed major cycling 0.34. Severe onset 0.75. Each extra year of cumulative morbidity 0.92.

Within the 304 cycling episodes, mean (median) weeks spent: depression 84 (23), elevation 28 (7), mixed 8 (0), well periods under 8 weeks 11 (2).

**Limits for comparison**

- The sample is conditioned on recovering from the intake episode and having a recurrence, so it excludes people who never recovered and people who never relapsed.
- Mostly inpatients at intake, all white by study design, recruited 1978 to 1981. No bipolar II.
- Hypomania needed 1 week, longer than the 4 days in DSM-IV, so short hypomanias are missed.
- Interviews every 6 months, then yearly. The authors name recall bias as a limit.
- Depressive episodes were 44% of all episodes, fewer than in STEP-BD (72% of recurrences), possibly because 65% entered in mania.
- The abstract's "more than 75% recovered within 1 year" refers to the per-episode Kaplan-Meier values of 76% to 90%.

### 4. BipoSense · occupancy from fortnightly interviews, and alert performance

**Design paper (full text).** Ebner-Priemer et al. 2020. *Digital phenotyping: towards replicable findings with comprehensive assessments and integrative models in bipolar disorders.* Int J Bipolar Disord 8:35. [PMC7677415](https://pmc.ncbi.nlm.nih.gov/articles/PMC7677415/)

- 29 people (17 BP-I, 12 BP-II), mean age 44, 55% female, Dresden. All in full remission at enrolment (YMRS ≤ 12 and MADRS ≤ 12), with at least 3 episodes in the past 5 years.
- 12 months, mean 356 days (SD 15.6). Interview every 2 weeks, 26 per person: SCID-I section A under DSM-5 for the previous 2 weeks, plus YMRS, Bech-Rafaelsen and MADRS for the previous 3 days.
- Daily end-of-day visual analogue scale from "depressed" to "elevated", 0 to 100. This is one bipolar axis, so it does not give separate depressive and manic scores.
- Compliance: 97% interviews, 89% e-diary, 99% sensing.

| State by DSM-5 interview | Days | Share of 10,587 |
|---|---|---|
| Euthymic | 9,509 | 89.8% |
| Depressed | 731 | 6.9% |
| Hypomanic | 291 | 2.7% |
| Manic | 56 | 0.5% |

39 episodes: 21 depressive (0.7 per person), 15 hypomanic (0.5), 3 manic (0.1). Shares are my division of the reported day counts.

**Alert paper (abstract).** Ludwig et al. 2025. *Predicting depressive and manic episodes in patients with bipolar disorder using statistical process control methods on passive sensing data.* J Psychopathol Clin Sci 134:971–981. [PubMed 40689911](https://pubmed.ncbi.nlm.nih.gov/40689911/)

- 26 depressive and 20 (hypo)manic emerging episodes in 28 people.
- Passive sensing did not robustly detect episodes or pre-episode weeks.
- Self-rated daily mood did better than sensing for current episodes, and was limited for pre-episode weeks.
- Personalised control limits did not beat established clinical cut-offs.
- Detections against false alarms were judged insufficient for clinical use even after tuning.
- The abstract gives no sensitivity, false-alarm rate or window length. Those need the paywalled full text.

**Limits for comparison**

- Remitted at entry and recruited for recent recurrence, so occupancy is conditional on that start state.
- The two papers count episodes differently (39 against 46). The abstract does not explain the difference.
- Data: "available from the corresponding author on reasonable request" after further publications. The [analysis code repository](https://github.com/CarlBittendorf/BipoSense) is public. Raw records are not.

### 5. Bos et al. 2022 · early warning signals (full text)

*Anticipating manic and depressive transitions in patients with bipolar disorder using early warning signals.* Int J Bipolar Disord 10:12. [doi:10.1186/s40345-022-00258-4](https://doi.org/10.1186/s40345-022-00258-4) · [PMC8994809](https://pmc.ncbi.nlm.nih.gov/articles/PMC8994809/)

**Sample and design.** 20 people with bipolar I or II in treatment, at least 2 episodes in the previous year, two Dutch tertiary centres. Five momentary assessments a day for about 4 months (mean 18 weeks, range 16 to 32; two pilot participants 3 months). Compliance 76%, mean 491 assessments per person (range 197 to 869). Weekly ASRM and QIDS-SR.

**Definitions**

| Term | Definition |
|---|---|
| Transition | a rise of at least 6 points within one week on ASRM (manic) or QIDS-SR (depressive), with no such rise in the two preceding weeks |
| Warning signal | a significant rise (Kendall tau, Hamed-Rao and false-discovery corrected) in lag-1 autocorrelation or in standard deviation of a momentary item, over the 2 weeks before the transition |
| Window | 2 weeks, 70 observations, moving one observation at a time. Gaussian-kernel detrending. No imputation. |
| Items | 17 momentary affect and symptom items on 0 to 100 scales |
| Comparison periods | about 245 observations with no change of 4 or more on either scale, available for 7 of the 9 people without a transition |

**Values**

- 11 of 20 people had a transition. 4 had two. 15 transitions: 7 manic, 8 depressive.
- Mean rise in the transition week: ASRM 6.7 (SD 1.5), QIDS-SR 11.3 (SD 5.8).
- Mean episode length after transition: manic 1.9 weeks (SD 0.9), depressive 2.6 weeks (SD 3.1).
- Base rates used: manic 7 of 22 (32%), depressive 8 of 22 (36%).

| Transition | Signal | PPV | NPV | Base rate (transition / none) |
|---|---|---|---|---|
| Depressive | autocorrelation | 46% | 63% | 36% / 64% |
| Depressive | standard deviation | 27% | 58% | 36% / 64% |
| Manic | autocorrelation | 48% | 69% | 32% / 68% |
| Manic | standard deviation | 41% | 71% | 32% / 68% |

Agreement between the two signals: 7% overlap for depressive, 28% for manic transitions.

**Limits for comparison**

- A transition here is a jump in a self-report score. No interview confirmed an episode.
- The denominator of 22 is not defined in the main text. It equals 15 transitions plus 7 comparison periods, which is my reading.
- The abstract's range for standard deviation, "29–41%", differs from the results text, which gives 27% for depressive transitions.
- Predictive values are pooled over people and items. Item-level values of 65% to 100% depended on the detrending method.
- During manic transitions, all but two people also scored above the depression threshold.
- Table 1's diagnosis split by transition group does not add up to its totals.
- 20 people with frequent recent episodes. Data on request from the corresponding author.

### 6. Moningka and Mason 2024 · Misperceiving Momentum (full text)

*Misperceiving Momentum: Computational Mechanisms of Biased Striatal Reward Prediction Errors in Bipolar Disorder.* Biol Psychiatry Glob Open Sci 4:100330. [doi:10.1016/j.bpsgos.2024.100330](https://doi.org/10.1016/j.bpsgos.2024.100330) · [PMC11313182](https://pmc.ncbi.nlm.nih.gov/articles/PMC11313182/)

- 21 people with bipolar disorder (18 BP-I, 3 BP-II), diagnosis confirmed by SCID for DSM-IV, out of episode for 2 months, no antipsychotic for 6 months, age 18 to 45. 21 controls matched on age, gender and education. Greater Manchester.
- Roulette task during fMRI: 272 trials in 8 blocks, reward probability 25% or 75%, stakes £3 or £9.

| Ventral striatal tracking | Bipolar | Controls |
|---|---|---|
| Unbiased prediction error | mean 0.28 (SD 0.22), t(20) = 6.16, p < .001, d = 1.27 | mean 0.20 (SD 0.14), t(20) = 6.04, p < .001, d = 1.42 |
| Momentum-biased prediction error | mean 0.75 (SD 1.37), t(20) = 2.61, p = .0063, d = 0.54 | mean 0.19 (SD 1.08), t(20) = 0.78, p = .22, d = 0.18 |

Direct group difference in momentum-biased tracking: t(40) = 1.46, p = .075, d = 0.46. **Not significant.**

**Limits for comparison**

- This is a cross-sectional, trial-scale result in euthymic people. It is not a longitudinal benchmark and gives no rate, duration or period to match.
- The headline is "significant in one group, not in the other". The between-group test did not reach significance. The p-values appear to be one-tailed.
- It supports the direction of a momentum term in a reward loop. It does not constrain that term's time constant over days or weeks.

### 7. Supplementary: Perlis et al. 2006 · STEP-BD recurrence (abstract)

*Predictors of recurrence in bipolar disorder: primary outcomes from STEP-BD.* Am J Psychiatry 163:217–224. [PubMed 16449474](https://pubmed.ncbi.nlm.nih.gov/16449474/)

- 1,469 participants symptomatic at entry. 858 (58.4%) later achieved recovery.
- Of those 858, during up to 24 months: 416 (48.5%) had a recurrence. 298 (34.7%) depressive, 118 (13.8%) manic, hypomanic or mixed.
- Time until 25% had a depressive recurrence: 21.4 weeks. Until 25% had a manic, hypomanic or mixed recurrence: 85.0 weeks.

**Limits.** Guideline-based treatment in specialty clinics. The recovery rule is not stated in the abstract and was not confirmed. Recurrence is measured only in those who recovered.

### 8. digiBP · the one open record (abstract and repository listing)

Sagorac Gruichich et al. 2021. *A digital self-report survey of mood for bipolar disorder.* Bipolar Disord 23:810–820. [doi:10.1111/bdi.13058](https://doi.org/10.1111/bdi.13058) · [repository](https://github.com/cochran4/digiBP)

- 43 people with bipolar disorder, 6 weeks of daily 6-item surveys giving a manic score m and a depressive score d.
- Weekly averages explain YMRS with R² = 0.47 and SIGH-D with R² = 0.58.
- Repository is MIT licensed and holds `longitudinal_analysis_data.xlsx`, `regression_analysis_data.xlsx` and `dailybp.dat`.
- From the prior review, not rechecked: 1,614 of 1,806 possible days have both scores; median within-person correlation +.12 (interquartile range −.10 to +.39) among 42 people.

## Are longer public records with D and M available?

**None found.** I searched Zenodo and DataCite dataset records, ran web searches for open bipolar diary and momentary-assessment data, and read the data statements of the candidate papers.

| Source | Length and cadence | D and M separate | Access |
|---|---|---|---|
| digiBP | 6 weeks, daily, 43 people | yes | **public**, MIT |
| Prechter Longitudinal Study (Cochran 2018) | 4+ years, every 2 months, 178 people; weekly subset of 15 | yes (PHQ-9 and ASRM; SIGH-D and YMRS) | [by request](https://medresearch.umich.edu/labs-departments/centers/prechter-program/research/longitudinal-study-bipolar-disorder/data-requests-repositories), data-use agreement |
| BipoSense | 12 months, daily and fortnightly, 29 people | fortnightly yes; daily is one bipolar axis | on request from authors |
| Bos 2022 | about 4 months, 5 a day plus weekly, 20 people | yes (QIDS-SR and ASRM weekly) | on request from authors |
| Bonsall 2015 (True Colours, Oxford) | weekly QIDS-SR, 42 recruited | ASRM collected at baseline; analysis used depression only | no data statement in the article |
| Collaborative Depression Study (Judd, Solomon) | up to 25 years, weekly ratings | yes | not public |
| STEP-BD | up to 24 months, clinic visits | yes | NIMH Data Archive, data-use agreement |
| Vivli trial packages (lamotrigine, olanzapine, risperidone) | weeks to 18 months, visit-based | yes (clinician scales) | application and agreement; treatment trials |

The Zenodo and DataCite queries returned no bipolar diary or rating time series. Searches that match titles can miss deposits with uninformative names, so this is "not found", not "does not exist".

## Recreating each study's sampling in a simulation

| Benchmark | What to reproduce before comparing |
|---|---|
| Cochran bimonthly | Sample D and M every 61 days for 4 or more years. Map to survey scales. Apply ASRM ≥ 6 and PHQ-9 ≥ 10. Compute per-person Kendall tau, conditional mania rates, dip test and harmonic F test over 0.25 to 3 cycles per year. |
| Cochran weekly | Sample weekly for 24 or more weeks in 15 simulated people. Test 2 to 24 week periods. This is the only test that can see a 7-week cycle. |
| Judd | Rate each week by polarity with a subthreshold level included. Pool weeks over people. Report depressive, elevated, cycling or mixed, and asymptomatic shares. |
| Solomon | Apply onset rules and the 8-week recovery rule. Merge alternating poles separated by under 8 well weeks into one cycling episode. Drop the first episode. Censor at end of run. Use Kaplan-Meier and report quartiles by type. |
| BipoSense | Start in remission. Classify 2-week blocks by episode criteria for 12 months. Report day shares and episodes per person. |
| Bos | Define transitions as a 6-point weekly jump with 2 quiet weeks before. Compute warning signals in 2-week windows at 5 samples a day. Include transition-free periods and report PPV and NPV against base rates. |

Matching one of these by tuning a time constant is weak evidence. Matching Judd's occupancy, Solomon's duration quartiles and Cochran's spectral result with one parameter set would be a stronger test.

## Not checked

- Judd 2002 and 2003 full texts (rating-to-category mapping, per-person distributions).
- Ludwig 2025 full text (numerical alert performance).
- Perlis 2006 full text (recovery rule).
- digiBP article full text and workbook contents. The Europe PMC and NCBI text services returned errors for that article.
- Supplementary files of any paper.
