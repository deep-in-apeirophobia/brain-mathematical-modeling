# Labels defined in the English sections 00 to 03, 08 and 09

The Persian version reuses every label unchanged. Labels are only added, never renamed.

## Sections (fixed for both languages)

`sec:intro`, `sec:data`, `sec:methods`, `sec:gain`, `sec:replication`, `sec:mechanistic`, `sec:thalamus`,
`sec:limits`, `sec:appendix`. Sections 04 to 07 define `sec:gain`, `sec:replication`, `sec:mechanistic` and
`sec:thalamus`; the files below refer to them.

## 03-methods (`sec:methods`)

| Label | What |
| --- | --- |
| `sec:methods-windows` | subsection: notation and windows |
| `sec:methods-models` | subsection: forecasting models |
| `eq:ar` | AR(p), own history |
| `eq:var` | VAR(p), all regions, ridge penalty lambda T |
| `eq:shared` | own history plus q shared signals (global mean or principal components) |
| `eq:sep` | pooled (separable) model |
| `eq:subset` | near / far model (region i sees itself and a set M_i) |
| `tab:models` | table of the forecasting models and their settings |
| `sec:methods-scoring` | subsection: scoring on held-out people; the three analyses (COBRE, UCLA transfer, UCLA within) |
| `eq:rsq` | held-out R2 of one person |
| `eq:gain` | gain over own history, Delta_s(m) = R2_s(m) - R2_s(AR(2)) |
| `sec:methods-controls` | subsection: control analyses |
| `eq:gsr` | global signal regression |
| `eq:symgain` | direction-blind (symmetric) gain: direction-blind fit minus AR(2) |
| `eq:laggain` | lead-lag gain: forward fit minus direction-blind fit |
| `eq:leadlag` | lead-lag matrix A_ij = (C_ij - C_ji)/2; A_ij > 0: j leads i |
| `eq:lagscore` | lag score of a region, row mean of A (negative: leads) |
| `sec:methods-groups` | subsection: patients against controls |
| `eq:design` | person-level regression with covariates |
| `sec:methods-other` | subsection: pointer to the thalamus and mechanistic definitions |
| `sec:methods-plan` | subsection: the frozen plan |
| `tab:plan` | claims H1 to H9 with their drop rules |
| `sec:methods-stats` | subsection: statistics |

## 02-data (`sec:data`)

| Label | What |
| --- | --- |
| `tab:cohorts` | the two cohorts side by side (people, scanner, frames, motion) |
| `tab:pipeline` | differences between the COBRE and UCLA pipelines |
| `sec:data-cobre`, `sec:data-ucla`, `sec:data-thalamus-release`, `sec:data-differences`, `sec:data-licences` | subsections |

## 01-intro (`sec:intro`), 00-abstract

No equations, tables or figures.

## 08-limits-conclusion (`sec:limits`)

| Label | What |
| --- | --- |
| `sec:limits-list` | subsection: limits |
| `sec:limits-change` | subsection: what would change the conclusions |
| `sec:conclusion` | subsection: conclusion |

## 09-appendix (`sec:appendix`)

| Label | What |
| --- | --- |
| `sec:app-params` | every parameter: hand-set or fitted |
| `tab:params-hand` | hand-set values: data, forecasting, thalamus |
| `tab:params-hand-mech` | hand-set values of the mechanistic models |
| `tab:params-fitted` | fitted parameters and what they were fitted on |
| `sec:app-real-sim` | which results are real data and which are simulation |
| `tab:real-sim` | that table |
| `sec:app-deviations` | deviations from the frozen plan |
| `sec:app-reproduce` | how to reproduce |
| `sec:app-machine` | no cloud machine was used |

## Figures from `tools/make_figures.py` (defined in sections 04, 05; suggested labels)

`fig:gain` (report_gain), `fig:forest` (report_forest), `fig:leadlag` (report_leadlag), `fig:groups` (report_groups).

## Change log of the English sections I own (for the Persian version)

- 20:45 `01-intro`: the outcome paragraph now says H3 "was dropped in the transfer test by the rule stated in advance",
  the mechanistic models were not run on the second cohort, the thalamic connectivity difference did not replicate,
  and the group difference in the gain is unresolved.
- 20:45 `02-data`: UCLA paragraph gained the ghost-flag counts, the low-autocorrelation scans and the medication table
  (macros `\suppGhost...`, `\suppLowAc...`, `\suppMed...`); `tab:pipeline` gained a "Medication data" row.
- 20:50 `08-limits-conclusion`: written after the review; three small wording changes at 20:50.
- 20:55 `09-appendix`: the hand-set table was split in two; new label `tab:params-hand-mech`.
- 20:55 `02-data`, `03-methods`: tables `tab:cohorts`, `tab:pipeline`, `tab:models` use `[H]` placement.
- 21:06 `01-intro`: the four bullets on the earlier report are now introduced as questions it left open, not as the
  review's own list, and the coupling bullet no longer says how the earlier report read the gain.
- 21:06 `08-limits-conclusion`: "Neither cohort has a measurement of vascular reactivity" was wrong. UCLA ran a
  breath-holding task (`bht`), which this report did not use. The eye-tracking/EEG sentence now says none was available
  from the resting scans. Please change the Persian text in the same way if it makes either claim.
- 21:06 `09-appendix`: step 8 names the three scripts without `./py` in front of each.
- 21:10 `00-abstract`: UCLA thalamus data called globally regressed and unscrubbed; `02-data`: medication counts called a post hoc count.
