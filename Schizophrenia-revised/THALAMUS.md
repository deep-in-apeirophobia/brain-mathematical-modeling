# Thalamus against sensorimotor cortex: is there a state, or only connectivity?

Secondary question of the project (item 4). Code: `thalamus.py`. Numbers: `results/thalamus_cobre.json` (group
aggregates only). Figures: `figures/thalamus_cobre_*.png`. Tests: `tests/test_thalamus.py`.

## Answer in four lines

1. In COBRE (42 patients, 55 controls) patients have a **more positive thalamus-sensorimotor correlation** than
   controls (raw signals: r = 0.42 against 0.30, d = +0.43, p = 0.033). This is the published hyperconnectivity
   finding, and it is ordinary static connectivity.
2. Patients spend **less time with the two signals in opposition** (raw: 9.4% against 12.1% of frames, p = 0.048) and
   have shorter opposition episodes. Both differences are **exactly what the correlation alone predicts**: a Gaussian
   with each person's own r, and phase-randomised surrogates, give the same group difference.
3. The **excess** of occupancy or dwell over those expectations shows **no group difference** in any version (raw,
   centred over regions, centred over networks; all p > 0.29). Nothing state-like was found.
4. The pre-stated drop rule, part (i), is **triggered by COBRE alone**. The state claim should be dropped. What
   remains worth testing in the second cohort is item 1, the connectivity difference.

## Definitions (fixed before any group difference was computed)

x_i(t) is the z-scored signal of region i at kept frame t of one person. z[·] means z-scoring over that person's kept
frames. Only two index lists are needed, thalamus (Th) and sensorimotor (Sm), so any parcellation works.

| Version | Signals |
|---|---|
| raw | T(t) = z[ mean_{i∈Th} x_i(t) ], S(t) = z[ mean_{i∈Sm} x_i(t) ] |
| centred | the same after x_i(t) ← x_i(t) − (1/N) Σ_j x_j(t), the mean over all N regions at each frame |
| netcentred | COBRE only, for continuity with the earlier review: regions are averaged into the 10 networks, the mean over the 10 networks at each frame is subtracted, T and S are the thalamus and somatomotor network signals |

COBRE: Th = left and right thalamus (2 regions), Sm = the 14 Schaefer somatomotor parcels, N = 114.

Measures per person, threshold c = 0.5:

- **(a) r** = corr(T, S) over kept frames. Group tests use r_z = atanh(r). This is the baseline every state claim
  must beat.
- **(b) occupancy** occ = share of kept frames with (T > c and S < −c) or (T < −c and S > c). The two terms are
  reported separately as "T up, S down" and "T down, S up".
- **(c) dwell** = opposition frames / opposition episodes. An episode is a maximal set of consecutive opposition
  frames inside one run of consecutive kept frames (scrubbing gaps end an episode). Undefined for a person with no
  opposition frame (2 people in the raw version).
- **(d) expected from connectivity alone**
  - Gaussian: occ_gauss = 2·P(X > c, Y < −c) = 2 ∫_c^∞ φ(x) Φ((−c − r x)/√(1 − r²)) dx for a standard bivariate
    Gaussian with the person's own r. For r = 0 this is 2(1 − Φ(0.5))² = 19.0%.
  - Surrogates: 500 per person. The same random phase is added to the Fourier coefficients of T and S
    ([Prichard and Theiler 1994](https://doi.org/10.1103/PhysRevLett.73.951)). This keeps both power spectra and the
    cross-spectrum, so r is kept exactly. Episodes are counted with the same run boundaries as in the data.
  - **Excess** = observed − expected: occ − occ_gauss, occ − occ_surr, dwell − dwell_surr.

A state claim needs (1) an excess different from zero and (2) a patient-control difference in that excess.

Group tests: patients minus controls with `core.design` (age, sex, mean framewise displacement, kept frames),
`core.ols` Freedman-Lane permutation p (5000 permutations), Cohen's d, stratified bootstrap 95% interval of the
unadjusted difference (10 000 resamples). Each test is repeated with the global-signal amplitude as a covariate.
Primary state tests: excess occupancy over surrogates and excess dwell over surrogates, raw and centred (four tests;
Bonferroni threshold 0.0125). Everything else is secondary and uncorrected.

### What was fixed when

- Before the first COBRE run: all definitions above, the tests, and the within-cohort drop rule as coded in
  `thalamus.drop_rule()`. The three drop conditions came with the task brief.
- After the first run, two things changed, neither touching a number in the JSON: the legend position in one figure,
  and the added function `null_calibration()` (see "Dwell excess" below). This document was written after the run.

## Drop rule (stated in advance)

Drop the state claim if any of these holds:

- **(i)** The excess of occupancy or dwell over surrogates shows no group difference in the raw version. Coded as:
  for both excess measures, not (permutation p < 0.05 and a bootstrap interval that excludes zero).
- **(ii)** A group difference in the excess appears only after centring (either kind), not in the raw version.
- **(iii)** The second cohort does not show a same-sign difference within scanner (each scanner on its own, and the
  estimate with scanner as a covariate).

**COBRE status: (i) is triggered.** (ii) is not triggered, because the excess shows no group difference after centring
either. (iii) cannot be evaluated inside one cohort.

## COBRE results

Patients minus controls. "Adjusted β" is the group coefficient with the four covariates; p is its permutation p.
Dwell is in frames (1 frame = 2 s).

**Raw signals**

| Measure | Controls | Patients | Difference [95% bootstrap] | Cohen's d | Adjusted β | p | β with GS amplitude | p with GS |
|---|---|---|---|---|---|---|---|---|
| (a) T-S correlation r | 0.296 | 0.417 | +0.121 [+0.014, +0.229] | +0.43 | +0.138 | 0.033 | +0.208 | 0.002 |
| (a) Fisher z of r | 0.340 | 0.476 | +0.136 [+0.006, +0.268] | +0.39 | +0.158 | 0.045 | +0.256 | 0.002 |
| (b) opposition occupancy, % | 12.07 | 9.44 | −2.63 [−5.41, +0.06] | −0.37 | −3.22 | 0.048 | −4.73 | 0.006 |
| (b) T up, S down, % | 6.14 | 4.65 | −1.49 [−2.97, −0.05] | −0.39 | −1.58 | 0.071 | −2.45 | 0.007 |
| (b) T down, S up, % | 5.93 | 4.79 | −1.14 [−2.64, +0.30] | −0.30 | −1.64 | 0.056 | −2.27 | 0.012 |
| (c) dwell, frames | 1.333 | 1.177 | −0.157 [−0.258, −0.056] | −0.60 | −0.117 | 0.046 | −0.143 | 0.026 |
| expected occupancy, Gaussian, % | 12.24 | 9.29 | −2.95 [−5.49, −0.45] | −0.44 | −3.37 | 0.027 | −4.93 | 0.002 |
| expected occupancy, surrogates, % | 12.38 | 9.42 | −2.95 [−5.53, −0.42] | −0.43 | −3.41 | 0.028 | −4.99 | 0.002 |
| expected dwell, surrogates, frames | 1.272 | 1.175 | −0.096 [−0.157, −0.036] | −0.60 | −0.074 | 0.039 | −0.100 | 0.008 |
| (d) **excess** occupancy over Gaussian, points | −0.17 | +0.15 | +0.32 [−0.59, +1.25] | +0.13 | +0.15 | 0.78 | +0.20 | 0.73 |
| (d) **excess** occupancy over surrogates, points | −0.30 | +0.02 | +0.32 [−0.57, +1.25] | +0.14 | +0.19 | 0.73 | +0.27 | 0.65 |
| (d) **excess** dwell over surrogates, frames | +0.057 | −0.001 | −0.058 [−0.124, +0.005] | −0.34 | −0.039 | 0.31 | −0.043 | 0.31 |

**Centred over all regions at each frame**

| Measure | Controls | Patients | Difference [95% bootstrap] | Cohen's d | Adjusted β | p | β with GS amplitude | p with GS |
|---|---|---|---|---|---|---|---|---|
| (a) T-S correlation r | −0.239 | −0.061 | +0.178 [+0.074, +0.279] | +0.67 | +0.202 | 0.002 | +0.180 | 0.007 |
| (a) Fisher z of r | −0.265 | −0.071 | +0.195 [+0.078, +0.307] | +0.65 | +0.222 | 0.002 | +0.191 | 0.011 |
| (b) opposition occupancy, % | 24.89 | 20.68 | −4.21 [−7.38, −0.89] | −0.51 | −5.00 | 0.009 | −3.60 | 0.079 |
| (b) T up, S down, % | 12.56 | 10.57 | −1.99 [−3.65, −0.30] | −0.46 | −2.20 | 0.029 | −1.53 | 0.155 |
| (b) T down, S up, % | 12.32 | 10.11 | −2.22 [−3.91, −0.45] | −0.50 | −2.79 | 0.006 | −2.08 | 0.053 |
| (c) dwell, frames | 1.611 | 1.400 | −0.211 [−0.317, −0.099] | −0.75 | −0.177 | 0.006 | −0.137 | 0.040 |
| expected occupancy, Gaussian, % | 25.61 | 20.88 | −4.73 [−7.42, −1.95] | −0.66 | −5.41 | 0.002 | −4.70 | 0.010 |
| expected occupancy, surrogates, % | 25.87 | 21.17 | −4.69 [−7.43, −1.87] | −0.65 | −5.44 | 0.002 | −4.70 | 0.010 |
| expected dwell, surrogates, frames | 1.549 | 1.372 | −0.177 [−0.257, −0.094] | −0.84 | −0.139 | 0.003 | −0.120 | 0.016 |
| (d) **excess** occupancy over Gaussian, points | −0.72 | −0.20 | +0.52 [−0.88, +1.90] | +0.15 | +0.42 | 0.61 | +1.10 | 0.19 |
| (d) **excess** occupancy over surrogates, points | −0.98 | −0.50 | +0.48 [−0.90, +1.86] | +0.14 | +0.45 | 0.58 | +1.10 | 0.20 |
| (d) **excess** dwell over surrogates, frames | +0.062 | +0.028 | −0.033 [−0.096, +0.030] | −0.21 | −0.038 | 0.29 | −0.017 | 0.65 |

**Centred over the 10 networks at each frame (the earlier review's centring)**

| Measure | Controls | Patients | Difference [95% bootstrap] | Cohen's d | Adjusted β | p | β with GS amplitude | p with GS |
|---|---|---|---|---|---|---|---|---|
| (a) T-S correlation r | −0.343 | −0.165 | +0.178 [+0.078, +0.274] | +0.69 | +0.209 | 0.001 | +0.191 | 0.003 |
| (a) Fisher z of r | −0.392 | −0.184 | +0.208 [+0.088, +0.322] | +0.67 | +0.245 | 0.001 | +0.212 | 0.006 |
| (b) opposition occupancy, % | 28.08 | 23.53 | −4.55 [−7.60, −1.36] | −0.56 | −6.23 | 0.001 | −5.44 | 0.006 |
| (b) T up, S down, % | 14.15 | 11.87 | −2.27 [−3.86, −0.63] | −0.53 | −2.96 | 0.003 | −2.50 | 0.018 |
| (b) T down, S up, % | 13.93 | 11.65 | −2.28 [−4.00, −0.52] | −0.52 | −3.27 | 0.001 | −2.94 | 0.007 |
| (c) dwell, frames | 1.670 | 1.463 | −0.207 [−0.327, −0.083] | −0.66 | −0.192 | 0.007 | −0.169 | 0.027 |
| expected occupancy, Gaussian, % | 28.59 | 23.57 | −5.01 [−7.73, −2.19] | −0.69 | −5.90 | 0.001 | −5.23 | 0.003 |
| expected occupancy, surrogates, % | 28.88 | 23.81 | −5.07 [−7.82, −2.20] | −0.69 | −6.04 | 0.001 | −5.36 | 0.003 |
| expected dwell, surrogates, frames | 1.604 | 1.413 | −0.191 [−0.273, −0.105] | −0.87 | −0.157 | 0.001 | −0.134 | 0.008 |
| (d) **excess** occupancy over Gaussian, points | −0.51 | −0.04 | +0.46 [−0.81, +1.77] | +0.14 | −0.33 | 0.65 | −0.21 | 0.79 |
| (d) **excess** occupancy over surrogates, points | −0.80 | −0.28 | +0.52 [−0.73, +1.83] | +0.16 | −0.19 | 0.80 | −0.08 | 0.92 |
| (d) **excess** dwell over surrogates, frames | +0.066 | +0.049 | −0.016 [−0.090, +0.060] | −0.09 | −0.036 | 0.41 | −0.035 | 0.46 |

The network-centring line reproduces the direction of the earlier review (patients spend less time in
thalamus-against-sensory configurations) with a fixed contrast. The hidden Markov model itself was not rerun here.

### What the table says

- **Centring creates the anticorrelation.** In controls r goes from +0.30 (raw) to −0.24 (centred over regions) and
  −0.34 (centred over networks), and opposition occupancy doubles from 12% to 25-28%. This is the effect
  [Murphy et al. 2009](https://doi.org/10.1016/j.neuroimage.2008.09.036) describe for global signal regression.
  The group difference in occupancy also grows with centring (2.6, 4.2, 4.6 points).
- **The group difference does not need centring to exist**, but in the raw version it is weak (p = 0.048 for
  occupancy, 0.045 for r_z) and would not survive any correction for the number of measures.
- **Occupancy is a re-expression of r.** The Gaussian expectation, computed from r alone, has the same group
  difference as the observed occupancy in every version (raw: −2.95 expected, −2.63 observed). The excess is within
  about one percentage point of zero in both groups, and its group difference is within ±1.3 points (raw interval
  −0.57 to +1.25), against an occupancy difference of −2.6.
- **Dwell is shorter in patients, and so is the surrogate dwell** (raw: −0.157 observed, −0.096 expected). The
  remaining excess difference is −0.058 frames, about 0.1 s, d = −0.34, adjusted p = 0.31. Its unadjusted interval
  ends at +0.005, so this is the weakest part of the negative result: a small dwell effect in the raw version is not
  excluded, it is only unsupported. It shrinks further after centring (d = −0.21 and −0.09).
- **Sign of the opposition does not matter.** "T up, S down" and "T down, S up" occupy the same share of frames in
  both groups (asymmetry within ±0.5 points of zero, no group difference, p > 0.3).

### Is the excess different from zero at all?

| Version | Excess occupancy over surrogates, all people [95%], sign-flip p | Excess dwell over surrogates, all people [95%], p |
|---|---|---|
| raw | −0.16 points [−0.62, +0.29], 0.49 | +0.032 frames [−0.002, +0.068], 0.08 |
| centred | −0.77 points [−1.46, −0.10], 0.034 | +0.047 frames [+0.015, +0.080], 0.005 |
| netcentred | −0.58 points [−1.23, +0.05], 0.088 | +0.059 frames [+0.021, +0.097], 0.002 |

Dwell is a few hundredths of a frame longer than in the surrogates, mostly after centring. This is not evidence of a
state, for the reason in the next paragraph.

**Dwell excess: a bias from scrubbing.** The surrogate is built on the kept frames as if they were one continuous
series, so its autocorrelation inside runs is slightly lower than in the data. `thalamus.null_calibration()`
(`./py thalamus.py calibrate`) pushes pairs of purely linear Gaussian AR(1) series through the same measures with
COBRE's real scrubbing patterns: the dwell excess is +0.011 (AR coefficient 0.5, SE 0.007), +0.015 (0.5, negative
correlation) and +0.050 frames (0.75, SE 0.013), against +0.002 to +0.010 with no frames removed. The occupancy
excess is unbiased (all within 0.2 points of zero). So a dwell excess of +0.03 to +0.06 frames is what a process with
no states at all produces under this scrubbing. Patients have more runs per person than controls (5.7 against 4.2),
which would push their dwell excess up, not down; the group difference is not explained by this bias, but it is not
significant either.

### Unseen people inside COBRE

Two disjoint halves of the people, stratified by diagnosis, 200 random splits plus one fixed-seed split.

| Measure (raw) | Fixed split: d in half A, half B | Share of 200 splits where both halves have the full-sample sign |
|---|---|---|
| Fisher z of r | +0.05, +0.75 | 95.5% |
| occupancy | 0.00, −0.73 | 94% |
| excess occupancy over surrogates | +0.42, −0.16 | 29.5% |
| excess dwell over surrogates | −0.42, −0.26 | 76% |

The connectivity and occupancy differences usually keep their sign in both halves, although in the fixed split one
half shows nothing. The excess occupancy flips sign, as a quantity near zero does. After centring the first two rows
are at 98-100% and the excess rows stay at 23-37% and 60-69%.

## Vigilance as the competing explanation

No eye tracking, EEG or physiological recording exists for this cohort. Everything below is a proxy.

**(i) Global-signal amplitude**: the SD over frames of the mean over regions of the z-scored signals. Its square is
the mean of the person's whole correlation matrix (diagonal included), so it is the same number as mean connectivity.
[Wong et al. 2013](https://doi.org/10.1016/j.neuroimage.2013.07.057) found it negatively related to EEG vigilance
across people.

- Patients have a **lower** amplitude than controls: 0.484 against 0.548, d = −0.72, p = 0.0006. If the amplitude
  tracked drowsiness here, controls would be the drowsier group, which is the opposite of what the vigilance
  explanation of a patient effect needs.
- Adding it as a covariate does not remove the raw connectivity difference; it makes it larger (β 0.158 → 0.256,
  p 0.045 → 0.002), because raw r rises with the amplitude (r = +0.21 across people) and patients have less of it.
  After centring the covariate weakens the occupancy difference (p 0.009 → 0.079) but not the r difference
  (p = 0.011).
- The excess measures are unrelated to the amplitude in the raw version (|r| ≤ 0.12 in all people and in each group).

**(ii) Time in scan** (first against second half of the 150 acquired frames, 2.5 minutes each; 95 people have at
least 20 kept frames in both halves).

- The global-signal amplitude does not drift: +0.004, interval −0.025 to +0.032, p = 0.81, and no group difference
  in drift (p = 0.65).
- Raw r_z falls slightly and occupancy rises slightly from the first to the second half (r_z −0.055, p = 0.12;
  occupancy +1.6 points, p = 0.07). Neither is significant and neither differs between groups (p = 0.67 and 0.99).
- The group differences have the same sign in the first half, with half the data: raw r_z d = +0.28 (p = 0.09;
  p = 0.018 with first-half amplitude as covariate), raw occupancy d = −0.27 (p = 0.07); centred r_z d = +0.66
  (p = 0.0008), centred occupancy d = −0.45 (p = 0.013). The excess shows no group difference in either half.

**(iii) Correlations across people** are in the JSON under `proxy_corr` for every measure against the amplitude, its
drift and framewise displacement. Raw r_z against amplitude: +0.21 (all), +0.44 (patients), +0.23 (controls). The
largest association of a state measure is the network-centred excess occupancy against amplitude drift in patients
(r = +0.40, p = 0.011, uncorrected, the largest of 54 correlations between the two primary excess measures and the
proxies).

**What the proxies can and cannot rule out.** They give no sign that patients were drowsier, and the group
difference is not confined to the later part of the scan. They cannot show that vigilance was equal. The amplitude is
mean connectivity by construction and is changed by diagnosis, medication, breathing and head motion as well as by
arousal. A lower amplitude in patients does not prove they were more awake. Half a scan is 2.5 minutes, and
[Tagliazucchi and Laufs 2014](https://doi.org/10.1016/j.neuron.2014.03.020) report loss of wakefulness in a third of
people within 3 minutes, so the first half is not a guaranteed awake period. A constant vigilance difference between
groups over the whole scan would leave no trace in the drift measures. Only a recorded vigilance signal could settle
this. [Chang et al. 2016](https://doi.org/10.1073/pnas.1520613113) derive such an index from the fMRI data
themselves; that was not done here.

## Running it on the second cohort

```python
import thalamus
res = thalamus.run(co, thal_idx, smn_idx, "thalamus_ucla", strata=scanner_labels)
```

- `co` is a dict like `core.load_cobre()` returns: `series` (kept frames × regions per person), `frames` (acquired
  frame index of every kept frame), `sub` (columns `age`, `sex`, `fd`, `frames`, `group`), `patient`, `name`.
- `thal_idx`, `smn_idx` are column indices into `series`: both thalami; pre- and postcentral plus paracentral cortex
  of both hemispheres. Centring uses all columns of `series`, so pass all regions.
- With `strata`, every group test is also run inside each stratum (`within_stratum`) and once with the stratum as
  dummy covariates (`group_stratum_covariate`, and `group_stratum_gs` with the amplitude added). `drop_rule` then
  uses the stratum-covariate test.
- Signs to match from COBRE (raw): r_z patients > controls; occupancy and dwell patients < controls. For the excess
  there is no COBRE sign to match, because no difference was found.
- `core.load_ucla()` as it stands returns 100 cortical parcels with no thalamus, so it cannot feed this function.
- The scan midpoint is half of the largest acquired frame index in the cohort. If scanners differ in scan length,
  the half split is not at each scanner's own midpoint.

## Limits

- **Medication.** The subject table has no medication or dose column. Antipsychotics change thalamocortical signals
  and arousal, and nothing here can separate illness from treatment.
- **Motion.** Mean framewise displacement and the number of kept frames are covariates, and high-motion frames are
  removed, but patients still have more interrupted runs (5.7 against 4.2 per person). Dwell is the measure most
  exposed to this.
- **Vascular and haemodynamic differences.** Thalamus and cortex differ in vascular supply and haemodynamic delay.
  A group difference in delay would change a zero-lag correlation and a frame-wise opposition count without any
  change in neural coupling. Per-region z-scoring removes amplitude differences but not delay differences.
- **Sleepiness.** See the previous section: proxies only.
- **Thalamus as one region.** Two atlas regions stand for the whole thalamus. The published findings separate
  thalamic subdivisions ([Woodward et al. 2012](https://doi.org/10.1176/appi.ajp.2012.12010056) report increased
  motor/somatosensory-thalamic and reduced prefrontal-thalamic connectivity;
  [Anticevic et al. 2014](https://doi.org/10.1093/cercor/bht165)).
- **Short scans.** 60 to 150 kept frames per person. Two-frame episodes dominate, so dwell has little range
  (1.2 to 1.7 frames on average).
- **One threshold.** c = 0.5 was fixed in advance and no other value was tried. A state visible only at extreme
  amplitudes would be missed.
- **Surrogates test one kind of structure.** They keep second-order linear structure of the pair (T, S). A state
  defined by a third signal would not show here.
- **Multiple measures.** Twelve measures in three versions; only the four primary state tests were protected, and
  none of them is close to significant. The p values for r and occupancy in the raw version (0.03 to 0.05) are
  uncorrected.
- **One cohort, one site.** Nothing here has been tested on unseen people from another scanner yet.

## Sources

Bibliographic data of all seven were checked against Crossref on 2027-01-01, and the abstracts of Murphy, Woodward,
Wong and Tagliazucchi against PubMed. The specific claim that drowsiness moves thalamic and sensorimotor signals in
opposite directions was not checked against the full text of Chang et al. and is not relied on above.

- Murphy K, Birn RM, Handwerker DA, Jones TB, Bandettini PA (2009). The impact of global signal regression on resting
  state correlations: are anti-correlated networks introduced? NeuroImage 44:893-905.
  https://doi.org/10.1016/j.neuroimage.2008.09.036
- Woodward ND, Karbasforoushan H, Heckers S (2012). Thalamocortical dysconnectivity in schizophrenia.
  Am J Psychiatry 169:1092-1099. https://doi.org/10.1176/appi.ajp.2012.12010056
- Anticevic A, Cole MW, Repovs G, et al. (2014). Characterizing thalamo-cortical disturbances in schizophrenia and
  bipolar illness. Cerebral Cortex 24:3116-3130. https://doi.org/10.1093/cercor/bht165
- Wong CW, Olafsson V, Tal O, Liu TT (2013). The amplitude of the resting-state fMRI global signal is related to EEG
  vigilance measures. NeuroImage 83:983-990. https://doi.org/10.1016/j.neuroimage.2013.07.057
- Chang C, Leopold DA, Schölvinck ML, et al. (2016). Tracking brain arousal fluctuations with fMRI.
  PNAS 113:4518-4523. https://doi.org/10.1073/pnas.1520613113
- Tagliazucchi E, Laufs H (2014). Decoding wakefulness levels from typical fMRI resting-state data reveals reliable
  drifts between wakefulness and sleep. Neuron 82:695-708. https://doi.org/10.1016/j.neuron.2014.03.020
- Prichard D, Theiler J (1994). Generating surrogate data for time series with several simultaneously measured
  variables. Phys Rev Lett 73:951-954. https://doi.org/10.1103/PhysRevLett.73.951

This is a research analysis of group data. It says nothing about any individual and is not clinical advice.
