# Item 3: is the 2 s forecast mechanistic?

Code: `mechanistic.py` (analysis), `wholebrain.py` (mean field model), `tests/test_mechanistic.py` (11 tests, 2 s).
Results: `results/mechanistic_cobre.json` (all 114 regions) and `results/mechanistic_cobre_cortex.json` (the 100
cortical parcels only, the form a cortex-only cohort will have). Figures: `figures/mechanistic_cobre*_*.png`.
Run: `./py mechanistic.py` (about 9 minutes on 3 processes), `./py mechanistic.py --cortex`,
`./py -m pytest tests/test_mechanistic.py -q`. On another cohort: `mechanistic.run(co, out_name)`.

## 1. Results on COBRE (97 people, 42 patients; every R2 is on held-out people)

### 1.1 Conclusions

1. **The unconstrained VAR(2) stays the best forecast.** No connectome-constrained model and no mean field model
   beats it. The closest is b3 (free coefficients on the 26% of region pairs that have a connectome edge):
   R2 .272 against .274, difference −.0019 [−.0043, +.0006].
2. **The connectome helps, by a very small amount.** The real connectome beats every one of its nulls in b1, b2 and
   b3 (p at the smallest value the number of nulls allows; every paired interval excludes zero). The size is +.001 to
   +.002 R2 for b1 and b2, and for b3 +.005 over a random mask and +.0016 over a distance-matched mask. The gain of
   VAR(2) over AR(2) is .029. A random 26% of the regions already gives 77% of that gain (.022), and a
   distance-matched 26% gives 88% (.025). Anatomy beyond distance adds about 6% of it.
   *Dropped if*, in the second cohort, the real connectome's mean R2 is not above the 97.5% point of the permuted
   nulls, or the paired interval against the distance-matched mask (b3) or the distance-rank surrogate (b1, b2)
   includes zero.
3. **One or two gains on the connectome-weighted input (b1, b2) recover a tenth to a fifth of the VAR gain**
   (+.003 to +.006 of .029). A model with no anatomy, own history plus the global signal, gets the same (+.0046 with
   the same 456 coefficients as b2). So b1 and b2 mostly measure a shared signal.
4. **The mean field model does not forecast better than own history. This is a negative result.** R2 .201 against
   .245 for AR(2): −.044 [−.055, −.035], better in 17 of 97 people. Using only each region's own two frames, the same
   fitted model gets .236 (−.0086 [−.0098, −.0074] against AR(2)): its autocorrelations are nearly right, and its
   between-region structure makes the forecast worse. With the connectome's labels permuted the model fits the
   covariances worse (loss .034 to .035 against .030) but forecasts slightly better (.207 to .211 in all 9
   permutations). So in this model the anatomy does not help the forecast.
   *The claim "a mean field model on the connectome forecasts BOLD" is dropped as it stands.* It would come back if
   a version fitted only on training people beat AR(2) on held-out people and beat its own permuted-connectome null.
5. **The gain of all regions over own history needs no directed coupling.** In the fitted mean field model the
   whole gain is averaging out measurement noise (section 1.4). This does not prove that the data's gain is
   denoising. It shows that a gain of this size is what shared slow signals plus independent noise produce.
6. **Patients versus controls: nothing beats plain measurement noise.** Adding white noise to the controls
   reproduces the lower R2 of both AR(2) and VAR(2) and the unchanged gain (fit error .003 on two numbers). Every
   biological one-parameter change fits worse (error .018 to .038). The changes of coupling, excitation and
   inhibition predict a smaller gain in patients and less local noise predicts a larger one; the data show neither.
   None of them predicts the pattern of connectivity change (no interval excludes zero on the positive side). Only
   the local-noise change gives a positive thalamus-somatomotor change (+.017, observed +.087), and its overall
   pattern is anti-correlated with the data. Measurement noise does not pass the connectivity test either: it
   predicts a thalamus-somatomotor decrease (−.025), and its pattern correlation is +.33 with a permutation p of .14
   (+.10 with cortex only). So noise is the best and simplest account of the forecastability difference, and the
   connectivity difference holds something that neither noise nor any single parameter of this model explains.
   *A biological reading of the forecastability difference is not supported.* It would be supported if a parameter
   change fitted the two forecastability numbers at least as well as noise and also predicted the connectivity change
   with an interval above zero and the right thalamus-somatomotor sign.

### 1.2 All models, same held-out frames

Free parameters: coefficients fitted to the forecast target, except for the mean field model, where the 8 parameters
are fitted to training covariances and none to the target. "Wins": people in whom the model has the higher R2.
Figure: `figures/mechanistic_cobre_table.png`.

| Model | Free parameters | R2 | R2 controls | R2 patients | Minus AR(2) [95% CI] | Wins vs AR(2) | Minus VAR(2) [95% CI] | Wins vs VAR(2) |
|---|---|---|---|---|---|---|---|---|
| AR(2) | 228 | .245 | .275 | .205 | – | – | −.0287 [−.0342, −.0234] | 14/97 |
| VAR(2), ridge .05 | 25,992 | .274 | .302 | .236 | +.0287 [+.0234, +.0342] | 83/97 | – | – |
| Own history + global signal | 456 | .250 | .281 | .209 | +.0046 [+.0031, +.0061] | 72/97 | −.0241 [−.0290, −.0192] | 18/97 |
| b1 global gain, raw connectome | 230 | .248 | .279 | .208 | +.0031 [+.0015, +.0045] | 64/97 | −.0257 [−.0307, −.0207] | 16/97 |
| b2 regional gain, raw connectome | 456 | .250 | .281 | .210 | +.0052 [+.0035, +.0068] | 73/97 | −.0235 [−.0285, −.0187] | 19/97 |
| b1 global gain, norm connectome | 230 | .249 | .279 | .208 | +.0036 [+.0019, +.0053] | 67/97 | −.0251 [−.0302, −.0201] | 16/97 |
| b2 regional gain, norm connectome | 456 | .250 | .281 | .210 | +.0056 [+.0038, +.0072] | 73/97 | −.0231 [−.0281, −.0183] | 21/97 |
| b3 connectome edges only | 6,952 | .272 | .301 | .234 | +.0269 [+.0229, +.0310] | 90/97 | −.0019 [−.0043, +.0006] | 39/97 |
| b1 global gain, distance-rank surrogate of raw | 230 | .247 | .278 | .207 | +.0023 [+.0010, +.0034] | 62/97 | −.0265 [−.0316, −.0215] | 15/97 |
| b2 regional gain, distance-rank surrogate of raw | 456 | .250 | .281 | .209 | +.0047 [+.0033, +.0060] | 79/97 | −.0240 [−.0291, −.0191] | 17/97 |
| b1 global gain, distance-rank surrogate of norm | 230 | .247 | .278 | .207 | +.0023 [+.0010, +.0035] | 62/97 | −.0265 [−.0316, −.0215] | 14/97 |
| b2 regional gain, distance-rank surrogate of norm | 456 | .250 | .281 | .209 | +.0049 [+.0035, +.0062] | 77/97 | −.0238 [−.0289, −.0190] | 17/97 |
| b3 null mask: labels permuted (mean of 100) | 6,952 | .267 | .295 | .229 | +.0216 [+.0180, +.0254] | 87/97 | −.0071 [−.0095, −.0047] | 29/97 |
| b3 null mask: random, same edges per region (mean of 100) | 6,952 | .267 | .295 | .229 | +.0220 [+.0183, +.0258] | 88/97 | −.0067 [−.0091, −.0043] | 27/97 |
| b3 null mask: distance-matched (mean of 100) | 6,952 | .270 | .299 | .232 | +.0252 [+.0215, +.0291] | 90/97 | −.0035 [−.0057, −.0012] | 37/97 |
| Dynamic mean field model | 8 | .201 | .236 | .154 | −.0444 [−.0547, −.0349] | 17/97 | −.0731 [−.0841, −.0626] | 4/97 |
| Dynamic mean field model, own history only | 8 | .236 | .265 | .199 | −.0086 [−.0098, −.0074] | 6/97 | −.0373 [−.0429, −.0318] | 7/97 |
| Dynamic mean field model, connectome labels permuted (mean of 9) | 8 | .209 | .241 | .167 | −.0355 [−.0451, −.0267] | 19/97 | −.0643 [−.0740, −.0553] | 6/97 |

Nulls in detail (figure: `figures/mechanistic_cobre_nulls.png`):

| Model | Null | Number of nulls | Real R2 | Null R2: mean [2.5%, 97.5%] | Largest null | p (one-sided) | Real minus null per person [95% CI] | People where real is higher |
|---|---|---|---|---|---|---|---|---|
| b1 global gain, raw connectome | permuted labels | 200 | 0.2480 | 0.2468 [0.2464, 0.2471] | 0.2472 | 0.005 | +.0012 [+.0008, +.0016] | 69/97 |
| b1 global gain, raw connectome | distance-rank surrogate | 1 | – | 0.2471 | – | – | +.0008 [+.0004, +.0013] | 68/97 |
| b2 regional gain, raw connectome | permuted labels | 200 | 0.2501 | 0.2492 [0.2488, 0.2495] | 0.2498 | 0.005 | +.0009 [+.0004, +.0014] | 60/97 |
| b2 regional gain, raw connectome | distance-rank surrogate | 1 | – | 0.2496 | – | – | +.0005 [+.0001, +.0009] | 58/97 |
| b1 global gain, norm connectome | permuted labels | 200 | 0.2485 | 0.2469 [0.2466, 0.2471] | 0.2473 | 0.005 | +.0017 [+.0011, +.0022] | 70/97 |
| b1 global gain, norm connectome | distance-rank surrogate | 1 | – | 0.2471 | – | – | +.0014 [+.0008, +.0019] | 69/97 |
| b2 regional gain, norm connectome | permuted labels | 200 | 0.2505 | 0.2490 [0.2487, 0.2494] | 0.2495 | 0.005 | +.0015 [+.0008, +.0021] | 61/97 |
| b2 regional gain, norm connectome | distance-rank surrogate | 1 | – | 0.2498 | – | – | +.0007 [+.0001, +.0012] | 59/97 |
| b3 connectome edges only | permuted labels | 100 | 0.2717 | 0.2665 [0.2654, 0.2677] | 0.2682 | 0.010 | +.0052 [+.0042, +.0062] | 84/97 |
| b3 connectome edges only | random same degree | 100 | 0.2717 | 0.2669 [0.2660, 0.2680] | 0.2684 | 0.010 | +.0048 [+.0039, +.0058] | 81/97 |
| b3 connectome edges only | distance matched | 100 | 0.2717 | 0.2701 [0.2695, 0.2707] | 0.2709 | 0.010 | +.0016 [+.0009, +.0023] | 66/97 |
| Dynamic mean field model | permuted labels | 9 | 0.2005 | 0.2094 [0.2070, 0.2107] | 0.2107 | 1.000 | −.0089 [−.0126, −.0054] | 30/97 |

p = .005 (200 nulls) and .010 (100 nulls) are the smallest possible values. Even a permuted connectome gives b1 a
gain over AR(2) (.2468 against .2449): any weighted average of other regions carries the shared signal.

### 1.3 Mean field model: fitted parameters (fitted on training people, real data)

| Parameter | Mean over 5 folds | Range over folds | Fit to all controls (used in 1.5) |
|---|---|---|---|
| G | 1.418 | 1.360 to 1.494 | 1.647 |
| w0 | 1.020 | 0.906 to 1.080 | 0.641 |
| w1 | -0.253 | -0.327 to -0.170 | -0.266 |
| log_kappa | -5.240 | -5.996 to -4.667 | -4.316 |
| log_eta_cortex | -1.071 | -1.102 to -1.043 | -1.170 |
| log_eta_deep | -0.121 | -0.160 to -0.087 | -0.165 |
| log_hrf_stretch | -0.266 | -0.281 to -0.243 | -0.237 |
| callosal_h | 11.343 | 9.734 to 11.998 | 9.920 |

kappa = exp(log_kappa), eta = exp(log_eta): measurement noise variance as a share of the mean signal variance
(cortex about 0.34, deep structures about 0.89), haemodynamic stretch = exp(−0.27) = 0.77 (a response about a quarter
faster than the canonical one). The callosal completion h lies between 9.7 and 12.0 (its upper limit is 12),
and the shared drive kappa is close to zero (at its lower limit of e^-6 in one fold). The three starting points reached losses of
0.0306, 0.0307, 0.0302; the folds agree on the loss (0.0293 to 0.0304) but the fit to all controls lands at a
different G and w0, so these two are not well identified.

Fit quality against the controls' matrices (figure: `figures/mechanistic_cobre_dmf.png`): correlation between model
and data over region pairs 0.49 at lag 0 and 0.39 at lag 1; mean autocorrelation at lag 1 0.492 (data
0.489) and at lag 2 0.117 (data 0.130); correlation across regions of the lag-1 autocorrelation
0.43. The model's between-region correlations span a much narrower range than the data's. The slowest mode of
the linearised model decays in 0.54 to 0.69 s (folds) and 0.41 s (all controls), far below the 2 s limit.

### 1.4 Where the gain of all regions over own history comes from, in the model (simulation only)

| Fitted model (all controls) | R2 own history | R2 all regions | Gain |
|---|---|---|---|
| With its measurement noise | .268 | .316 | +.0485 |
| Measurement noise removed | .600 | .600 | +.0002 |
| Data, controls (AR(2), VAR(2) with 25,992 estimated coefficients) | .275 | .302 | .027 |

Without measurement noise the lag-1 covariance between regions is `rho C(0)` to within 1.3% (norm of the
difference relative to the norm of C(1)) and symmetric to within 0.4%. Every region then has the same temporal
profile, so another region can tell nothing about the future of a region that its own past does not. The reason is
the time scale: the model's network relaxes in about half a second, and the haemodynamic response lasts several
seconds. In this model the gain is therefore entirely the averaging out of independent noise. The data's gain of
.029 is smaller than the model's. Keep this in mind for every statement about "coupling" from VAR(2): signals that
share slow components and carry independent measurement noise give the same gain, because other regions denoise the
region's own slow signal.

### 1.5 Patients versus controls (simulation compared with real data)

Each factor is fitted to the first two columns only. The base model gives AR .268 and VAR .316 in controls (data
.275 and .302). Figure: `figures/mechanistic_cobre_patient.png`.

| One-parameter change | Fitted factor | ΔR2 AR(2) | ΔR2 VAR(2) | Δ gain | Fit error | Connectivity pattern r [95% CI] | Permutation p | Mean connectivity change (z) | Thalamus-somatomotor (z) |
|---|---|---|---|---|---|---|---|---|---|
| **Observed (real data)** | – | −.0696 | −.0662 | +.0033 | – | – | – | −.0575 | +.0872 |
| Global coupling G | ×0.90 | −.0482 | −.0789 | −.0307 | 0.0249 | +0.05 [−0.16, +0.24] | 0.43 | −.1879 | −.2006 |
| Recurrent excitation, all regions | ×0.76 | −.0573 | −.0801 | −.0228 | 0.0185 | +0.07 [−0.15, +0.26] | 0.40 | −.1627 | −.1762 |
| Recurrent excitation, association areas | ×0.41 | −.0553 | −.0770 | −.0217 | 0.0179 | +0.10 [−0.10, +0.27] | 0.34 | −.1531 | −.1541 |
| Inhibition onto excitatory pool (J) | ×1.09 | −.0466 | −.0768 | −.0303 | 0.0253 | +0.05 [−0.16, +0.25] | 0.43 | −.1850 | −.1990 |
| Excitatory drive to inhibitory pool | ×1.11 | −.0527 | −.0730 | −.0203 | 0.0182 | +0.03 [−0.19, +0.24] | 0.47 | −.1490 | −.1609 |
| Local noise amplitude | ×0.71 | −.0791 | −.0501 | +.0290 | 0.0187 | −0.43 [−0.58, −0.16] | 0.90 | +.0237 | +.0172 |
| Shared drive kappa | ×0.10 (edge of scan) | −.0354 | −.0489 | −.0134 | 0.0383 | +0.21 [−0.01, +0.40] | 0.22 | −.1218 | −.1280 |
| Measurement noise eta | ×1.55 | −.0702 | −.0586 | +.0116 | 0.0076 | −0.41 [−0.56, −0.13] | 0.89 | −.0404 | −.0460 |
| Measurement noise added to the controls' data (no brain model) | ×1.13 | −.0707 | −.0694 | +.0013 | 0.0034 | +0.33 [+0.06, +0.49] | 0.14 | −.0421 | −.0246 |

- Observed thalamus-somatomotor difference: +.087 (bootstrap interval −.007 to +.181), +.099 after adjusting for
  age, sex, motion and number of frames. Thalamo-sensorimotor connectivity that is higher in patients is a known
  finding (Woodward et al. 2012, https://doi.org/10.1176/appi.ajp.2012.12010056; Anticevic et al. 2014,
  https://doi.org/10.1093/cercor/bht165).
- Measurement noise (for example from head motion, which also changes connectivity: Power et al. 2012,
  https://doi.org/10.1016/j.neuroimage.2011.10.018) is the null explanation. Nothing beats it. With no brain model it
  matches both forecastability numbers and the unchanged gain and predicts a mean connectivity drop of −.042 (observed
  −.058). Its pattern correlation of +.33 has a bootstrap interval above zero but a permutation p of .14, and it falls
  to +.10 with cortex only (section 1.6). It gets the thalamus-somatomotor sign wrong. The noise account is therefore
  not confirmed by the connectivity test; it is only the candidate that fits the forecastability best.
- Inside the mean field model the same noise increase is anti-correlated with the observed pattern (−.41; −.57 with
  cortex only). Added noise lowers each connection in proportion to its size in the model, and the model's
  connectivity pattern is only moderately like the data's (section 1.3). With 114 regions the factor also multiplies
  a fitted noise that is largest in the deep structures, where the data show increases. I did not separate these two
  reasons.
- G, recurrent excitation (all regions or association areas), inhibition and the excitatory drive to the inhibitory
  pool all lower the shared signal. They lower the VAR R2 more than the AR R2 (gain −.02 to −.03, observed +.003) and
  predict a mean connectivity drop two to three times the observed one.
- The shared drive kappa is close to zero in the fitted model, so scaling it cannot reach the target; the best value
  is at the edge of the scan.
- Less local noise (×0.71) lowers AR enough but leaves too much gain (+.029) and predicts connectivity changes with
  the wrong pattern (−.43).

### 1.6 Cortex only (100 parcels): the form the second cohort has

`results/mechanistic_cobre_cortex.json`, same code with `co['regions'] = np.arange(100)`; the mean field model still
simulates 114 regions and the cortical sub-block of its covariances is used (7 fitted parameters: eta_deep has no
effect). The thalamus-somatomotor test does not exist here. The conclusions of 1.1 hold: b3 is now reliably below
VAR(2), the mean field forecast is below AR(2) and below its own permuted-connectome null, and measurement noise
fits the forecastability difference best. In the fit to all controls w0 lies at its lower limit of 0.2, so the two
recurrent-excitation rows of the last table are not comparable with the 114-region ones.

| Model | Free parameters | R2 | R2 controls | R2 patients | Minus AR(2) [95% CI] | Wins vs AR(2) | Minus VAR(2) [95% CI] | Wins vs VAR(2) |
|---|---|---|---|---|---|---|---|---|
| AR(2) | 200 | .256 | .287 | .215 | – | – | −.0295 [−.0350, −.0241] | 13/97 |
| VAR(2), ridge .05 | 20,000 | .285 | .315 | .246 | +.0295 [+.0241, +.0350] | 84/97 | – | – |
| Own history + global signal | 400 | .260 | .292 | .218 | +.0044 [+.0029, +.0058] | 71/97 | −.0251 [−.0300, −.0202] | 14/97 |
| b1 global gain, raw connectome | 202 | .258 | .290 | .217 | +.0026 [+.0011, +.0040] | 62/97 | −.0269 [−.0319, −.0218] | 15/97 |
| b2 regional gain, raw connectome | 400 | .260 | .292 | .219 | +.0047 [+.0032, +.0061] | 72/97 | −.0248 [−.0297, −.0199] | 18/97 |
| b1 global gain, norm connectome | 202 | .259 | .290 | .218 | +.0031 [+.0014, +.0046] | 63/97 | −.0264 [−.0315, −.0214] | 16/97 |
| b2 regional gain, norm connectome | 400 | .261 | .292 | .219 | +.0050 [+.0034, +.0065] | 73/97 | −.0244 [−.0294, −.0195] | 18/97 |
| b3 connectome edges only | 4,628 | .281 | .311 | .242 | +.0257 [+.0218, +.0297] | 90/97 | −.0038 [−.0063, −.0013] | 35/97 |
| b1 global gain, distance-rank surrogate of raw | 202 | .257 | .289 | .216 | +.0017 [+.0005, +.0027] | 62/97 | −.0278 [−.0330, −.0227] | 15/97 |
| b2 regional gain, distance-rank surrogate of raw | 400 | .260 | .292 | .218 | +.0041 [+.0029, +.0053] | 73/97 | −.0254 [−.0305, −.0204] | 15/97 |
| b1 global gain, distance-rank surrogate of norm | 202 | .257 | .289 | .216 | +.0016 [+.0005, +.0027] | 62/97 | −.0278 [−.0330, −.0227] | 15/97 |
| b2 regional gain, distance-rank surrogate of norm | 400 | .260 | .292 | .218 | +.0043 [+.0030, +.0054] | 73/97 | −.0252 [−.0303, −.0203] | 16/97 |
| b3 null mask: labels permuted (mean of 100) | 4,628 | .276 | .305 | .237 | +.0200 [+.0164, +.0239] | 87/97 | −.0094 [−.0119, −.0069] | 23/97 |
| b3 null mask: random, same edges per region (mean of 100) | 4,628 | .276 | .305 | .237 | +.0203 [+.0166, +.0241] | 87/97 | −.0092 [−.0116, −.0067] | 21/97 |
| b3 null mask: distance-matched (mean of 100) | 4,628 | .279 | .309 | .240 | +.0238 [+.0201, +.0277] | 89/97 | −.0056 [−.0080, −.0032] | 31/97 |
| Dynamic mean field model | 7 | .211 | .247 | .163 | −.0450 [−.0557, −.0353] | 16/97 | −.0745 [−.0857, −.0639] | 5/97 |
| Dynamic mean field model, own history only | 7 | .249 | .278 | .211 | −.0067 [−.0079, −.0054] | 15/97 | −.0361 [−.0417, −.0306] | 10/97 |
| Dynamic mean field model, connectome labels permuted (mean of 9) | 7 | .217 | .250 | .174 | −.0389 [−.0491, −.0294] | 19/97 | −.0683 [−.0784, −.0589] | 6/97 |

Nulls:

| Model | Null | Number of nulls | Real R2 | Null R2: mean [2.5%, 97.5%] | Largest null | p (one-sided) | Real minus null per person [95% CI] | People where real is higher |
|---|---|---|---|---|---|---|---|---|
| b1 global gain, raw connectome | permuted labels | 200 | 0.2582 | 0.2572 [0.2570, 0.2575] | 0.2577 | 0.005 | +.0010 [+.0006, +.0014] | 63/97 |
| b1 global gain, raw connectome | distance-rank surrogate | 1 | – | 0.2573 | – | – | +.0009 [+.0005, +.0015] | 65/97 |
| b2 regional gain, raw connectome | permuted labels | 200 | 0.2603 | 0.2597 [0.2594, 0.2600] | 0.2603 | 0.005 | +.0006 [+.0001, +.0012] | 55/97 |
| b2 regional gain, raw connectome | distance-rank surrogate | 1 | – | 0.2597 | – | – | +.0006 [+.0001, +.0011] | 58/97 |
| b1 global gain, norm connectome | permuted labels | 200 | 0.2587 | 0.2572 [0.2570, 0.2575] | 0.2577 | 0.005 | +.0015 [+.0009, +.0020] | 70/97 |
| b1 global gain, norm connectome | distance-rank surrogate | 1 | – | 0.2573 | – | – | +.0014 [+.0008, +.0020] | 69/97 |
| b2 regional gain, norm connectome | permuted labels | 200 | 0.2607 | 0.2595 [0.2592, 0.2600] | 0.2604 | 0.005 | +.0011 [+.0004, +.0018] | 55/97 |
| b2 regional gain, norm connectome | distance-rank surrogate | 1 | – | 0.2599 | – | – | +.0008 [+.0002, +.0014] | 58/97 |
| b3 connectome edges only | permuted labels | 100 | 0.2813 | 0.2757 [0.2745, 0.2767] | 0.2778 | 0.010 | +.0056 [+.0046, +.0066] | 82/97 |
| b3 connectome edges only | random same degree | 100 | 0.2813 | 0.2759 [0.2748, 0.2772] | 0.2776 | 0.010 | +.0054 [+.0044, +.0063] | 81/97 |
| b3 connectome edges only | distance matched | 100 | 0.2813 | 0.2795 [0.2786, 0.2804] | 0.2804 | 0.010 | +.0018 [+.0011, +.0026] | 72/97 |
| Dynamic mean field model | permuted labels | 9 | 0.2106 | 0.2168 [0.2149, 0.2192] | 0.2193 | 1.000 | −.0062 [−.0102, −.0025] | 45/97 |

Mean field parameters:

| Parameter | Mean over 5 folds | Range over folds | Fit to all controls (used in 1.5) |
|---|---|---|---|
| G | 1.913 | 1.846 to 1.969 | 2.224 |
| w0 | 0.496 | 0.417 to 0.566 | 0.205 |
| w1 | -0.325 | -0.388 to -0.258 | -0.446 |
| log_kappa | -5.583 | -5.950 to -5.061 | -5.553 |
| log_eta_cortex | -1.015 | -1.035 to -0.998 | -1.133 |
| log_hrf_stretch | -0.250 | -0.263 to -0.232 | -0.233 |
| callosal_h | 11.928 | 11.676 to 12.000 | 11.988 |

Gain in the fitted model: own history .282, all regions .335; with measurement noise removed .604 and .605; lag-1 covariance not separable by 1.5%.

Patients versus controls:

| One-parameter change | Fitted factor | ΔR2 AR(2) | ΔR2 VAR(2) | Δ gain | Fit error | Connectivity pattern r [95% CI] | Permutation p | Mean connectivity change (z) | Thalamus-somatomotor (z) |
|---|---|---|---|---|---|---|---|---|---|
| **Observed (real data)** | – | −.0714 | −.0685 | +.0029 | – | – | – | −.0826 | – |
| Global coupling G | ×0.94 | −.0486 | −.0801 | −.0315 | 0.0256 | −0.15 [−0.44, +0.15] | 0.70 | −.2073 | – |
| Recurrent excitation, all regions | ×1.19 | −.0007 | −.0014 | −.0007 | 0.0974 | −0.40 [−0.65, +0.13] | 0.80 | −.0036 | – |
| Recurrent excitation, association areas | ×6.15 | −.0552 | −.0817 | −.0265 | 0.0209 | −0.56 [−0.76, −0.04] | 0.88 | −.1848 | – |
| Inhibition onto excitatory pool (J) | ×1.07 | −.0430 | −.0745 | −.0315 | 0.0291 | −0.07 [−0.41, +0.23] | 0.60 | −.2032 | – |
| Excitatory drive to inhibitory pool | ×1.11 | −.0551 | −.0788 | −.0237 | 0.0193 | −0.11 [−0.43, +0.20] | 0.65 | −.1789 | – |
| Local noise amplitude | ×0.76 | −.0780 | −.0578 | +.0202 | 0.0126 | −0.52 [−0.64, −0.19] | 0.97 | −.0090 | – |
| Shared drive kappa | ×0.10 (edge of scan) | −.0176 | −.0227 | −.0052 | 0.0707 | −0.12 [−0.33, +0.15] | 0.69 | −.0602 | – |
| Measurement noise eta | ×1.55 | −.0730 | −.0599 | +.0131 | 0.0087 | −0.57 [−0.68, −0.24] | 0.98 | −.0377 | – |
| Measurement noise added to the controls' data (no brain model) | ×1.13 | −.0736 | −.0701 | +.0035 | 0.0027 | +0.10 [−0.27, +0.36] | 0.38 | −.0455 | – |

### 1.7 Plan for the second cohort, written before it is opened

`mechanistic.run(core.load_ucla(), "mechanistic_ucla")` with no change to the code or settings. Nothing under
`data/ucla*` was loaded or read for this work. The claims in 1.1 stand or fall by the criteria written there.

## 2. What is real data and what is simulation

| Part | Kind |
|---|---|
| AR(2), VAR(2), b1, b2, b3 and all their nulls | Real data. Fitted on training people, scored on held-out people. |
| Mean field forecast | The coefficients come from a simulation model (linearised, solved analytically, no random numbers). Its 8 parameters are fitted to real training people's correlations. The score is on real held-out people. |
| "Gain in the model" (section 1.4) | Simulation only. |
| Patient versus control, columns ΔR2 | Simulation (population values of the fitted model), compared with two real numbers. |
| Patient versus control, connectivity columns | Simulation prediction compared with the real patient minus control difference. |

## 3. Data and scoring (real data)

COBRE resting fMRI, preprocessed release of Bellec (https://doi.org/10.6084/m9.figshare.4197885): 42 patients,
55 controls, TR 2 s, 100 Schaefer parcels (https://doi.org/10.1093/cercor/bhx179) and 14 deep structures, z-scored
per region, high-motion frames removed. `core.cohort_windows(co, h=1, p=2)` gives 10,286 windows
`[x(t), x(t-1)] -> x(t+1)` that never cross a removed frame. `core.folds` splits PEOPLE into 5 folds stratified by
diagnosis (seed 0). Every model is fitted on 4 folds and scored on the fifth with
`core.r2 = 1 - sum (x - forecast)^2 / sum x^2` per person. Differences between models are paired per person;
intervals are `core.boot_mean` (10,000 bootstrap samples of people).

The nulls are scored from each person's second moments (`fast_cv`), which gives the same R2 as
`core.cross_validate` to 1e-8 (tested).

## 4. Models

### 4.1 Linear models (real data)

    AR(2)   x_i(t+1) = a_i1 x_i(t) + a_i2 x_i(t-1)                                   core.AR
    VAR(2)  x_i(t+1) = sum_j B_ij1 x_j(t) + B_ij2 x_j(t-1), ridge .05                core.VAR
    b1      x_i(t+1) = a_i1 x_i(t) + a_i2 x_i(t-1) + g_1 u_i(t) + g_2 u_i(t-1),      u_i(t) = sum_j W_ij x_j(t)
    b2      the same with g_i1, g_i2 for every region
    b3      x_i(t+1) = sum over j in {i} and {j: W_ij > 0} of B_ij1 x_j(t) + B_ij2 x_j(t-1), ridge .05   core.Subset

b1 and b2 are ordinary least squares without a penalty (for b1 the own-history coefficients are eliminated region by
region and the two gains solve the pooled 2 x 2 system; tested against brute-force least squares). W is the HCP
group structural connectome of `core.atlas()['sc']` ("raw") or `wholebrain.sc_norm(4.0)` ("norm": callosal
completion, then division by the square root of both regions' strengths), diagonal zero. In b3 the mask is every
existing edge of the raw connectome: edge density 0.261 (3,362 directed entries, 12 to 73 per region).

Nulls:

- **Labels permuted**: `W'[i, j] = W[p(i), p(j)]` for a random permutation p of the regions. Keeps every weight and
  the whole graph; breaks which region is which. 200 permutations for b1 and b2, 100 for b3.
- **Distance-rank surrogate** (b1, b2): every region keeps its own set of weights but gives the largest to its
  nearest region (centroid distance), the second largest to the second nearest, and so on. One deterministic matrix.
  It asks whether the connectome says more than "near regions are alike".
- **Random mask, same edges per region** (b3): each region keeps its number of inputs; which regions they are is
  random. 100 masks.
- **Distance-matched mask** (b3): for each region the other regions are sorted by distance and cut into 8 classes;
  the null has the same number of edges in each class as the real mask, chosen at random. 100 masks. Tested: the mean
  edge length of this null is within 15% of the gap between the real and the random mask.

One-sided p = (1 + number of nulls with mean R2 at least the real one) / (1 + number of nulls).

### 4.2 Dynamic mean field model (simulation model, `wholebrain.py`)

Equations, unchanged from the earlier project (Deco et al. 2013, https://doi.org/10.1523/JNEUROSCI.1091-13.2013;
Deco et al. 2014, https://doi.org/10.1523/JNEUROSCI.5068-13.2014; reduction of Wong and Wang 2006,
https://doi.org/10.1523/JNEUROSCI.3733-05.2006). Every one of 114 regions has an excitatory and an inhibitory pool:

    I_E,i = W_E I_0 + w_i J_N S_E,i + G J_N sum_j C_ij S_E,j - J_i S_I,i
    I_I,i = W_I I_0 + lam_i J_N S_E,i - S_I,i
    dS_E,i/dt = -S_E,i / tau_E + (1 - S_E,i) gamma r_E(I_E,i) + sigma nu_i(t) + sigma sqrt(kappa) xi(t)
    dS_I,i/dt = -S_I,i / tau_I + r_I(I_I,i) + sigma nu'_i(t)
    r(I) = (a I - b) / (1 - exp(-d (a I - b)))
    w_i = w0 + w1 * hierarchy_i

C = `sc_norm(h)`. hierarchy_i is the rank (0 to 1) of region i on the first component of HCP functional connectivity
(sensory to association; compare Margulies et al. 2016, https://doi.org/10.1073/pnas.1608282113, and the
hierarchy-dependent excitation of Demirtaş et al. 2019, https://doi.org/10.1016/j.neuron.2019.01.017); deep structures
get 0.5. J_i is solved once so that every excitatory pool fires near 3 Hz (feedback inhibition control, Deco et al.
2014). xi(t) is one white noise shared by all excitatory pools (the "shared drive" kappa of the earlier project).

From the model to a forecast (all of this is new in `wholebrain.py` and `mechanistic.py`; no step uses the forecast
target):

1. Linearise at the fixed point: `d dx/dt = A dx + noise`, A the 228 x 228 Jacobian, noise covariance
   `Q = sigma^2 (I + kappa e e')`, e = 1 on excitatory pools.
2. Cross-spectrum `S(w) = H(w) Q H(w)^*`, `H(w) = (i w I - A)^-1`, computed from the eigendecomposition of A.
3. Measured signal: S_E through a haemodynamic filter and the high-pass,
   `S_y(w) = |h(s w)|^2 |hp(w)|^2 S_EE(w)`.
   - h: the canonical double-gamma response of SPM, `h(t) = gamma(t; 6, 1 s) - gamma(t; 16, 1 s) / 6`
     (Friston et al. 1998, https://doi.org/10.1006/nimg.1997.0306; same form as Glover 1999,
     https://doi.org/10.1006/nimg.1998.0419), Fourier transform `(1 + i w)^-6 - (1 + i w)^-16 / 6` (checked
     numerically in the tests). s stretches its time axis (the one fitted time-scale parameter). The response is
     linear and the same in every region; the nonlinear balloon model of Deco et al. 2013 is not used.
   - hp: the 0.01 Hz high-pass of the preprocessing, as a gain `1 / (1 + (0.01 Hz / f)^8)`. The release removed slow
     drifts with a discrete cosine basis; the Butterworth-like shape and its order 4 are my approximation.
4. Lagged covariances `C(tau) = (1/pi) Re int_0^inf S_y(w) e^{i w tau} dw` at tau = 0, 2, 4 s (trapezoid rule on
   0 to 1 Hz, step 0.0005 Hz below 0.03 Hz and 0.004 Hz above; the method is tested against a Lyapunov solution).
5. White measurement noise: variance `eta_i * mean_j C_jj(0)` added to the diagonal at lag 0 (eta_cortex for the 100
   parcels, eta_deep for the 14 deep structures). Then everything is divided by the standard deviations, because the
   data are z-scored. For a cohort with fewer regions the matching sub-block is taken here.
6. Forecast: the Gaussian conditional mean
   `E[x(t+1) | x(t), x(t-1)] = [C(1) C(2)] [[C(0), C(1)], [C(1)', C(0)]]^-1 [x(t); x(t-1)]`
   (tested: returns the coefficients of a known VAR(2) from that VAR's own covariances). No ridge.

Fit, on training people only (4 folds): `empirical()` pools the training windows into the three matrices
`C_k[i, j] = mean x_i(t+k) x_j(t)`, k = 0, 1, 2. The loss is the sum of five mean squared errors between model and
data: the off-diagonal elements at lag 0, at lag 1 and at lag 2, and the diagonals (autocorrelations) at lag 1 and at
lag 2. Nelder-Mead, three starting points on fold 0 (900 evaluations each), the best one warm-starts the other folds
(500 evaluations). Limits: G >= 0.05, 0.2 <= w0 <= 2.5, |w1| <= 1.5, 0 <= h <= 12, 0.3 <= s <= 3.3, kappa and eta
between e^-6 and e^4, and the slowest mode of A must decay faster than 2 s (never active, see 1.3).

These three matrices are also what VAR(2) is computed from. So the mean field forecast is VAR(2) restricted to the
covariances that an 8-parameter mean field model can produce.

Null for the mean field model: the same model and fit with the connectome's labels permuted over all 114 model
regions before the inhibition is tuned (the hierarchy and the deep-structure noise keep their labels); 9
permutations, 350 evaluations per fold, warm-started from the real fit.

### 4.3 Patient versus control (simulation compared with real data)

1. Base model: the mean field model fitted as above to all 55 controls (not cross-validated: this part compares
   mechanisms, it is not a forecast).
2. One parameter is multiplied by a factor f (48 values from 0.1 to 10; the inhibition J_i is not re-tuned, as in the
   earlier project). The measurement noise keeps its absolute variance unless it is the parameter being changed.
3. Forecastability in the model: AR(2) and ridge VAR(2) are derived from the pooled process (38% of frames from the
   changed "patient" model, as in the data) and their expected R2 is computed separately in the control model and in
   the patient model (`forecastability`). These are population values without sampling noise.
4. f is fitted to two real numbers only: the patient minus control difference of held-out R2 for AR(2) and for
   VAR(2). "Fit error" is the root of the summed squared error on these two numbers.
5. Test on something f was not fitted to: the change in Fisher z connectivity, averaged over the 55 pairs of the 10
   network blocks (`core.BLOCKS`), against the real patient minus control difference of per-person connectivity
   (means, no covariates; the covariate-adjusted pattern is in the JSON). The interval on the pattern correlation
   resamples people within group (2,000 times); the permutation p shuffles diagnosis (2,000 times, one-sided).
6. The null explanation, with no brain model: white noise of variance e (as a share of total variance) is added to the
   controls' measured moments; e is fitted to the same two numbers.

## 5. Every parameter

Hand-set, from the literature (mean field model; Deco et al. 2014, https://doi.org/10.1523/JNEUROSCI.5068-13.2014,
values as in `wholebrain.P`):

| Parameter | Value |
|---|---|
| I_0, J_N | 0.382 nA, 0.15 nA |
| W_E, W_I | 1.0, 0.7 |
| a_E, b_E, d_E | 310 /nC, 125 Hz, 0.16 s |
| a_I, b_I, d_I | 615 /nC, 177 Hz, 0.087 s |
| tau_E, tau_I, gamma | 0.1 s, 0.01 s, 0.641 |
| lam_i (excitatory drive to the inhibitory pool) | 1 |
| Target input for the inhibition control | I_E = b_E / a_E - 0.026 nA (rate near 3 Hz) |
| sigma | 0.01 nA; it cancels in every result here because the data are z-scored |

Hand-set here (my choices, not tuned on the forecast):

| Parameter | Value | Reason |
|---|---|---|
| Haemodynamic response | double gamma, shapes 6 and 16, scale 1 s, ratio 1/6 | SPM canonical (Friston et al. 1998) |
| High-pass | 0.01 Hz, order 4 | cut-off from the preprocessing; the order is an approximation |
| TR, lags | 2 s, two lags | as in the reproduced baseline |
| Ridge of VAR(2) and b3 | .05 | `core` |
| Callosal completion h for b1 to b3 "norm" | 4.0 | default of the earlier code, not tuned |
| Loss | five equally weighted mean squared errors | not tuned |
| Slowest allowed mode | 2 s | keeps the fit away from the instability; never active |
| Distance classes of the matched mask | 8 | not tuned |
| Seeds | folds 0, nulls 0, bootstrap of connectivity 1, mean field nulls 2, `core.boot_mean` 2027 | |

Fitted on training people (per fold) to their lagged correlation matrices; values in section 1.3:
G, w0, w1, kappa, eta_cortex, eta_deep, haemodynamic stretch s, callosal completion h.

Fitted to the patient minus control forecastability (two numbers): one factor per mechanism (section 1.5).

Fitted to the forecast target (real data, training people): the coefficients of AR(2) (228), VAR(2) (25,992),
b1 (230), b2 (456), b3 (6,952).

## 6. What is missing or weak

- The haemodynamic step is a linear filter that is the same in every region; the balloon model and regional
  differences in the response are not included.
- The mean field model reproduces the controls' connectivity only moderately (section 1.3). Every statement about
  "the mean field forecast" is about this fit, not about mean field models in general. A model with regional
  parameters fitted per region would do better and would no longer be a few-parameter model.
- The 8 parameters are not well identified: folds agree on the loss but not on G and w0.
- The patient versus control part uses all controls for the base model and population values for the model's R2.
  It has no covariates (age, sex, motion). It was not cross-validated.
- The permutation null of the mean field model has only 9 permutations, so its smallest possible p is 0.10.
- Nothing here was run on the second cohort.
