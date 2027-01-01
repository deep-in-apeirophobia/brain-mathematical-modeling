# Test design and parameter choices

This is exploratory development. The published figures and original results were visible when these choices were made. Holding scans out of the optimizer prevents direct fitting to those scans but does not make this a prospective validation.

## A. Original circuit

Reproduce the original 0.5 ms code, including its AMY threshold bisection and selected saved noisy ACC readouts. Locate the same endpoint at finer steps and with adaptive integration. Continue equilibria separately. Give the original circuit its own tests before changing the drift. An accessible AMY high state need not have high ACC. An ACC high state need not have high AMY. Even a stable joint equilibrium can be short-lived under additive noise.

Use paired random streams, with and without a pulse, for the original path and the tonic × recurrence factorial. Score disjoint 100 ms bins starting at offset, each high when its mean E exceeds .15. Entry means presence in at least one of the first ten bins. Dwell is the length of the first such spell capped at 8 s, conditional on entry. Count the first positive bin. Separately report time to the first quiet bin after any high bin, with both below or equal to .15. The final state is defined on a 1 s mean at 8–9 s after offset. Save four-region persistence separately. These thresholds neither identify basins nor label people. Initialize on the deterministic joint branch in a second experiment to isolate maintenance from access.

## B. Revised drift

For both ACC and AMY subtract g a from excitatory input. Let τ da/dt = [max(E_ACC,E_AMY) − .05]₊ − a. One shared activity trace, with τ = 5 s, g = 2, starting at zero. This is a phenomenological hypothesis about adaptation. The .05 dead zone is above quiet typical rates. Shared feedback can end an ACC-only spell after AMY falls. No anatomical substrate assigned. I chose g = 2 after looking at coarse noisily stimulated trajectories with g from 0 to 6, to put recovery inside the recording window. Keep g = 0 as the nested original and vary g and τ separately in sensitivity checks. Retain the original path endpoints as challenge conditions. They are hand-set network extremes.

## C. Observation and tests

* Use the mean bilateral difference in BOLD percent signal change between groups for negative words from Siegle et al. (2007) Fig. 1. Compare sham-subtracted AMY dynamics at λ = 1 and 0, with a 200 ms input at inherited intensity 1.5. This assumes comparable nuisance responses between groups. Check the signed group means too. A model of the difference alone cannot explain control deactivation.
* Apply the same causal normalized double gamma observation kernel to every model. Approximate the reported five-point smoothing with triangular weights. Use Fig. 1A scan offsets, with the first scan as baseline. Vary timing, kernel lag and smoothing. Fit one nonnegative readout scale on scans 1.5–6 s for each candidate and evaluate 7.5, 9 and 10.5 s by RMSE in percentage points. Include a short box, a box followed by exponential decay (decay selected on early scans), the original and the revised dynamics. Score a persistence forecast from the last training scan as well. Temporal smoothing can couple adjacent scans, so also score the last scan separately. A plotted line is not participant data. Quantify sensitivity to reading the lines and simulation variation separately.
* Hold the circuit fixed for repeated identical 0.5 s AMY pulses at onset separations 1, 3, 6 and 12 s. Four histories (neither, first, second, both) isolate the nonlinear interaction. A linear time-invariant system predicts zero interaction regardless of tuning or the linear hemodynamic kernel. Also test a clipped superposition to distinguish a ceiling from history dependence. Score the AMY mean over 2 s from the second onset and the delayed BOLD interaction. Test the original dlPFC input as a distraction proxy. Simulated interventions make predictions for a future experiment, not evidence for the circuit.
* Keep the reward manipulation independent of the adaptation gain. Vary VS drive and phasic gain separately. Do not equate feedback, choice, anhedonia, regional excitation and BOLD.
* No slow clinical layer inferred. U1's time-scale and threshold failures motivate only a bounded sensitivity experiment if feasible. No rescaling trials to episodes.

## D. Corrections after independent review (1 January 2027)

An independent reviewer read sections A to C and the first results. These points change what the results can support.

* The temporal holdout in `empirical.py` leaks. The assumed filter spans ±3 s, so every late scan shares raw scans with the fitted ones. The late score is an extrapolation within one smoothed curve. Scoring the last scan separately does not fix this.
* `empirical.py` simulated isolated trials and treated the plotted 0 to 10.5 s as time since the word. The real trials run back to back, and the word comes 1.0 s into the trial, so scan midpoints are −.25, 1.25, ... s after the word. `rescore.py` replaces it: one word train for every candidate, including the linear baselines, the corrected timing, signed group curves, a noise × gain sweep and the published sampling error as the yardstick.
* Under the trial train the order is brief response, exponential decay, revised circuit, original circuit. The data do not call for recurrence or adaptation. They disfavour the original circuit.
* The 2002 transfer test is a failure of the revised model and is reported as one. The `local` scores in `transfer.json` are not identifiable and are not used.
* Adaptation at g = 2 shortens noisy dwell. It does not remove the stable joint equilibrium at λ = 1. See `revised_branches/`.
* The .05 dead zone is above the noise-free resting rate but not above noisy quiet activity, so `a` idles near .004.
* Time-step convergence is incomplete near the noisy transition. Probabilities there are good to about one decimal.
* The slow-loop multipliers of .81 to .83 follow from the chosen α = .12. `extras.py` reports the critical α instead.
* The offset probe in `offset.py` confounds ramp length with onset and plateau. `extras.py` adds the time-reversed control.
* The paired-pulse step check in `paired.py` was not path-coupled. `extras.py` repeats it on shared increments.
* Reward independence in the factorial is a property of the wiring, and the factorial keeps the other eight depression changes on.
* `paired.py` calls its predictions prospective. They are untested forecasts from an exploratory model.
