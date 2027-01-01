# Empirical benchmark: amygdala recovery after a negative stimulus

Group-mean amygdala BOLD time courses after negative words, digitized from two
primary studies by Siegle and colleagues. Only published group means are used.
No participant-level records, PDFs or figure images are stored here.

## Files

| File | Content |
| --- | --- |
| `targets/negative_recovery_targets.json` | All series, design timing, summary targets and checks |
| `targets/negative_recovery_targets.csv` | The same series in long form, one row per scan |
| `design.json` | Trial timing, acquisition, baseline and preprocessing per study |
| `calibration.json` | Source URLs, PDF hashes, pixel calibration, hand-read vertices |
| `digitize_siegle.py` | Downloads the PDFs to `.cache/` (gitignored) and regenerates the targets |

Reproduce:

```
uv run --no-project --with pymupdf --with pillow --with numpy python -I digitize_siegle.py [--overlay]
```

`--overlay` writes `.cache/overlay_siegle2002.png` with the digitized vertices
marked on the figure.

## Sources

- **Calibration set.** Siegle, Thompson, Carter, Steinhauer, Thase (2007),
  Biol Psychiatry 61:198-209, doi:10.1016/j.biopsych.2006.05.048. Figure 1B:
  traced left and right amygdala, negative words, 19 unmedicated MDD and 21
  controls, 3 T, 8 scans of 1.5 s per 12 s trial.
- **Held-out delayed test.** Siegle, Steinhauer, Thase, Stenger, Carter (2002),
  Biol Psychiatry 51:693-707, doi:10.1016/S0006-3223(02)01314-8, read from the
  author's in-press manuscript. Figure 2: traced left and right amygdala,
  negative, positive and neutral words, 7 depressed and 10 controls, 1.5 T,
  8 scans of 4 s per 32 s trial pair. A different cohort, scanner and task, and
  the window reaches 25 s after the word.

Shu et al. (2025, NeuroImage 310:121176) was not used. It reports network
dynamics during blocks of induced rumination, with no response to a timed
stimulus, and one search found no public time series for it.

## Method

- **2002 figure (colour).** Each curve is isolated by colour. A straight line
  is fitted to the ink in the middle 60 % of every segment between scans and
  extrapolated to the scan positions. The two estimates at a vertex are
  averaged, and half their disagreement is the vertex error. The y scale comes
  from axis tick marks for the four valence panels and from tick labels for the
  two overall-mean panels.
- **2007 figure (greyscale).** Solid and dotted curves were read by eye at the
  8 scan positions on a 4x enlargement. The pixel coordinates are in
  `calibration.json`; the script checks that ink exists at each one.
- **`digitization_sd`** combines vertex error, a 1 px zero offset and a
  relative scale error (2 % for tick-based scales, 5 % for label-based ones).
  It describes reading error only.
- **Sampling uncertainty.** Neither figure has error bars. For 2007,
  `sem_window_mean` is derived from Table 2 (pooled SD = |D/d|: 0.087 % left,
  0.116 % right) and is a lower bound for a single scan. For 2002 nothing is
  published, so `noise_sd_heuristic` (rms second difference / sqrt 6) is given
  as a rough floor.

## Checks

| Check | Result |
| --- | --- |
| 2007 left, control minus depressed, 6-9 s | digitized -0.066 %, reported -0.06 % (SE 0.028) |
| 2007 right, control minus depressed, 4.5-10.5 s | digitized -0.099 %, reported -0.10 % (SE 0.037) |
| 2002 left, mean of three valence curves vs overall-mean panel | rms difference 0.003 % in both groups |
| 2002 right, same comparison | rms difference 0.056 % (depressed), 0.037 % (control) |

The right-side mismatch in 2002 is in the published figure: the ratio between
the panels changes from scan to scan, so no single axis rescaling removes it.
Use the left amygdala as the primary 2002 target.

## Suggested use

1. Fit on the 2007 series (0-12 s). Predict the 2002 negative-word series,
   above all scans 5-8 (16-32 s).
2. Amplitudes differ about five-fold between the studies (0.06 % against
   0.4 %), so allow one free gain per study and score shape: late minus early,
   peak scan, and negative minus positive or neutral in scans 6-8. These are in
   `summary_targets_2002`.
3. Left amygdala, negative words, 2002: depressed late mean 0.273 % against
   early 0.133 %, peak at scan 7. Control late 0.077 % against early 0.142 %,
   peak at scan 2.

## Caveats for the observation model

- **Baseline.** Both studies set scan 1 of each trial to zero. Trials follow
  each other without a gap or jitter, so scan 1 carries the tail of the
  previous trial. Simulate the trial train with mixed valences and subtract
  scan 1. The early dips below zero in 2007 probably come from this.
- **Smoothing.** The 2007 data were smoothed in time with a five-point
  middle-peaked filter (7.5 s span). The weights are not given;
  `[1,2,3,2,1]/9` is an assumption. Apply the filter to model output. No
  temporal smoothing is described for 2002.
- **Second task.** In 2002 scans 5-8 fall in a Sternberg memory trial, which
  drives its own response. Negative minus positive or neutral controls for it
  only in part. Event onsets in that half are inferred from listed durations.
- **Time axis.** `scan_start_s` and `scan_end_s` are relative to trial onset;
  the word appears at 1.0 s (2007) and 3.0 s (2002). The 2007 figure labels
  the same scans 0-10.5 s in panel A and 1.5-12 s in panel B.
- **Sample size.** The 2002 means rest on 7 and 10 people, and the curves move
  by about 0.1 % from scan to scan. The 2002 manuscript excludes
  only tricyclics and nefazodone, so other medication is possible; the 2007
  patients were unmedicated.
- **Mechanism.** A sustained BOLD response does not separate recurrent neural
  activity from slow haemodynamics.
- **Not extracted.** 2007 neutral-word curves (Figure 1A), the exploratory
  ROIs in 2002 Figure 3 and 2007 Figure 2, and the participant-level scatter
  in 2007 Figure 4, which was left out on purpose.
- **Source version.** The 2002 figure comes from the in-press manuscript, not
  the typeset article.
