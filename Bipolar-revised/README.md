# Bipolar-revised

A revision of bipolar Model B (`../bpd/`), tested on the public digiBP daily diaries. The original files are untouched. Everything here imports `../bpd/simulations/model_b.py` by path.

Open [`report.html`](report.html) for the results. It is one standalone page. The same results are in two PDFs, [English](atrin-hojjat-bipolar-revised-en.pdf) and [Persian](atrin-hojjat-bipolar-revised.pdf).

## What changed in the model

- **Two continuous outputs.** The fast circuit returns a depressive level D and a manic level M for any pair of slow drives. The original gave each day one label, so mixed days could not exist.
- **Weaker brakes.** The three inhibitory outputs of the subgenual cingulate are multiplied by 0.15. With both drives high, M rises from 0.03 to 0.85. The factor follows a design rule on simulated circuits. No patient data set it.
- **Swappable slow layer.** The autonomous 49.3-day cycle is one candidate among several: two noisy recovering drives, spells with and without duration memory, and the same drives read without the circuit.
- **An explicit measurement model.** Each diary score is an ordered, bounded reading of a circuit output. Every candidate is given the same personal score distribution, so candidates differ only in how they use history.

## What the diaries say

41 people, fitted on days 1–28, scored on days 29–42.

- The diaries are inconsistent with the fixed cycle at the three simulated link strengths. The cycle saves 0.02 nats of log loss over a no-memory forecast. Cohorts simulated from it at links 0.15, 0.4 and 0.65 save 0.18 to 0.83, and none of 288 came as close to zero.
- Noisy recovery forecasts best among the mechanisms (9.4% of scale range next day). A running average does as well (9.5%).
- The circuit cannot be told from direct drives in six weeks. The pre-specified contrast is compatible with both. A contrast added later points away from the circuit.
- New next-day crossings are hard to call: 19 caught, 28 false alarms and 8 missed for depression at the main setting. Most of the apparent skill is knowing who crosses often.
- Duration memory, sleep, steps and heart rate add nothing detectable. The workbook has no medication column.

Read the limits section of the report before quoting any of these. The most important one: personal cut points are estimated from 28 days, which penalises slow models. `calibration.py` measures that bias. It does not remove it.

## Layout

| File | Purpose |
|---|---|
| `circuit.py`, `CIRCUIT.md` | Revised fast circuit, brake calibration, checks against the original |
| `dynamics.py` | Slow processes: cycle, recovery, spells, and the map through the circuit |
| `observation.py` | Ordinal measurement model and the exact forward filter |
| `empirical.py`, `EMPIRICAL.md` | digiBP loading (pinned commit and checksum) and statistical baselines |
| `forecasts.py`, `controls.py` | Selection on days 15–28, held-out scores, simple probability controls |
| `alerts.py` | Next-day threshold crossings, at-risk days against all days |
| `sensitivity.py` | Missing days, pooling strength, selection resampling |
| `calibration.py` | Each model comparison in cohorts simulated from a known model |
| `longitudinal.py` | Twelve-year simulated courses, weekly spells, censoring, Kaplan-Meier |
| `tracking.py`, `TRACKING.md` | Scan tracking and onset alerts on unseen simulated courses of the original model |
| `EVIDENCE.md`, `results/benchmarks.json` | Published longitudinal benchmarks and how each was checked |
| `DESIGN.md` | Analysis plan written before the comparisons, and what changed afterwards |
| `report.py`, `report_template.html` | Build `report.html` from `results/*.json` |
| `texmacros.py` | Write `results/macros.tex`, every number the LaTeX reports quote |
| `figures.py`, `figures/sim/` | Draw the LaTeX report figures from `results/*.json` |
| `atrin-hojjat-bipolar-revised-en.tex`, `sections-en/` | The report in English |
| `atrin-hojjat-bipolar-revised.tex`, `sections-fa/` | The report in Persian |
| `references.bib` | Bibliography of both LaTeX reports |
| `fonts/` | Vazirmatn, for the Persian text |
| `.latexmkrc` | Selects XeLaTeX and runs biber |
| `SPEC.md` | Persian writing rules and fixed terms |
| `tests/` | 66 tests |

## Run

```sh
./reproduce            # every stage, then the tests
./reproduce diaries    # empirical, forecasts, sensitivity (about 2 minutes)
./run report.py        # rebuild report.html
./run -m pytest -p no:cacheprovider -q
```

`./run` wraps `uv run --no-project --python 3.12` with the versions in `requirements.txt`. The first diary run downloads the workbook from commit `85701c5` of `cochran4/digiBP` into `~/.cache/digibp/` and checks its SHA-256 on every load.

## LaTeX reports

`atrin-hojjat-bipolar-revised-en.tex` (English) and `atrin-hojjat-bipolar-revised.tex` (Persian, XeLaTeX + xepersian) have the same content. They share the figures, `references.bib` and `results/macros.tex`. Numbers from the analysis are `\Br…` macros, never typed by hand, so both stay in step with the results.

```sh
./run texmacros.py
./run figures.py
latexmk atrin-hojjat-bipolar-revised-en.tex   # English
latexmk atrin-hojjat-bipolar-revised.tex      # Persian
./reproduce latex                             # all of the above
```

The build needs `latexmk`, XeLaTeX, biber and the Libertinus fonts, which set the English version and the Latin text in the Persian one.

## Data handling

The workbook stays outside the repository and `.gitignore` excludes `*.xlsx`. Result files hold aggregates, cohort-level summaries and synthetic traces. No participant row is written anywhere. Nothing here is clinical advice.
