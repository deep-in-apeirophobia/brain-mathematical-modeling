# ADHD-networks

One model, one target: a simulator of interacting brain networks that takes the regions a task drives, and when,
and outputs the fMRI activation pattern across 128 regions. It is tested on real activation maps it has not seen
(UCLA CNP, OpenNeuro ds000030) and then asked which parameter change reproduces the ADHD-versus-control maps.

Open the [interactive report](report/index.html), the [English PDF](atrin-hojjat-adhd-networks-en.pdf) or the [Persian PDF](atrin-hojjat-adhd-networks.pdf). The scoring plan, written before scoring, is
`PREREGISTRATION.md`; read its change log, because an adversarial review after the first run changed how the
results are read.

## What was found

- Held-out tasks and held-out people, ten driven regions as input: the simulator's maps correlate about 0.38 with
  the measured maps. That is about the same as the average of the other tasks' maps (0.40), which knows nothing
  about the new task, clearly better than seed-only activity flow and distance spread, and slightly better on
  average than spreading the seeds along the wiring without dynamics. Two halves of the sample agree at 0.92.
  With twenty driven regions instead of ten the simulator falls to 0.25, level with structural spread.
- The simulator predicts the default network below baseline in all five tasks, as measured, with or without the
  deep structures. Without the targeted suppression it does not, and neither does any other seed-based method.
- ADHD: no reliable group difference in any of the five tasks, so no parameter change is supported. Lower gain or
  lower coupling mimic a "weaker copy of the control map" pattern. It rests on the stop-signal task alone, so it
  is a hint to test elsewhere, not a finding.

Exact numbers are in `results/prediction.json` and `results/adhd.json`; the report reads them from there.

## Predict a map from named regions

In section 4 of the report, choose a preset or clear the map and click parcels. This live view uses the fixed point.
Section 3.4 includes both fixed-point and timed predictions. For a custom event schedule, run this example from
this folder using `uv run --no-project --with numpy --with scipy python`. It uses the control fit from all five
tasks for exploration. The three timed pulses are illustrative. Onsets, durations and TR are in seconds.

```python
import json
from pathlib import Path
import numpy as np
import hemo, model, network

fit = json.loads(Path("report/data.json").read_text())["model"]["params"]
names = network.regions()["names"]
drive = np.zeros(len(names))
drive[names.index("7Networks_LH_Vis_1")] = 1.0
drive[names.index("Lthal")] = 0.5
beta = hemo.simulate_task_map(model.Network(model.Params(**fit)), drive,
                              [10, 30, 50], [2, 2, 2], n_scans=40, tr=2)
print(dict(zip(names, beta.tolist())))
```

The 128 coefficients are simulated percent signal change per unit regressor. The primary benchmark fits
the fixed point, then checks the timed prediction separately. Inputs are scaled positive t-values in the
training group. The primary score excludes the ten inputs and the fourteen cerebellar parcels.

## Equations

Every region i has an excitatory pool E and an inhibitory pool I (Wilson & Cowan 1972), both in (0, 1):

    tauE dE_i/dt = -E_i + S( g_i [ wEE E_i - wEI I_i + exc_i - inh_i + A u_i(t) + bE_i ] )
    tauI dI_i/dt = -I_i + S( g_i [ wIE E_i - wII I_i + lam_i exc_i + kappa (D E)_i + bI_i ] )
    exc = G (C_ctx E) + w_sub (C_thal + w_cs C_cs + C_other) E + w_cb (C_cb E)
    inh = w_sub (C_inh E)            striatum onto pallidum, pallidum onto thalamus
    S(x) = 1 / (1 + exp(-x))

BOLD per region from z = E - E_rest with the balloon model (Friston et al. 2003, Table 1), sampled every 2 s, then
the standard regression (task boxcar convolved with the canonical double-gamma response, constant, cosine drifts).
Details and sources are in the module docstrings (`model.py`, `network.py`, `hemo.py`).

## What is measured, hand-set, fitted

| Item | Status |
| --- | --- |
| 114 x 114 structural weights (HCP group tractography, ENIGMA Toolbox) | measured |
| Direction and sign of projections (striatum and pallidum inhibitory, no striatum-to-cortex) | hand-set rule from anatomy |
| Mirror-region links (4 x median weight) | hand-set |
| Cerebellar loop: topography from Buckner 2011, weights and positive sign assumed | hand-set, not measured |
| Local circuit (wEE 3, wEI 3, wIE 3, wII 0.5), rest levels, time constants | hand-set |
| Balloon-model constants | hand-set (Friston 2003; they assume 1.5 T, the data are 3 T) |
| G, lam, kappa, A, w_sub, w_cb | fitted on training tasks, training participants |
| g, g_str, w_cs, lam_thal | neutral in controls; varied one at a time for ADHD |

## What is real data and what is simulation

Real: the group t-maps of control and ADHD participants (regional averages of the published first-level maps of
Gorgolewski et al. 2017), the behaviour counts, the HCP connectome and resting connectivity.
Simulation: every "predicted" map, the time series figure, the in-page simulator, the parameter-change maps.
Synthetic (tests only): `tests/synthetic.py` makes fake participants from the simulator itself.

## Files

| File | Purpose |
| --- | --- |
| `network.py` | 128 regions, signed and directed coupling blocks |
| `model.py` | population dynamics, fixed points, time integration, ablations |
| `hemo.py` | balloon model, canonical response, design matrix, regression, full pipeline for one task |
| `baselines.py` | average of other tasks, structural spread, distance, activity flow (seed-only and whole map) |
| `nulls.py` | Moran spectral randomisation for spatially autocorrelated maps |
| `cnp.py` | access to the regional maps, t-maps, Welch t, participant split, event timing |
| `predict.py` | the held-out test; writes `results/prediction.json`, `results/prediction_maps.npz` |
| `adhd.py` | data quality, reliability of group differences, parameter changes; writes `results/adhd.json` |
| `export_report_data.py`, `build_report.py` | full-pipeline runs, `report/data.json`, `report/index.html` |
| `report/brainviews/` | brain-map renderer for the report (rasterised fsaverage5 views) |
| `tests/test_all.py` | known-answer tests; no real data needed |
| `data/` | connectome, surface, atlas, contrast list, event timing, group maps; `data/README.md` has sources and licences |
| `data/pipeline/` | download and parcellation of the CNP maps |
| `data/private/` | participant-level arrays; ignored by git, never published |
| `research/` | three literature notes with verified primary sources |
| `results/prediction_first_run.json`, `results/adhd_first_run.json` | first run, before the reviewer's fixes |

## Run

    uv run --no-project --with numpy --with scipy python tests/test_all.py
    uv run --no-project --with numpy --with scipy python run_all.py          # about 20 minutes on four cores
    uv run --no-project --with numpy --with scipy python run_all.py --quick  # smoke test, different numbers

`predict.py` and `adhd.py` need `data/private/cnp_betas.npz`, which `data/pipeline/` rebuilds from the public
dataset (about 700 MB of downloads). Follow [all data steps](data/README.md#rebuild), including step 07
for the balloon task timing and behavioural checks. The group report and PDFs can be viewed without downloading
participant data. Rebuild the standalone HTML from the included group results with `python3 build_report.py`.

The quick run writes its own results and page under `results/quick/`. Its shorter searches and smaller samples
are for testing only. The narrative describes the full run. Searches use fixed seeds, but package versions and the
upstream Buckner atlas revision are unpinned. Timings and numerical results can change between environments.

## Limits to keep in mind

The test target is the dataset's published first-level maps, not time series: the local link was too slow for the
scans and the cloud token was rejected. Driven regions are taken from data (training half), not named from the
task design. Five tasks, 100 cortical parcels, one dataset. The intervals in the report reflect test-participant
sampling only. The licence file of the cerebellar atlas repository is missing; do not redistribute `data/atlas.npz`
until that is cleared. No clinical advice.

## LaTeX reports

The two PDFs are built with `latexmk atrin-hojjat-adhd-networks-en.tex` (English) and
`latexmk atrin-hojjat-adhd-networks.tex` (Persian). The Persian report uses XeLaTeX with xepersian and the
Vazirmatn font in `fonts/`; `.latexmkrc` selects XeLaTeX and runs biber.
The sections are in `sections-en/` and `sections-fa/`.
Every number in the text is a macro from `macros.tex`, written by `python3 make_macros.py` from
`results/prediction.json`, `results/adhd.json`, `report/data.json` and `results/prediction_first_run.json`.
The figures in `figures/` are written by `python3 make_figures.py` (optional figure names as arguments).

    uv run --no-project --with numpy --with matplotlib --with pillow python make_figures.py
    python3 make_macros.py
    python3 tools/fetchbib.py
    python3 tools/linebreak.py sections-fa/<file>.tex

`references.bib` is built from `tools/dois.txt` by `python3 tools/fetchbib.py`, which needs internet access.
It keeps entries already in the file, so it only fetches missing keys unless `--all` is given.
`tools/linebreak.py` puts a line break at every switch between Persian and Latin text, so each source line
has one writing direction. It edits the file in place.

After changing results, rerun `make_macros.py` and `make_figures.py`, then `latexmk` for both reports.
