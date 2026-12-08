# Perfectionism report: shared spec for every agent

Author: Atrin Hojjat (آترین حجت). Date: آبان 1405 / October 2026.
This report copies the structure of Atrin's ADHD report in `../adhd/` (read
`../adhd/atrin-hojjat-adhd-en.tex` for tone of structure, NOT for content). Do not edit anything
in `../adhd/`; another agent is working there.

Two versions, same content:
- `atrin-hojjat-perfectionism-en.tex` (English, master) reads `sections-en/*.tex`
- `atrin-hojjat-perfectionism.tex` (Persian, xepersian) reads `sections-fa/*.tex`
- Bibliography: one `.bib` file per agent in `bib/`, all loaded by both versions.
- Simulation numbers: `simulations/results/macros.tex` (`\Sim...` macros), never typed by hand.
- Simulation figures: `figures/sim/*.pdf`. Other figures: `figures/`.

## Tone

Superseded: see STYLE.md. Atrin rejected the casual first draft; the report must read like the
ADHD report (formal, compact, cited).

## Outline (section files)

| File | Section | Content |
|---|---|---|
| `01-intro.tex` | Introduction (مقدمه) | What perfectionism is (trait, not a diagnosis). Strivings vs concerns (two higher-order dimensions). Healthy high standards vs clinical perfectionism. Subsection "What it looks like" (signs/behaviours: checking, procrastination, never satisfied, all-or-nothing thinking, self-criticism, contingent self-worth). Subsection "How it is measured" (FMPS, HMPS, APS-R, CPQ; short). Where it shows up: transdiagnostic (depression, anxiety, OCD, eating disorders, burnout, suicide risk). |
| `02-history.tex` | History (تاریخچه) | A two-sentence summary, then exactly 5 milestones (e.g. Hollender 1965 / Hamachek 1978 normal vs neurotic; Frost 1990 + Hewitt & Flett 1991 multidimensional scales; Shafran, Cooper & Fairburn 2002 clinical perfectionism; Stoeber & Otto 2006 strivings vs concerns; Curran & Hill 2019 rise across generations), then a one-line takeaway. No big table. |
| `03-brain.tex` | Brain activity (فعالیت مغز) | Error monitoring (ACC, ERN), cortico-striato-thalamo-cortical loop (OFC, caudate, thalamus; link to OCD "not just right"), reward/dopamine and prediction errors, distributional RL (asymmetric learning rates in dopamine neurons code expectiles, Dabney et al. 2020) as the bridge to our model. A circuit figure `figures/brain_circuit.pdf`. Region names in English in both versions. Be honest that perfectionism neuroimaging is thin and mostly correlational. |
| `04-model.tex` | The model (مدل ریاضی) | The ratchet model below: equations, the expectile result, intuition, what each parameter means psychologically, how it maps to Shafran et al. 2002 and to strivings/concerns. A schematic figure `figures/sim/model_schematic.pdf`. |
| `05-sims.tex` | Testing the model against data (بررسی مدل روی دیتا) | Simulations 1–3 with figures and `\Sim` numbers; comparison with published effect sizes. |
| `06-conclusion.tex` | Bigger picture + conclusion (جمع‌بندی) | Written last by the lead agent. |

## The model: "the ratchet"

As simple as possible. One person does a series of tasks t = 1, 2, 3, ...

1. Performance on task t:  r_t = μ + σ ε_t,  ε_t ~ N(0, 1).  (μ = skill, σ = day-to-day noise)
2. Personal standard S_t. Task t "counts as a success" if r_t ≥ S_t.
3. Standard update (the ratchet), a delta rule with two learning rates:
   S_{t+1} = S_t + α_+ (r_t − S_t)  if r_t ≥ S_t   (did well → raise the bar)
   S_{t+1} = S_t + α_− (r_t − S_t)  if r_t <  S_t   (did badly → lower the bar, a bit)
   Perfectionism (strivings side) = asymmetry. Define τ = α_+ / (α_+ + α_−).
   τ = 0.5 symmetric; τ → 1 "raise after success, almost never lower after failure"
   (Shafran, Cooper & Fairburn 2002: after success standards are reappraised as too low).
4. Feeling after each task: o_t = +1 on success, −λ on failure. Mood M_{t+1} = M_t + η (o_t − M_t).
   λ = how much a failure hurts relative to how good a success feels (concerns side,
   self-criticism). λ = 1 neutral; λ > 1 harsh.

Key analytic result: the update is asymmetric least squares, so S_t settles at the τ-expectile
of the performance distribution (same maths as distributional RL in dopamine neurons, Dabney et
al. 2020, Nature). For Gaussian performance the long-run success rate is
p*(τ) = 1 − Φ(e_τ), where e_τ is the τ-expectile of N(0,1). It depends ONLY on τ, not on μ or σ:
getting better does not make you succeed more often, because the bar moves with you (the
treadmill). Long-run mood: M* = p* − λ (1 − p*).
Numbers (checked): τ = 0.5 → p* = 0.50; 0.7 → 0.37; 0.8 → 0.29; 0.9 → 0.19; 0.95 → 0.13.
M* = 0 boundary: λ = p*/(1 − p*).

Optional third piece (Simulation 3): avoidance. Before each task the person attempts it only if
the expected feeling p̂ − λ(1 − p̂) is above −c (c = cost of avoiding: guilt, deadline). p̂ is
their running estimate of success. When they avoid, no performance sample arrives, so S does
not update and p̂ does not update: avoidance freezes the belief (classic CBT maintenance loop).
This gives procrastination as a tipping point in λ.

Psychological mapping: τ ≈ perfectionistic strivings (how high the bar is pushed), λ ≈
perfectionistic concerns (how much missing it hurts). 2×2 model (Gaudreau & Thompson 2010):
the model predicts harm mostly when both are high; with λ small, high τ is survivable.

## Writing conventions

- English section files: plain LaTeX, `\cite{key}` (biblatex). Figures with `\label{fig:...}`.
  Sections with `\section{...}\label{sec:...}`. Use `\Sim...` macros for every simulation number.
- Bib keys: `firstauthorYEARfirstword`, all lowercase (e.g. `shafran2002clinical`). Every entry
  with a DOI is fetched from doi.org/crossref (do not invent). Before adding an entry, grep
  `bib/*.bib` for the key so we do not duplicate.
- Persian conventions (for the translator): copy them from `../adhd/README.md` "Writing notes"
  and the preamble of `../adhd/atrin-hojjat-adhd.tex`: Latin digits, dot decimals, `\num{}` for
  decimals/ranges/signed numbers, `\en{}` for English terms, region names in English, section
  titles in Persian, one writing direction per source line (`python3 tools/linebreak.py file`).
- Build: `latexmk atrin-hojjat-perfectionism-en.tex` (XeLaTeX via .latexmkrc).
