# OCD report: shared spec for every agent

Author: Atrin Hojjat (آترین حجت). Date: آبان 1405 / November 2026.
Two versions with the same content, built like `../perfectionism/` and `../adhd/`. Do not edit those folders.
- `atrin-hojjat-ocd-en.tex` reads `sections-en/*.tex`; `atrin-hojjat-ocd.tex` (xepersian) reads `sections-fa/*.tex`.
- Write ONLY your own section files. The main tex files, bib, simulations and macros already exist.
- Section files start directly with `\section{...}`; no preamble.

## Register (Atrin rejected a casual draft; this is strict)
Read `../perfectionism/STYLE.md`, and imitate `../perfectionism/sections-en/*.tex` and
`../perfectionism/sections-fa/*.tex` closely (also `../adhd/atrin-hojjat-adhd-en.tex`).
Neutral, formal, compact review prose. One idea and one cited fact per sentence. One sentence per
source line. Short paragraphs (2 to 5 sentences). No second person, jokes, colour metaphors, rhetorical
questions or imagined scenarios. Aim for half the length you would naturally write.

## Sources
- `/tmp/ocd_src/report.md`: main research doc (clinical, circuits, networks, treatment, models). Use
  `grep -n '^#'` and read only what your section needs.
- `/tmp/ocd_src/cstc.md`: CSTC loop model explainer. `/tmp/ocd_src/doc.md`: triple-network explainer.
- `notes/abstracts.txt`: PubMed abstracts for every reference. Check every quoted number here.
- `simulations/cstc.py`, `simulations/triple.py`, `simulations/sim*.py`: the code that was actually run.
  The code and `simulations/results/*.json` outrank the docs wherever they differ.

## Citations
Cite only keys in `references.bib` (`grep '^@' references.bib`). Add no new citation.
Corrections already found: Bruin et al. 2023 found no fronto-striatal abnormalities at mega-analytic
scale, and the brain section must say so. Carmi 2019's 38.1% response used a >=30% criterion; state it.

## Numbers
Every simulation number must be a `\Sim...` macro from `simulations/results/macros.tex` (read that file: it
has names and current values). Never type a simulation number by hand. If a number you need has no
macro, take it from `results/*.json` and write `\SimTODO{description=value}`; the lead will convert it.
Parameter values that are model inputs (for example beta = 1.3) may be typed directly.

## Outline (one file per section)
| File | Section | Persian title | Content |
|---|---|---|---|
| 01-intro | Introduction | مقدمه | Definition, prevalence, onset, burden. Subsections: Symptoms (dimensions), Diagnostic criteria, Measurement (Y-BOCS). ≤ 400 words |
| 02-history | History | تاریخچه | Two summary sentences, "Five key milestones:", enumerate with items starting `\textbf{YEAR:}`, one closing sentence starting "In short,". ≤ 220 words |
| 03-brain | Brain activity | فعالیت مغز | Subsections: The CSTC loop (direct/indirect pathways, five circuits; Fig artifact 02 or 03), Region findings and causal animal evidence (Ahmari, Burguière, Welch), Large-scale networks (DMN, SN, CEN; Fig artifact 04; ENIGMA-scale results incl. Bruin), Treatment effects on circuits (SSRI, ERP, DBS, capsulotomy, compact). ≤ 750 words |
| 04-cstc | The CSTC model | مدل CSTC | Subsections: From circuit to equations; Equations (eq. labels `eq:cstc-*`); Fixed points and bistability (return map, slope rule, beta threshold); Parameters (compact); Two-loop extension (Model 1b); Testing the model against data («بررسی مدل روی دیتا») containing Simulations 1 to 3 with figures, each ending with "Comparison with data:". ≤ 1000 words |
| 05-triple | The three-network model | مدل سه‌شبکه‌ای | Opens by stating what the CSTC model cannot explain and why a network-level model follows. Subsections: From networks to equations; Equations (`eq:triple-*`); Collapsing onto the alarm, stability, Hopf bifurcation; Parameters; Testing the model against data («بررسی مدل روی دیتا») containing Simulations 4 to 6 with figures, each ending with "Comparison with data:". ≤ 1000 words |
| 07-appendix | Appendix: parameters | پیوست: پارامترها | Parameter tables for both models (healthy vs OCD values from cstc.py and triple.py) |

The lead writes 00-abstract and 06-conclusion.

## Figures
`\begin{figure}[H]\centering\includegraphics[width=\linewidth]{...}\caption{...}\label{fig:...}\end{figure}`
Paths relative to `figures/`: `artifact/01_core_regions.png`, `artifact/02_cstc_loop.png`,
`artifact/03_five_circuits.png`, `artifact/04_three_networks.png`, `artifact/06_triple_schematic.png`,
`sim/sim1_loop.pdf`, `sim/sim2_days.pdf`, `sim/sim3_two_loops.pdf`, `sim/sim4_episode.pdf`,
`sim/sim5_map.pdf`, `sim/sim6_rest.pdf`. Look at the png of a sim figure (`figures/sim/*.png`) before captioning it.
Figures and labels keep the same names in both languages. Region and network names stay English in Persian text.

## Results that must be reported honestly (do not soften)
- All parameters are illustrative and not fitted to data. No patient data was fitted.
- Sim 1: release threshold is `\SimMinRitual`; the model is bistable only above `\SimBetaCrit`.
- Sim 2: effect sizes for SSRI, ERP, DBS were calibrated to one response rate each (Foa 2005; Gadot 2022),
  so those three are NOT predictions. The combined arm and DBS-off weeks are uncalibrated predictions.
  The combined arm gives `\SimRespCombined`% against Foa's 70%: an out-of-sample failure, reported as such.
- Sim 3 (Model 1b): the locked share of the phase plane is `\SimTwoLockedShare`%; the source doc said 32%. Only
  the case with both changes locks.
- Sim 4: the 3 s ritual needed from the settled stuck state is `\SimReliefSettled`, not the doc's ~1.1. The doc's
  value only holds during the transient (`\SimReliefFirst` for the first ritual). Later rituals drawn from
  N(1.1, 0.5) fail far more often (`\SimFirstRitualEnds`% first vs `\SimLaterRitualEnds`% later).
- Sim 5: the stuck state undergoes a Hopf bifurcation near gamma = 15.3, so it oscillates rather than clearing: raising
  salience gain alone does not remove the alarm. `persists` in triple.py tests this dynamically. Gamma alone
  in the map cannot create the trap at the baseline hand-over (`\SimGammaOnlyTraps` cells); read sim5_map.py.
- Sim 6: reproducing the resting pattern needs a third change (w_SD = 1.5). SN-CEN correlation stays high in
  all conditions, unlike patient data. ERP is not captured because the model has no learning.

## Persian conventions
Formal written Persian («است»، «می‌شود»، «می‌دهد»). Latin digits only, dot decimals (never ۰-۹ or ٫).
`\num{}` for decimals, ranges and signed numbers, including every `\Sim` macro with a decimal point or sign:
`\num{\SimLoopTip}`. `\en{}` for English terms. Persian `\section` titles as in the table; subsection titles
Persian with only region or network names in English. Citations as in sections-fa of the perfectionism report
(`%` newline `~\cite{...}`). After writing each Persian file run `python3 tools/linebreak.py <file>`, which puts
one writing direction on each line. Persian math stays in `$...$` / equation environments unchanged.
Fixed terms: obsession «وسواس فکری»، compulsion «عمل وسواسی»، ritual «آیین وسواسی»، intrusion «فکر مزاحم»،
alarm «هشدار»، lock-in «قفل‌شدن»، tipping point «نقطه‌ی مرزی»، bistability «دوپایداری»، return map «نگاشت بازگشت»،
hand-over «واگذاری»، fixed point «نقطه‌ی ثابت»، attractor «جاذب»، response rate «نرخ پاسخ»، three-network model
«مدل سه‌شبکه‌ای»، loop «حلقه»، Hopf bifurcation «دوشاخگی \en{Hopf}».
