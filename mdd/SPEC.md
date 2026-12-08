# MDD report: shared spec for every agent

Author: Atrin Hojjat (آترین حجت). Date: آبان 1405 / November 2026.
Two versions with the same content, built like `../ocd/` and `../perfectionism/`. Do not edit those folders.
- `atrin-hojjat-mdd-en.tex` reads `sections-en/*.tex`; `atrin-hojjat-mdd.tex` (xepersian) reads `sections-fa/*.tex`.
- Write ONLY your own section files. The main tex files, bib, simulations and macros already exist.
- Section files start directly with `\section{...}`; no preamble.

## Register (strict)
Read `../perfectionism/STYLE.md`, and imitate `../ocd/sections-en/*.tex` and `../ocd/sections-fa/*.tex` closely.
Neutral, formal, compact review prose. One idea and one cited fact per sentence. One sentence per
source line. Short paragraphs (2 to 5 sentences). No second person, jokes, colour metaphors, rhetorical
questions or imagined scenarios. Aim for half the length you would naturally write.

## Sources
- `notes/design-doc.md`: the design document of the model (claude.ai, 9 Nov 2026). Regions, equations,
  connectivity, the ten MDD changes, treatments, the evidence review and the reference list.
- `notes/abstracts.txt`: PubMed abstracts for every reference. Check every quoted number here. If a number is
  in the design document but not in the abstract, state the finding without the number.
- `simulations/wc_mdd.py`, `simulations/sim*.py`: the code that was actually run. The original Python files of
  the design document were not available, so the model was re-implemented from the document. The code and
  `simulations/results/*.json` outrank the document wherever they differ.

## Citations
Cite only keys in `references.bib` (`grep '^@' references.bib`). Add no new citation.
Corrections that must be stated: Yan et al. 2019 found reduced, not increased, default mode connectivity in
recurrent MDD (1,300 patients). Müller et al. 2017 found no convergence across 99 task experiments. Winter et al.
2022 found that univariate case-control differences explain little variance. Elbau et al. 2023 found that the
dlPFC-sgACC anticorrelation explains about 3% of TMS outcome variance. Check each of these in `notes/abstracts.txt`.

## Numbers
Every simulation number must be a `\Sim...` macro from `simulations/results/macros.tex`. Never type a simulation
number by hand. Parameter values that are model inputs (for example lambda = 1) may be typed directly.

## Outline (one file per section)
| File | Section | Persian title | Content |
|---|---|---|---|
| 01-intro | Introduction | مقدمه | Definition, prevalence, onset, burden, heritability. Subsections: Symptoms, Diagnostic criteria, Measurement (HAM-D, MADRS, PHQ-9, BDI; response and remission). ≤ 400 words |
| 02-history | History | تاریخچه | Two summary sentences, "Five key milestones:", enumerate with items starting `\textbf{YEAR:}`, one closing sentence starting "In short,". ≤ 220 words |
| 03-brain | Brain activity | فعالیت مغز | Subsections: Regions and circuit (the eight regions in four systems; Fig `artifact/01_circuit.png`), Region findings, Large-scale networks (incl. the large-sample corrections above), Top-down control (dlPFC to sgACC, hippocampus and amygdala: what the evidence supports), Treatment effects on circuits. ≤ 800 words |
| 04-model | The network model | مدل شبکه‌ای | Subsections: From circuit to equations; Equations (`eq:wc-*`); Connectivity (Fig `sim/model_connectivity.pdf`); Modelling MDD (ten changes, lambda); Fixed points and multistability; Treatments as perturbations |
| 05-sims | Testing the model against data | بررسی مدل روی دیتا | Simulations 1 to 6 with figures, each ending with "Comparison with data:" |
| 07-appendix | Appendix: parameters | پیوست: پارامترها | Tables: baseline parameters, the 36 projections, the ten MDD changes, treatments |

The lead writes 00-abstract, 04-model, 05-sims, 06-conclusion and 07-appendix.

## Figures
`\begin{figure}[H]\centering\includegraphics[width=\linewidth]{...}\caption{...}\label{fig:...}\end{figure}`
Paths relative to `figures/`: `artifact/01_circuit.png`, `sim/model_connectivity.pdf`, `sim/sim1_event.pdf`,
`sim/sim2_lesions.pdf`, `sim/sim3_connectivity.pdf`, `sim/sim4_treatments.pdf`, `sim/sim5_memory_drugs.pdf`,
`sim/sim6_routes.pdf`. Figures and labels keep the same names in both languages. Region and network names stay
English in Persian text.

## Results that must be reported honestly (do not soften)
- All parameters are hand-set and not fitted to data. Activities are in model units, and time runs over seconds.
- The model is a re-implementation; where a number differs from the design document, the report says so.
- Sim 1: without noise the event leaves only the amygdala active; the full negative state needs noise. At rest the
  MDD amygdala and ACC are not over-active unless the network enters the negative state spontaneously.
- Sim 2: no single change gives persistence. Reward blunting is separable from persistence.
- Sim 3: resting connectivity barely differs between networks, unlike patient data. Inside the negative state the
  dlPFC correlates positively with the ACC, opposite to the reported anticorrelation.
- Sim 4: acute TMS-like bursts fail at MDD coupling. The ketamine-like scenario leaves the network vulnerable.
- Sim 5: suppression through the dlPFC-hippocampus route helps little. The psilocybin-like noise does not
  reproduce within-DMN desynchronisation.

## Persian conventions
Formal written Persian («است»، «می‌شود»، «می‌دهد»). Latin digits only, dot decimals (never ۰-۹ or ٫).
`\num{}` for decimals, ranges, percentages and signed numbers, including every `\Sim` macro with a decimal point
or sign: `\num{\SimLambdaCrit}`. `\en{}` for English terms. Persian `\section` titles as in the table; subsection
titles Persian with only region or network names in English. Citations as in `../ocd/sections-fa`
(`%` newline `~\cite{...}`). After writing each Persian file run `python3 tools/linebreak.py <file>`, which puts
one writing direction on each line. Persian math stays in `$...$` / equation environments unchanged.
Fixed terms: major depressive disorder «اختلال افسردگی اساسی»، negative event «رویداد منفی»، negative state
«حالت منفی»، persistence «ماندگاری»، bistability «دوپایداری»، multistability «چندپایداری»، attractor «جاذب»،
fixed point «نقطه‌ی ثابت»، virtual lesion «ضایعه‌ی مجازی»، functional connectivity «اتصال کارکردی»، resting state
«حالت استراحت»، anhedonia «بی‌لذتی»، rumination «نشخوار فکری»، reward «پاداش»، top-down control «کنترل بالا به
پایین»، interneuron «نورون میانجی»، excitatory «تحریکی»، inhibitory «مهاری»، noise «نویز»، response «پاسخ»،
remission «بهبودی»، relapse «عود»، re-trapped «دوباره گرفتار»، state-resetting «بازنشاننده‌ی حالت»،
parameter-changing «تغییردهنده‌ی پارامتر»، default mode network `\en{DMN}`، salience network `\en{SN}`، central
executive network `\en{CEN}`، tonic drive «ورودی پایه»، recurrence «بازخورد موضعی».
