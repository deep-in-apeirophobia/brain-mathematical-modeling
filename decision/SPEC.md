# Decision-making report: shared spec for every agent

Author: Atrin Hojjat (آترین حجت). Date: آذر 1405 / December 2026.
Report on decision making in the brain and on Model 7 ("low-rank network with a collicular latch") of the review
`notes/decision-doc.md` (claude.ai doc "Decision-Making in the Brain: A Mathematical Neuroscience Review",
28 November 2026). Two versions with the same content, built like `../bpd/` and `../mdd/`. Do not edit those folders.
- `atrin-hojjat-decision-en.tex` reads `sections-en/*.tex`; `atrin-hojjat-decision.tex` (xepersian) reads `sections-fa/*.tex`.
- Write ONLY your own section files. Section files start directly with `\section{...}`; no preamble.
- The English sections are final. The Persian sections are translations of them: same structure, same sentences,
  same citations, same figures, same labels, same `\Sim...` macros. Add or drop nothing.

## Register (strict)
Read `../perfectionism/STYLE.md` and imitate `../bpd/sections-en/*.tex` (English) and `../bpd/sections-fa/*.tex`
(Persian) closely. Neutral, formal, compact review prose. One idea and one cited fact per sentence. One sentence per
source line. Short paragraphs (2 to 5 sentences). No second person, jokes, colour metaphors, rhetorical questions,
imagined scenarios or "bigger picture" essays. Aim for half the length you would naturally write.

## Outline and length targets (English words)

| File | English title | Persian title | Target |
|---|---|---|---|
| 00-abstract | (abstract + keywords line) | (abstract; «\textbf{کلیدواژه‌ها:}») | ≤ 230 |
| 01-intro | Introduction | مقدمه | ≤ 380 |
| 02-history | History | تاریخچه | ≤ 230 |
| 03-brain | Brain activity | فعالیت مغز | ≤ 850 |
| 04-model | The circuit model | مدل مداری | ≤ 1000 |
| 05-sims | Testing the model against data | بررسی مدل روی دیتا | ≤ 2000 |
| 06-conclusion | Conclusion | نتیجه‌گیری | ≤ 220 |
| 07-appendix | Appendix: parameters | پیوست: پارامترها | table |

- 01-intro: what a decision is in this literature (noisy evidence or value accumulated to a commitment), the three
  kinds (perceptual, value-based, sequential/foraging), the speed-accuracy trade-off, Marr's three levels, and the
  aim and plan of the report. Subsections as in `../bpd/sections-en/01-intro.tex` (e.g. "Kinds of decision",
  "Levels of explanation"), no symptoms/diagnosis sections.
- 02-history: two summary sentences, "Five key milestones:", `enumerate` with `\textbf{YEAR:}` items, one closing
  sentence beginning "In short,".
- 03-brain: the decision circuit figure (`figures/artifact/decision_circuit.png`, label `fig:circuit`), then
  subsections on evidence, accumulation, commitment, value and control, the brain-wide view, and the
  ramping-versus-stepping debate. Model 7 builds on the last two, so they must state what is known precisely.
- 04-model to 07: written by the lead agent from the simulations.

## Sources
- `notes/decision-doc.md`: the review (Sections Overview, 1, 2, 3 for the background; 4.2 and 5.2 for the model).
- `notes/abstracts.txt`: PubMed abstracts for every reference (written by `tools/fetchbib.py --abstracts`). Check
  every quoted number there. If a number is in the review but not in an abstract, state the finding without the
  number, or check the paper itself.
- `simulations/`: the code that was actually run. The review's Python files were not available, so Model 7 was
  re-implemented from its equations; the code and `simulations/results/*.json` outrank the review where they differ.

## Citations
Cite only keys in `tools/dois.txt` / `bib/00-fixes.bib` (biblatex keys, lowercase). If a needed source is missing,
add `key doi` lines to `tools/dois-extra.txt` (one per line, DOI checked on Crossref by title) and tell the lead.
Citation style as in `../bpd/sections-en`: `text~\cite{key}.` at sentence end.

## Numbers and macros
Every simulation number is a macro from `simulations/results/macros.tex` (`\Sim...`); copy them exactly from the
English file. Latin digits only, dot decimals (never ۰-۹ or ٫). In Persian text wrap every decimal, range,
percentage, signed number and every macro that can hold a decimal point or sign in `\num{}`: `\num{0.35}`,
`\num{\SimAccWeak\%}`. Plain integers need no `\num`. Never put `\num{}` inside `$...$` (breaks the build); math
stays in `$...$` / equation environments exactly as in English. Macros with minus signs use `\ensuremath{-}`.

## Persian layout
`\en{}` for English terms and abbreviations (`\en{LIP}`, `\en{SC}`, `\en{FOF}`, `\en{DDM}`). Region and network
names stay English. Subsection titles Persian with only region names and abbreviations in English. Citations as in
`../bpd/sections-fa` (`%` newline `~\cite{...}`). Figures and tables: same files and labels; captions translated;
table cells translated, macros kept. Region arrows as one `\en{A$\to$B}` (a split `\en{A}$\to$\en{B}` reverses under
bidi). After writing each Persian file run `python3 tools/linebreak.py <file>`, which puts one writing direction on
each line.

## Fixed terms
decision making «تصمیم‌گیری»، decision «تصمیم»، evidence «شواهد»، accumulation «انباشت»، accumulator «انباشتگر»،
decision variable «متغیر تصمیم» (\en{DV})، bound / threshold «آستانه»، commitment «تعهد»، commitment time «زمان تعهد»،
latch «قفل» (collicular latch «قفل کولیکولی»)، trigger unit «واحد ماشه»، ignition «احتراق» → use «روشن‌شدن»، soft
hazard «مخاطره‌ی نرم»، hazard rate «نرخ مخاطره»، sharpness «تیزی»، reaction time «زمان واکنش» (\en{RT})، accuracy
«دقت»، speed-accuracy trade-off «بده‌بستان سرعت-دقت»، drift «رانش»، diffusion «پخش»، drift-diffusion model «مدل
رانش-پخش» (\en{DDM})، psychometric curve «منحنی روان‌سنجی»، chronometric curve «منحنی زمان‌سنجی»، psychophysical
kernel «هسته‌ی روان‌فیزیکی»، click «کلیک»، Poisson clicks task «تکلیف کلیک‌های پواسون»، random-dot motion «حرکت
نقاط تصادفی»، coherence «همدوسی»، low-rank «کم‌رتبه»، rank-2 «رتبه‌ی 2»، connectivity «اتصال»، mode «مد»،
integration mode «مد انباشت»، commitment mode «مد تعهد»، line attractor «جاذب خطی»، attractor «جاذب»، fixed point
«نقطه‌ی ثابت»، bistable «دوپایدار»، saddle-node «زین-گره»، latent trajectory «مسیر نهان»، population «جمعیت»،
read-out «خوانش»، firing rate «نرخ شلیک»، spike «اسپایک»، ramp «شیب‌دار» (ramping «افزایش تدریجی»)، step «پله»
(stepping «پله‌ای»)، trial «آزمایه»، single trial «تک‌آزمایه»، trial average «میانگین آزمایه‌ها»، inactivation
«غیرفعال‌سازی»، microstimulation «ریزتحریک»، regime «رژیم»، autonomous «خودمختار»، input-driven «ورودی‌محور»،
gate «دروازه»، noise «نویز»، sensory noise «نویز حسی»، urgency «فوریت»، prior «پیشین»، value «ارزش»، reward
«پاداش»، confidence «اطمینان»، premature commitment «تعهد زودرس»، lapse «لغزش»، model units «واحدهای مدل»، design
document / review «مرور» (the source doc is «مرور اصلی»)، re-implementation «بازپیاده‌سازی».
