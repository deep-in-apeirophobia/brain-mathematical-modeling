# BPD report: shared spec for every agent

Author: Atrin Hojjat (آترین حجت). Date: آبان 1405 / November 2026.
Report on bipolar disorder (BD) and the slow-fast circuit model ("Model B") of the design document
`notes/hub-model-doc.md`. Two versions with the same content, built like `../mdd/` and `../ocd/`. Do not edit
those folders.
- `atrin-hojjat-bpd-en.tex` reads `sections-en/*.tex`; `atrin-hojjat-bpd.tex` (xepersian) reads `sections-fa/*.tex`.
- The English sections are final. The Persian sections are translations of them: same structure, same
  sentences, same citations, same figures, same labels, same `\Sim...` macros. Add or drop nothing.
- Section files start directly with `\section{...}`; no preamble.

## Register (strict)
Read `../perfectionism/STYLE.md` and imitate `../mdd/sections-fa/*.tex` closely.
Neutral, formal, compact written Persian («است»، «می‌شود»، «می‌دهد»). One sentence per source line.

## Numbers and macros
Every simulation number is a macro from `simulations/results/macros.tex` (`\SimX`, `\SwX`, `\RestX`, `\TaskX`,
`\FaceX`, `\RewX`, `\TrX`); copy them exactly from the English file. Latin digits only, dot decimals
(never ۰-۹ or ٫). In Persian text wrap every decimal, range, percentage, signed number and every macro that can hold
a decimal point or sign in `\num{}`: `\num{\SimGcrit}`, `\num{\SwNoneEp}`, `\num{\SimRefManic\%}`, `\num{0.35}`.
Plain integers need no `\num`. Never put `\num{}` inside `$...$` (breaks the build); math stays in `$...$` /
equation environments exactly as in English.

## Persian layout
`\en{}` for English terms and abbreviations (`\en{vlPFC/OFC}`, `\en{VS}`, `\en{sgACC}`, `\en{VTA}`, `\en{BD}`).
Region and network names stay English. `\section` titles as in the table below; subsection titles Persian with
only region names in English. Citations as in `../mdd/sections-fa` (`%` newline `~\cite{...}`). Figures and tables:
same files and labels; captions translated; table cells translated, macros kept. After writing each Persian file run
`python3 tools/linebreak.py <file>`, which puts one writing direction on each line.

| File | Persian section title |
|---|---|
| 00-abstract | (abstract environment; keywords line «\textbf{کلیدواژه‌ها:}») |
| 01-intro | مقدمه |
| 02-history | تاریخچه |
| 03-brain | فعالیت مغز |
| 04-model | مدل مداری |
| 05-sims | بررسی مدل روی دیتا |
| 06-conclusion | نتیجه‌گیری |
| 07-appendix | پیوست: پارامترها |

## Fixed terms
bipolar disorder «اختلال دوقطبی»، mania «شیدایی»، hypomania «هیپومانیا»، manic «شیدا» (manic day «روز شیدایی»،
manic episode «دوره‌ی شیدایی»)، depression «افسردگی»، depressive episode «دوره‌ی افسردگی»، euthymia «یوتایمی»
(euthymic day «روز یوتایمیک»)، mixed features «ویژگی‌های آمیخته»، rapid cycling «چرخه‌ی سریع»، episode «دوره»،
onset «شروع»، relapse «عود»، mood «خلق»، mood index «شاخص خلق»، mood clock «ساعت خلقی»، mood cycling «چرخه‌ی خلقی»،
reward «پاداش»، reward drive «سائق پاداش»، tonic «پایه»، adaptation «سازگاری»، life events «رویدادهای زندگی»،
stress «استرس»، hub «هاب»، shared hub «هاب مشترک»، hub reallocation «بازتخصیص هاب»، regulatory pool «جمعیت تنظیمی»،
valuation pool «جمعیت ارزش‌گذاری»، inhibitory pool «جمعیت مهاری»، brake «ترمز»، emotion loop «حلقه‌ی هیجان»،
reward loop «حلقه‌ی پاداش»، trend «روند»، coupling «جفت‌شدگی»، functional connectivity «اتصال کارکردی»، effective
connectivity «اتصال مؤثر»، fast circuit «مدار تند»، slow layer «لایه‌ی کند»، slow-fast «کند-تند»، fixed point
«نقطه‌ی ثابت»، eigenvalue «مقدار ویژه»، stability «پایداری»، bistable «دوپایدار»، gain «بهره»، excitability
«برانگیختگی»، rate «نرخ»، population «جمعیت»، noise «نویز»، resting scan «اسکن حالت استراحت»، block design
«طرح بلوکی»، response «پاسخ»، window «پنجره»، hidden Markov model «مدل پنهان مارکوف» (\en{HMM})، reward-captured
state «حالت تسخیرشده با پاداش»، sgACC-dominant state «حالت غلبه‌ی \en{sgACC}»، balanced state «حالت متعادل»،
early warning signal «علامت هشدار زودهنگام»، volume «حجم»، grey matter «ماده‌ی خاکستری»، white matter «ماده‌ی سفید»،
amygdala «آمیگدال»، hippocampus «هیپوکامپ»، thalamus «تالاموس»، insula «اینسولا» (anterior insula «اینسولای قدامی»)،
ventral striatum «جسم مخطط شکمی» (\en{VS})، lithium «لیتیوم»، design document «سند طراحی»، re-implementation
«بازپیاده‌سازی»، model units «واحدهای مدل».
