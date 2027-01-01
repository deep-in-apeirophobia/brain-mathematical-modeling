# Bipolar Model B, revised: spec for the two report versions

Author: Atrin Hojjat (آترین حجت). Date: دی 1405 / January 2027.
Report on the revision of the slow-fast circuit model ("Model B") of `../bpd/` and its test on the digiBP
daily diaries. Two versions with the same content, built like `../bpd/`.
- `atrin-hojjat-bipolar-revised-en.tex` reads `sections-en/*.tex`; `atrin-hojjat-bipolar-revised.tex` (xepersian)
  reads `sections-fa/*.tex`. The Persian preamble is the one of `../bpd/atrin-hojjat-bpd.tex`.
- The English sections are the source. The Persian sections carry the same content: every claim, number, macro,
  citation, figure, table, label and equation; nothing added or dropped. Unlike `../bpd/`, the Persian is written as
  natural Persian and sentences are restructured where a literal rendering would read like a translation.
- Section files start directly with `\section{...}`; no preamble. One sentence per source line before
  `linebreak.py` runs.

## Register
Neutral, formal, compact written Persian («است»، «می‌شود»، «می‌دهد»), as in `../bpd/sections-fa/`.

## Numbers and macros
Every number from the analysis is a `\Br...` macro from `results/macros.tex` (written by `texmacros.py`); use the
same macro wherever the English uses it. Literature numbers are typed as in the English. Latin digits only, dot
decimals (never ۰-۹ or ٫). In Persian text wrap every decimal, range, percentage, signed number and every macro
that holds a decimal point, sign, comma or interval in `\num{}`: `\num{\BrObsCn}`, `\num{\BrErrRecovery\%}`,
`\num{0.15}`. Plain integers need no `\num`. Never put `\num{}` inside `$...$`; equations and inline math stay
exactly as in English.
- A unit that follows such a number goes inside the same `\num{}`, so number and unit read left to right together:
  `\num{\BrPhaseNll{} nat}`. A unit on its own is `\en{nat}`.
- Macros write the minus sign as `\ensuremath{-}`, so a bare signed macro in `\num{}` prints with the sign on the
  left; no leading letter is needed.
- `\num{}` is unbreakable here (`\lr{\mbox{...}}`, unlike `../bpd/`), so an interval never splits across two lines.

## Persian layout
`\en{}` for English terms, names and abbreviations (`\en{sgACC}`, `\en{VTA}`, `\en{VS}`, `\en{HMM}`, `\en{digiBP}`,
`\en{BD}`, «مدل `\en{B}`», «`\en{Solomon}` و همکاران»). Region and model names stay English.
Citations: `%` newline `~\cite{...}`. Section and figure references: «بخش~\ref{...}»، «شکل~\ref{...}»،
«جدول~\ref{...}». A figure reference with a panel letter goes in `\en{}` as one unit,
`شکل~\en{\ref{fig:courses}a}`; without it the letter lands after the closing bracket. Panel letters in captions
are `\en{(a)}`. Figures and tables: same files and labels; captions and table cells translated, macros kept.
After writing or editing a Persian file run `python3 ../bpd/tools/linebreak.py sections-fa/<file>`, which puts
one writing direction on each line. Build with `latexmk atrin-hojjat-bipolar-revised.tex`.

| File | Persian section title |
|---|---|
| 00-abstract | (abstract environment; keywords line «\textbf{کلیدواژه‌ها:}») |
| 01-intro | مقدمه |
| 02-background | مدل اصلی و شواهد |
| 03-model | مدل بازنگری‌شده |
| 04-design | داده و طرح تحلیل |
| 05-results | نتایج |
| 06-conclusion | نتیجه‌گیری |
| 07-appendix | پیوست: پارامترها و بازتولید |

## Fixed terms
The fixed terms of `../bpd/SPEC.md` apply (bipolar disorder «اختلال دوقطبی»، mania «شیدایی»، depression «افسردگی»،
euthymia «یوتایمی»، episode «دوره»، onset «شروع»، mood cycling «چرخه‌ی خلقی»، reward «پاداش»، adaptation «سازگاری»،
hub «هاب»، valuation pool «جمعیت ارزش‌گذاری»، brake «ترمز»، reward loop «حلقه‌ی پاداش»، fast circuit «مدار تند»،
slow layer «لایه‌ی کند»، slow-fast «کند-تند»، gain «بهره»، noise «نویز»، window «پنجره»، hidden Markov model
«مدل پنهان مارکوف» (\en{HMM})، early warning signal «علامت هشدار زودهنگام»، ventral striatum «جسم مخطط شکمی» (\en{VS})).

New in this report:
mixed state «حالت آمیخته»، symptoms «علائم»، co-occurrence «هم‌زمانی علائم»، joint (drive, outputs, crossing)
«هم‌زمان»، joint (log loss, estimate) «توأم»، drive «سائق»، depressive drive «سائق افسردگی»، activation drive
«سائق فعال‌سازی»، activation «فعال‌سازی»، noisy recovery «بازگشت نویزی»، recovering drive «سائق بازگشتی»، recovery
rule (episodes) «قاعده‌ی بهبودی»، remission «بهبودی»، switch «کلید»، brake factor «ضریب ترمز»، design rule
«قاعده‌ی طراحی»، perturbed weights «وزن‌های آشفته»، reward blunting «کندشدگی پاداش»، output «خروجی»، subgenual
cingulate «سینگولیت زیرزانویی» (\en{sgACC})، ventral tegmental area «ناحیه‌ی تگمنتال شکمی» (\en{VTA})، hub
interneurons «اینترنورون‌های هاب»، measurement model «مدل اندازه‌گیری»، ordered reading «خوانش ترتیبی»، cut point
«نقطه‌ی برش»، link ($\lambda$) «پیوند»، diary «دفترچه» (daily diaries «دفترچه‌های روزانه»)، score / rating «نمره»،
evaluation score «سنجه»، Brier score «امتیاز \en{Brier}»، scale range «دامنه‌ی مقیاس»، spread «پراکندگی»،
person-day «نفر-روز»، missed day «روز ثبت‌نشده»، missing (target, score) «غایب»، fitting days «روزهای برازش»، fit
«برازش»، held-out days «روزهای کنارگذاشته»، forecast / prediction «پیش‌بینی»، horizon «افق»، log loss
«زیان لگاریتمی»، likelihood «درست‌نمایی»، forecast with no memory «پیش‌بینی بی‌حافظه»، running average
«میانگین متحرک»، personal mean «میانگین شخصی»، last rating carried forward «تکرار آخرین نمره»، statistical
baselines «مدل‌های پایه‌ی آماری»، control «کنترل»، candidate «نامزد»، cycle «چرخه»، fixed cycle «چرخه‌ی ثابت»،
limit cycle «چرخه‌ی حدی»، period «دوره‌ی تناوب»، phase «فاز»، drift in phase «رانش فاز»، spell «دوره‌ی بالا»
(low spell «دوره‌ی پایین»؛ the spell models «دوره‌های پایین و بالا»)، duration memory «حافظه‌ی مدت»، memoryless
«بی‌حافظه»، leaving rate «نرخ خروج»، scale and shape «مقیاس و شکل»، simulated cohort «کوهورت شبیه‌سازی‌شده»،
calibration «کالیبراسیون» (calibrated «کالیبره»)، bias «سوگیری»، estimator «برآوردگر»، interval / range «بازه»،
resample «بازنمونه‌گیری» (a resample «بازنمونه»)، median «میانه»، percentile «صدک»، quartile «چارک»، alert «هشدار»،
false alarm «هشدار نادرست»، caught / missed «تشخیص‌داده‌شده / ازدست‌رفته»، threshold «آستانه»، crossing
«عبور از آستانه»، at-risk day «روز در معرض خطر»، persistence «ماندگاری»، area under the curve «سطح زیر منحنی»،
censoring «سانسور»، identifiability «شناسایی‌پذیری»، upper bound «کران بالا»، power «توان»، course «سیر»، scan
«اسکن»، tracking «ردیابی»، visit «مراجعه»، session «جلسه»، edge «یال»، connectivity «اتصال»، label «برچسب»،
hand-set «تنظیم دستی»، selected on data «انتخاب روی داده»، exploratory «اکتشافی»، mechanism «سازوکار»، misfit
«ناهمخوانی»، reward-history term «جمله‌ی تاریخچه‌ی پاداش»، wearable «ابزار پوشیدنی»، medication «دارو»، the digiBP
workbook «فایل داده‌ی \en{digiBP}»، benchmarks «معیارهای مرجع»، occupancy «سهم زمانی»، selection grid
«شبکه‌ی انتخاب».
