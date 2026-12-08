# Style for the perfectionism report (rewrite pass)

Atrin's verdict on the first draft: far too casual and far too long. The rewrite must read like
Atrin's ADHD report: `../adhd/atrin-hojjat-adhd-en.tex` (English) and
`../adhd/atrin-hojjat-adhd.tex` (Persian). Read the sections of those files that correspond to
yours before writing, and imitate them closely. Do not edit anything in `../adhd/`.

## Register

- Neutral, formal, compact review prose. Declarative sentences that state a fact and cite it.
- No second person ("you", Persian «تو» / «ات» / «ت» endings), no jokes, no metaphors used for
  colour ("treadmill", "alarm", "over coffee"), no rhetorical questions, no imagined scenarios
  ("Imagine spending..."), no "Here is the twist", no "honest version".
- "This report" / "the model" / passive voice, as in the ADHD text. "We" only sparingly.
- One idea per sentence; one sentence per source line (English files too, like the ADHD file).
- Short paragraphs (2–5 sentences). Hedges stated once, briefly, with the number that justifies
  them (e.g. "The two studies are small (N = 66 and N = 94) and disagree").
- Numbers carry their citation. Do not add new citations that are not already in `bib/*.bib`.

## Length targets (English words, Persian proportionally)

| File | Old | Target |
|---|---|---|
| 01-intro | 790 | ≤ 420 |
| 02-history | 270 | ≤ 220 |
| 03-brain | 1010 | ≤ 600 |
| 04-model | 740 | ≤ 480 |
| 05-sims | 1340 | ≤ 750 (parameter table moves to `07-appendix.tex`) |
| 00-abstract / 06-conclusion | 240 / 840 | ≤ 170 / ≤ 160 (lead agent) |

Cut by removing repetition, caveats said twice, illustrative examples and commentary. Keep every
label, figure, table, equation, `\Sim` macro that remains in use, and the honest results
(including where the model disagrees with data).

## Structure patterns copied from the ADHD report

- History: one or two summary sentences, "Five key milestones:", an `enumerate` whose items begin
  `\textbf{YEAR:}`, then one closing sentence beginning "In short,".
- Model section: subsections such as "Equations", "Fixed point" and "Parameters", as in the
  Wilson–Cowan section.
- Simulations: each subsection says what was simulated, the result with `\Sim` numbers, then
  "Comparison with data:" in a sentence or two.

## Persian

Same register as the ADHD Persian file: formal written Persian («است»، «می‌شود»، «می‌دهد»), no
colloquial or second-person forms. Conventions as before (SPEC.md and `../adhd/README.md`):
Latin digits, `\num{}` for decimals/ranges/signed numbers, `\en{}` for English terms, region
names in English, Persian section titles, one writing direction per source line
(`python3 tools/linebreak.py <file>` rewrites in place). Fixed terms: strivings «تلاش‌ها»,
concerns «نگرانی‌ها», expectile `\en{expectile}`, ratchet model «مدل جغجغه» (introduce once with
`\en{ratchet}`), flexible standards «معیارهای منعطف», self-compassion «شفقت به خود». Section
titles: «مقدمه»، «تاریخچه»، «فعالیت مغز»، «مدل ریاضی»، «بررسی مدل روی دیتا»، «جمع‌بندی».
