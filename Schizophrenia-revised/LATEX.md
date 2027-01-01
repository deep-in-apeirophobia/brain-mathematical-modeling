# Building the two reports

Two PDFs with the same content, figures, bibliography and numbers:

| Language | Main file | Sections |
| --- | --- | --- |
| English | `atrin-hojjat-schizophrenia-revised-en.tex` | `sections-en/NN-name.tex` |
| Persian | `atrin-hojjat-schizophrenia-revised.tex` (xepersian, Vazirmatn from `fonts/`) | `sections-fa/NN-name.tex` |

Section files: `00-abstract`, `01-intro`, `02-data`, `03-methods`, `04-gain`, `05-replication`, `06-mechanistic`,
`07-thalamus`, `08-limits-conclusion`, `09-appendix`. All ten sections are required for each build.

## Regenerate numbers and figures, then build

Run from `Schizophrenia-revised/`. `./py` runs Python with pinned libraries through `uv` and installs nothing
into the repository.

```sh
./py tools/make_macros.py           # results/*.json -> macros.tex (about 970 macros)
./py tools/make_macros_results.py   # results/*.json -> macros-results.tex (\x... macros of sections 04 to 07)
./py tools/make_figures.py          # results -> figures/report_{gain,forest,leadlag,groups}.pdf and .png
latexmk atrin-hojjat-schizophrenia-revised-en.tex
latexmk atrin-hojjat-schizophrenia-revised.tex
```

`.latexmkrc` selects XeLaTeX and latexmk runs biber for `references.bib`. Needed: TeX Live with XeLaTeX, biber,
biblatex, xepersian, and the Libertinus fonts. The build byproducts (`*.aux`, `*.bbl`, `*.xdv` and so on) are
ignored by the repository's top-level `.gitignore`; the two PDFs are deliverables.

The result files come from the analysis scripts. Their order, and how to rebuild the participant-level data, is in
the appendix of the report ("How to reproduce") and in `data/README_ucla.md` and `data/README_ucla_zenodo.md`:

```sh
./py -m pytest tests
./py controls.py cobre && ./py controls.py cobre100
./py replicate.py && ./py controls.py ucla        # only with PLAN_FROZEN.md in place
./py thalamus.py && ./py thalamus_ucla.py
./py mechanistic.py && ./py mechanistic.py --cortex
./py supplement.py                                # post hoc: written after the UCLA outcomes were seen
```

## Rules the text follows

- Every result number is a macro. `macros.tex` starts with a comment block that lists each macro, its value and its
  meaning; names are explained in the docstring of `tools/make_macros.py`. Values are plain text with an ASCII
  minus. In running text they go inside `\num{...}`: in English it prints the argument and turns `-` into a minus
  sign; in Persian it sets the number left to right. Macros that start with `\supp` are post hoc
  (`results/supplement_ucla.json`) and are called post hoc where they are quoted.
- Citations use the keys of `CITEKEYS.md`; `references.bib` holds only entries checked in `REFERENCES.md`.
- Labels are shared by both languages and listed in `LABELS_EN.md`.
- Figures are included by file name (`\graphicspath{{figures/}}`). `report_*` come from `tools/make_figures.py`;
  `thalamus_*.png` and `mechanistic_*.png` are written by `thalamus.py` and `mechanistic.py`.
- No participant-level record is in the report or in git.

## Checking a build

```sh
grep -n "undefined\|Overfull\|Float too large" atrin-hojjat-schizophrenia-revised-en.log
nix shell nixpkgs#poppler-utils -c pdftoppm -r 50 -png atrin-hojjat-schizophrenia-revised-en.pdf /tmp/opencode/en
```
