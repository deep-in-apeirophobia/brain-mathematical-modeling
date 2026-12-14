# DMN report

Short review of the default mode network (DMN): discovery, anatomy and position in brain topology, DN-A and DN-B,
functions, dynamics and causal evidence, clinical findings and open questions. Two versions with the same content,
figures, labels and bibliography. It replaces the one-page DMN appendix of `../anxiety/` (kept in `notes/old-appendix-*.tex`).

| Path | What it is |
| --- | --- |
| `atrin-hojjat-dmn.tex` | The report in Persian (XeLaTeX + xepersian), reads `sections-fa/` |
| `atrin-hojjat-dmn-en.tex` | The same report in English, reads `sections-en/` |
| `sections-en/`, `sections-fa/` | `00-abstract` to `07-conclusion`, one `\section` per file |
| `figures/artifact/01_dmn_architecture.png` | Rim and core diagram from the claude.ai research document |
| `figures/drawn/02_dmn_interactions.py` | Draws the DMN interaction schematic (PDF and PNG next to it) |
| `notes/dmn-doc.md` | The research document (claude.ai, 26 November 2026) and its reading list |
| `notes/abstracts.txt`, `notes/abstracts-anxiety.txt` | PubMed abstracts used to check every quoted number |
| `notes/bpd-SPEC.md` | Persian writing conventions shared with the other reports |
| `bib/` | `00-fixes.bib` (books), `10-anxiety.bib` (entries inherited from the anxiety report), `crossref.bib` (generated) |
| `tools/` | Bibliography scripts, `linebreak.py` for Persian sources, `shell.nix` for Python |
| `fonts/` | Vazirmatn (SIL Open Font License 1.1) |

## Presentation

[View the 16 slides](https://deep-in-apeirophobia.github.io/dmn-slides/), [download the PDF](slidev/DMN.pdf), or [read the speaker notes](slidev/slides.md).

The editable [Slidev project](slidev/) builds from a normal clone. The optional `slidev-light` submodule pins the published site without speaker notes. To fetch it, run `git submodule update --init dmn/slidev-light` from the repository root.

## Build

```sh
python3 tools/mergebib.py                     # bib/*.bib -> references.bib
latexmk -interaction=nonstopmode atrin-hojjat-dmn-en.tex   # English
latexmk -interaction=nonstopmode atrin-hojjat-dmn.tex      # Persian
nix-shell tools/shell.nix --run "python figures/drawn/02_dmn_interactions.py"   # redraw Figure 2
```

`.latexmkrc` selects XeLaTeX and runs biber.

## Bibliography pipeline

1. `tools/refs.txt` holds `key | free-text citation` lines; `python3 tools/finddois.py` prints the best Crossref match for each.
2. Each match was checked by title and year. Preprints, commentaries and primers were rejected and fixed by hand
   (comments in `refs.txt`). Accepted lines go to `tools/dois.txt` as `key doi`.
3. `python3 tools/fetchbib.py --abstracts` writes `bib/crossref.bib` from Crossref and `notes/abstracts.txt` from PubMed.
4. `python3 tools/mergebib.py` merges `bib/*.bib` into `references.bib`, keeping the first entry for each key.

Keys follow `firstauthorYEARfirstword`. Only keys in `references.bib` are cited.

## Persian sources

Persian files follow `notes/bpd-SPEC.md`: Latin digits, dot decimals, `\num{}` for decimals, ranges and percentages,
`\en{}` for English terms and abbreviations, Persian section titles. After editing a Persian file, run
`python3 tools/linebreak.py sections-fa/FILE.tex` so that each source line has one writing direction.

## Claims left out

Claims from the research document that could not be checked against a peer-reviewed abstract were dropped: the
mouse whole-brain model of Nghiem and Menon (bioRxiv only, including its E/I band and 5 to 4.5 nS result), the 2024
Communications Biology iEEG and anaesthetised-macaque studies, the TMS study in Nature Mental Health 2023, the
six-month normalisation after psilocybin (preprint), the in-silico lesion claim for the rich club, the DU15NET network
count and the VTA stimulation trial in coma (press release). The function of the dmPFC subsystem (present mental
states) comes from the Andrews-Hanna et al. 2010 paper body; its abstract does not state it.
