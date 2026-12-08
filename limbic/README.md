# Limbic networks

Standalone report on limbic networks in English and Persian (November 2026, آذر 1405).
It replaces the one-page limbic appendix of the anxiety report (`../anxiety/`).

## Files

- `atrin-hojjat-limbic-en.tex` (English) and `atrin-hojjat-limbic.tex` (Persian, xepersian) read
  `sections-en/` and `sections-fa/`: `00-abstract`, `01-intro`, `02-structure`, `03-functional`, `04-functions`,
  `05-dynamics`, `06-clinical`, `07-conclusion`.
  The Persian sections translate the English ones with the same citations, labels, tables and figures.
- `figures/artifact/01_limbic_membership.png`: limbic node to network membership.
  Its default network B link was drawn from the Edmonds et al. preprint; the report cites the peer-reviewed
  version (Science Advances 2024, `edmonds2024human`) and says so in the caption.
- `figures/drawn/catani_networks.py`: node-tract schematic of the three networks of Catani et al. (2013); writes
  `catani_networks.pdf` (used) and a PNG preview. Colours follow `../anxiety/simulations/style.py`.
- `notes/limbic-doc.md`: the research document (main source).
  `notes/old-appendix-*.tex`: the appendix this report replaces.
  `notes/abstracts-anxiety.txt`, `notes/abstracts.txt`: abstracts used to check numbers.
  `notes/bpd-SPEC.md`: Persian typesetting conventions.

## Build

```sh
latexmk -interaction=nonstopmode atrin-hojjat-limbic-en.tex   # .latexmkrc selects XeLaTeX and runs biber
latexmk -interaction=nonstopmode atrin-hojjat-limbic.tex
nix-shell tools/shell.nix --run "python figures/drawn/catani_networks.py"   # only if the figure changes
python3 tools/linebreak.py sections-fa/FILE.tex   # after editing a Persian section
```

## Bibliography

`references.bib` is generated; edit `bib/*.bib` instead. `tools/mergebib.py` keeps the first entry for each key,
in file order:

- `bib/00-fixes.bib`: hand entries (books, Broca 1878, which has no DOI) and case fixes for Papez 1937 and
  MacLean 1949, which Crossref returns in capitals.
- `bib/10-anxiety.bib`: entries inherited from the anxiety report.
- `bib/crossref.bib`: generated from `tools/dois.txt`.

To add references:

1. Write `key | free-text citation` lines in `tools/refs.txt` (key style: firstauthorYEARfirstword).
2. `python3 tools/finddois.py` and check each match by title, journal and year; reject preprints, commentaries
   and conference abstracts, and look up the journal version by hand.
3. Put the accepted `key doi` lines in `tools/dois.txt`.
4. `python3 tools/fetchbib.py --abstracts` (writes `bib/crossref.bib` and `notes/abstracts.txt`), then
   `python3 tools/mergebib.py`. Crossref sometimes answers HTTP 429; rerun until every entry prints `ok`.

## Checks

Quoted numbers were checked against the abstracts.
These statements come from the full texts or the earlier appendix and could not be checked against an abstract:
the critique attributed to LeDoux (2003), the hubs of the allostatic-interoceptive system (Kleckner et al., 2017),
the tract assignments in Table 1, and the definitions in Eq. 1 (Gu et al., 2015).
Claims of the research document left out because no peer-reviewed source or abstract supports them: the 2026
circuit-targeted TMS trial (80% vs 60%, known only from a foundation summary), the subcortical rich-club and
7 T hypothalamus preprints, the seed counts and unmapped regions of Zhang et al. (2025), the 193-veteran
sample of Siddiqi et al. (2024), and the claim that only the hippocampal segments map one-to-one (the
membership figure shows other one-to-one nodes).
