# Anxiety disorders report

Persian report `atrin-hojjat-anxiety.tex` (xepersian) and English version `atrin-hojjat-anxiety-en.tex`,
with the same sections, figures and simulation numbers.

Build: `latexmk atrin-hojjat-anxiety.tex` and `latexmk atrin-hojjat-anxiety-en.tex` (XeLaTeX + biber).

- `sections-en/`, `sections-fa/`: 00-abstract ... 06-conclusion, then one appendix, 07-appendix-temp (the attempt
  to model BD, anxiety and MDD with one universal model). The DMN and limbic appendices became separate
  reports in ../dmn/ and ../limbic/. Parameter tables are in 04-model.
- `simulations/`: `wc_anx.py` (eight-region Wilson–Cowan model: BLA, CeA, BNST, AI, dACC, vmPFC, HPC, LC),
  `sim1_threat.py` ... `sim6_stress.py`, `model_connectivity.py`. Run everything with
  `cd simulations && nix-shell --run "python run_all.py"`; `--macros` only rewrites `results/macros.tex`.
  `sim6_table.py` takes several minutes.
- `notes/`: decoded research documents (anxiety, DMN, limbic), PubMed abstracts, `BRIEF.md` (writing brief and
  model summary used for the sections), `bpd-SPEC.md` (Persian conventions).
- Bibliography: `tools/dois.txt` → `tools/fetchbib.py` → `bib/crossref.bib`; books in `bib/00-fixes.bib`;
  `python3 tools/mergebib.py` writes `references.bib`.

All model parameters are hand-set; nothing is fitted to patient data.
