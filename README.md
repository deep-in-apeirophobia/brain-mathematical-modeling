# Brain Mathematical Modeling

Reviews of psychiatric disorders and brain networks, each paired with a small dynamical model of the circuit
involved. Every report covers the history of the topic, the brain circuits behind it, a model, simulations run on that
model, and a comparison of the simulated numbers with published data. Most reports exist in Persian and English; the
two versions share figures, bibliography and simulation numbers.

## Reports

| Folder | Topic | Model | Simulations | PDF |
| --- | --- | --- | --- | --- |
| [`adhd/`](adhd) | ADHD | Wilson–Cowan network with a gain parameter | 5 | [fa](adhd/atrin-hojjat-adhd.pdf) · [en](adhd/atrin-hojjat-adhd-en.pdf) |
| [`perfectionism/`](perfectionism) | Perfectionism | "Ratchet" model: personal standards learned asymmetrically from success and failure (an expectile) | 3 | [fa](perfectionism/atrin-hojjat-perfectionism.pdf) · [en](perfectionism/atrin-hojjat-perfectionism-en.pdf) |
| [`ocd/`](ocd) | Obsessive–compulsive disorder | Cortico-striato-thalamo-cortical (CSTC) loop, then a three-network (salience / executive / default mode) model | 6 | [fa](ocd/atrin-hojjat-ocd.pdf) · [en](ocd/atrin-hojjat-ocd-en.pdf) |
| [`ocd-quick-fa/`](ocd-quick-fa) | OCD, short version | Same models as `ocd/` | 6 | [fa](ocd-quick-fa/atrin-hojjat-ocd.pdf) |
| [`mdd/`](mdd) | Major depressive disorder | Eight-region Wilson–Cowan network | 6 | [fa](mdd/atrin-hojjat-mdd.pdf) · [en](mdd/atrin-hojjat-mdd-en.pdf) |
| [`bpd/`](bpd) | Bipolar disorder | Slow–fast circuit with built-in mood cycling (Hopf bifurcation in a reward controller) | 6 | [fa](bpd/atrin-hojjat-bpd.pdf) · [en](bpd/atrin-hojjat-bpd-en.pdf) |
| [`anxiety/`](anxiety) | Anxiety disorders | Eight-region Wilson–Cowan circuit (amygdala, BNST, insula, ACC, vmPFC, hippocampus, locus coeruleus) with a slow stress layer | 6 | [fa](anxiety/atrin-hojjat-anxiety.pdf) · [en](anxiety/atrin-hojjat-anxiety-en.pdf) |
| [`dmn/`](dmn) | Default mode network | Review only | – | [fa](dmn/atrin-hojjat-dmn.pdf) · [en](dmn/atrin-hojjat-dmn-en.pdf) |
| [`limbic/`](limbic) | Limbic networks | Review only | – | [fa](limbic/atrin-hojjat-limbic.pdf) · [en](limbic/atrin-hojjat-limbic-en.pdf) |
| [`decision/`](decision) | Decision making | Low-rank recurrent network with a collicular commitment latch | 6 | [fa](decision/atrin-hojjat-decision.pdf) · [en](decision/atrin-hojjat-decision-en.pdf) |
| [`temp-bd-mdd-ad/`](temp-bd-mdd-ad) | Feasibility study: one model for chronic stress → anxiety → depression, and bipolar episodes | Prototype "U1" built from the bipolar and depression models plus slow plasticity variables | Probes + 3 | [walkthrough](temp-bd-mdd-ad/walkthrough/index.html) |

The study in `temp-bd-mdd-ad/` is a working folder, not a finished report. Its prototype was frozen before the target
simulations and failed all three targets; `simulations/prototype/REPORT.md` explains why and what a second version
would need.

## Layout of a report folder

```
<topic>/
├── atrin-hojjat-<topic>.tex       Persian main file (XeLaTeX + xepersian)
├── atrin-hojjat-<topic>-en.tex    English main file
├── sections-fa/, sections-en/     one file per section, \input by the main files
├── references.bib                 merged bibliography (built from bib/ by tools/mergebib.py)
├── figures/
│   ├── sim/                       figures written by the simulations
│   ├── artifact/                  figures from the source literature-review document
│   └── drawn/                     schematic figures drawn with matplotlib
├── simulations/
│   ├── run_all.py                 runs every simulation and writes results/
│   ├── shell.nix                  Python environment (numpy, scipy, matplotlib)
│   └── results/                   JSON output and macros.tex
├── notes/                         source review document, PubMed abstracts, design notes
├── tools/                         bibliography fetching (Crossref by DOI) and Persian line-breaking helpers
├── SPEC.md                        outline, model and writing conventions (where present)
└── fonts/                         Vazirmatn (SIL Open Font License 1.1)
```

The early reports (`adhd/`, `perfectionism/`) keep their sections inside the main `.tex` files instead of
`sections-*/`.

## Data

No experimental recordings are used. The inputs are:

- **Literature.** Each report starts from a literature-review document kept in `notes/` (as Markdown), checked
  against PubMed abstracts (`notes/abstracts.txt`). Bibliography entries with a DOI were fetched from Crossref.
- **Published numbers.** Effect sizes, prevalence figures and imaging results from the cited papers serve as targets
  that the simulations are compared with. Each report states where its model matches the data and where it does not.
- **Simulation output.** `simulations/results/` holds the JSON output of every simulation and `macros.tex`. Every
  simulation number in the text is a `\Sim...` macro read from that file, so re-running the simulations updates both
  language versions.

## Building

```sh
cd <topic>
latexmk atrin-hojjat-<topic>.tex       # Persian; .latexmkrc selects XeLaTeX and runs biber
latexmk atrin-hojjat-<topic>-en.tex    # English

cd simulations
nix-shell --run "python run_all.py"            # re-run the simulations (minutes to about half an hour)
nix-shell --run "python run_all.py --macros"   # only rewrite macros.tex from the saved JSON
```

Without Nix, any Python 3 with numpy, scipy and matplotlib works. The probes in `temp-bd-mdd-ad/` import the models
from `../bpd/simulations` and `../mdd/simulations`, so keep the folders side by side.

## Author

Atrin Hojjat
