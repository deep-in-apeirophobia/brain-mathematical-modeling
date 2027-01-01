# Citation keys (`references.bib`)

Cite with `\cite{key}`. The number in the first column is the item of `REFERENCES.md`, whose notes say what each
source supports. Keys will not be renamed; entries may only be added.

| # | Key | First author | Year | Topic |
|---|-----|--------------|------|-------|
| 1 | `bellec2016cobre` | Bellec | 2016 | COBRE release preprocessed with NIAK 0.17 (figshare dataset; 72 patients, 74 controls; CC BY 4.0) |
| 2 | `poldrack2016phenome` | Poldrack | 2016 | UCLA CNP data descriptor (130 controls, 50 schizophrenia; resting scan 304 s) |
| 3 | `gorgolewski2017preprocessed` | Gorgolewski | 2017 | fMRIPrep derivatives of UCLA CNP (265 participants) |
| 4 | `bilder2020ucla` | Bilder | 2020 | OpenNeuro dataset ds000030 (CC0) |
| 5 | `bryant2024signatures` | Bryant | 2024 | paper behind the Zenodo UCLA release (82 regions, ICA-AROMA + 2P + GMR) |
| 5 | `bryant2023data` | Bryant | 2023 | the Zenodo data record itself (used for the UCLA thalamus) |
| 6 | `schaefer2018parcellation` | Schaefer | 2018 | the 100-parcel cortical parcellation |
| 7 | `deco2014local` | Deco | 2014 | large-scale model with local feedback inhibition regulated to balance long-range excitation |
| 8 | `deco2013resting` | Deco | 2013 | derivation of the dynamic mean field model |
| 9 | `lariviere2021enigma` | Larivière | 2021 | ENIGMA Toolbox (source of the structural connectivity used by the mechanistic model) |
| 10 | `mitra2014lag` | Mitra | 2014 | lag structure in resting fMRI, about 1 s, attributed to neuronal processes |
| 11 | `raut2021waves` | Raut | 2021 | global waves tied to arousal, propagating from somatomotor/visual to association cortex |
| 12 | `gu2021waves` | Gu | 2021 | activity waves along the cortical hierarchy (abstract only; no region names) |
| 13 | `tong2019systemic` | Tong | 2019 | systemic low-frequency haemodynamic signal moving with blood, delays of seconds |
| 14 | `murphy2009global` | Murphy | 2009 | global signal regression forces correlations to sum to a negative value |
| 15 | `woodward2012thalamocortical` | Woodward | 2012 | thalamus: less prefrontal, more motor/somatosensory connectivity in schizophrenia |
| 16 | `anticevic2014thalamocortical` | Anticevic | 2014 | thalamic over-connectivity with sensory-motor cortex in schizophrenia |
| 17 | `power2012motion` | Power | 2012 | motion artefacts in connectivity; framewise displacement 0.5 mm scrubbing |
| 18 | `wong2013vigilance` | Wong | 2013 | global-signal amplitude correlates negatively with EEG vigilance |
| 19 | `tagliazucchi2014wakefulness` | Tagliazucchi | 2014 | a third of resting-scan participants lose wakefulness within 3 min |
| 20 | `winkler2014permutation` | Winkler | 2014 | permutation inference for the general linear model with nuisance effects |
| 21 | `liegeois2017interpreting` | Liégeois | 2017 | first-order AR models explain temporal FC fluctuations better than static FC |
| 22a | `ford2005delayed` | Ford | 2005 | delayed haemodynamic responses in schizophrenia (task fMRI, 12 per group) |
| 22b | `roder2010antipsychotics` | Röder | 2010 | review: antipsychotics and the BOLD signal, no general effect |
| 23 | `prichard1994surrogate` | Prichard | 1994 | multivariate phase-randomised surrogates |
| 24 | `bellec2010bootstrap` | Bellec | 2010 | the reference the COBRE release cites for NIAK |
| 24 | `niak017` | SIMEXP | 2016 | NIAK 0.17.0 source code (scrubbing rule read from it) |

Wording fixed by the notes at the end of `REFERENCES.md`:

- 20 (`winkler2014permutation`): cite for permutation inference in a linear model with nuisance covariates. The
  abstract does not name Freedman-Lane, so write "the Freedman-Lane procedure, in the permutation framework
  of~\cite{...}", not "recommended by".
- 21 (`liegeois2017interpreting`): "first-order autoregressive models explain temporal fluctuations of functional
  connectivity better than static connectivity", not "capture much of resting fMRI dynamics".
- 22 (`ford2005delayed`, `roder2010antipsychotics`): weak support, task fMRI and a review. Write "may", never "does".
  Neither is about resting fMRI or cerebrovascular reactivity.
- 24 (`niak017`, `bellec2010bootstrap`): the NIAK pipeline default flags a frame with displacement above 0.5 mm
  together with 1 frame before and 3 after at 2 s (3 s before, 6 s after). This differs from Power's 1 back,
  2 forward. It is not confirmed that the COBRE release used the default window.
- 10 (`mitra2014lag`): do not write "reproducible"; the paper attributes lags to neuronal processes.
- 12 (`gu2021waves`): do not name sensorimotor or default-mode regions for this source.
- 2 (`poldrack2016phenome`): use the paper's counts (130, 50, 49, 43; 272), not the OpenNeuro description's.
