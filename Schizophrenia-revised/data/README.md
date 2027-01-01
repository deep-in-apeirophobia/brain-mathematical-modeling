# Data

Small files derived from public downloads. The originals are not stored here, and everything that holds one row
or one series per participant is kept out of git by `../.gitignore` and `ucla_zenodo/.gitignore`.

| File | What | Built by | In git |
| --- | --- | --- | --- |
| `cobre_ts.npz`, `subjects.csv` | COBRE regional series (146 people x 150 frames x 116 regions; 97 pass inclusion) and the subject table | `prepare.py` | no |
| `connectome.npz` | HCP group structural connectome, 114 regions in the COBRE order, names, networks, centroids | `prepare.py` | yes |
| `surface.npz` | fsaverage5 surfaces with the Schaefer-100 parcellation | `prepare.py` | yes |
| `ucla/ucla_ts.npz`, `ucla/ucla_subjects.csv` | UCLA CNP cortical series (172 people x 152 frames x 100 parcels; 162 pass inclusion) | `prepare_ucla.py`, see [README_ucla.md](README_ucla.md) | no |
| `ucla/ucla_deep_ts.npz` | deep structures for 18 UCLA people only; not used in any result | `prepare_ucla.py build_deep` | no |
| `ucla/medication.tsv` | the dataset's medication table; only counts are reported | `../supplement.py` | no |
| `ucla_zenodo/ucla_zenodo_ts.npz` | UCLA CNP series in 82 FreeSurfer regions with the thalamus, global signal already regressed by the release's authors | `ucla_zenodo/prepare_ucla_zenodo.py`, see [README_ucla_zenodo.md](README_ucla_zenodo.md) | no |

## Sources and licences

| Data | Source | Licence |
| --- | --- | --- |
| COBRE, preprocessed with NIAK | [figshare 4197885](https://doi.org/10.6084/m9.figshare.4197885.v1) | CC BY-NC |
| UCLA CNP (LA5c), fMRIPrep derivatives | [OpenNeuro ds000030](https://openneuro.org/datasets/ds000030); [Poldrack et al. 2016](https://doi.org/10.1038/sdata.2016.110); [Gorgolewski et al. 2017](https://doi.org/10.12688/f1000research.11964.2) | CC0 |
| UCLA CNP series with the thalamus | [Bryant et al. 2024](https://doi.org/10.1371/journal.pcbi.1012692), [Zenodo 10431855](https://doi.org/10.5281/zenodo.10431855) | CC BY 4.0 |
| HCP group connectome | [ENIGMA Toolbox](https://github.com/MICA-MNI/ENIGMA), [Larivière et al. 2021](https://doi.org/10.1038/s41592-021-01186-4) | BSD 3-Clause |
| Schaefer parcellation | CBIG, [Schaefer et al. 2018](https://doi.org/10.1093/cercor/bhx179) | MIT |
| Deep structures in COBRE | Neuromorphometrics labels in [SPM](https://github.com/spm/spm/tree/main/tpm) | CC BY-NC |

## Rebuild

COBRE, connectome and surfaces: put the downloads in one folder as `cobre/` (figshare 4197885), `enigma/` (CSV
files of the ENIGMA Toolbox) and `atlas/` (Schaefer-100 from CBIG, Neuromorphometrics labels from SPM), then

```sh
uv run --no-project --with nibabel,nilearn,numpy,pandas python prepare.py DOWNLOADS
```

`prepare.py` is the script of the earlier report, unchanged; it also writes `enigma.npz`, which this project does
not use. UCLA: the commands are at the end of [README_ucla.md](README_ucla.md) and
[README_ucla_zenodo.md](README_ucla_zenodo.md).

## Cleaning, in one paragraph

COBRE: the NIAK release, regional means in 6 mm volumes; an intercept, slow drifts, six motion parameters, white
matter and ventricle signals regressed out on kept frames; frames with framewise displacement above 0.5 mm removed
with one frame before and two after; people with fewer than 60 kept frames excluded; no global signal regression.
UCLA: the same steps on the fMRIPrep confounds, with regional means on the fsaverage5 surface, cortex only, no
smoothing. Every difference between the two pipelines is listed in README_ucla.md.
