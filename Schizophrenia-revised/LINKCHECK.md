# Link check, 2027-01-01

**Verdict: all links resolve. No broken DOIs or URLs, and no first-author or year mismatches against Crossref or DataCite. All DOIs in the bib, template and REFERENCES.md agree.**

## Broken or mismatched

None.

Notes (not errors):

| Where | Item | Note |
|---|---|---|
| references.bib, `anticevic2014thalamocortical` | year 2014 | Crossref lists 2013 (online) and 2014 (print). The bib uses the print year, which matches REFERENCES.md item 16. |
| references.bib, `schaefer2018parcellation` | year 2018 | Crossref lists 2017 (online) and 2018 (print). The bib uses the print year, which matches REFERENCES.md item 6. |
| references.bib, `roder2010antipsychotics` | first author | Crossref stores the family name as "H. Roder" (given name "Christian"). The surname matches the bib's Röder. This is a Crossref metadata quirk. |
| references.bib, `niak017` | year 2016 | Not a DOI, so there is no Crossref record. Not checked against the GitHub tag date. |

## Counts

- Distinct DOIs checked: 26. All resolve (Crossref for 23, DataCite for 3: figshare, Zenodo, OpenNeuro). Each is used in the template, REFERENCES.md or both.
- Non-DOI URLs checked: 2. `https://openneuro.org/datasets/ds000030` returned 200 (template.html). `https://github.com/SIMEXP/niak/tree/v0.17.0` returned 200 (REFERENCES.md, references.bib).
- Total distinct targets checked: 28.
- Cross-check: every DOI in references.bib is in REFERENCES.md (0 missing). Every DOI in report/template.html is in REFERENCES.md (0 missing).
- doi.org URLs were checked through the Crossref or DataCite API, not by following the redirect. No request was retried, because none failed.
