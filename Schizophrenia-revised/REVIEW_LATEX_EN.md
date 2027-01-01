# Review of the English LaTeX against FINDINGS.md (2027-01-01, checked 21:02 to 21:05 UTC)

Final check. Both editions now include section 07 and the scanner results. The notes below record the earlier review.

**Original verdict. `sections-en/07-thalamus.tex` does not exist, so claim H8, the thalamus results and `sec:thalamus` are missing.**
**The nine sections that exist agree with FINDINGS.md on every [rev] line checked; one [supp] tag is missing and the rest is small.**

File times read (UTC): 00 20:50:35, 01 20:45:00, 02 20:55:32, 03 20:55:32, 04 20:46:11, 05 20:51:22, 06 20:59:28, 08 20:50:35, 09 20:55:32. 07 absent at 21:04.

## 1. Blocker: section 07 is missing

The main file loads it with `\InputIfFileExists`, so the build succeeds without it and shows no error. `\ref{sec:thalamus}` is undefined at 01:38, 02:68, 03:159, 03:189, 05:207 and 09:40. The abstract, introduction and conclusion state thalamus results that no section shows.

Fix: write `sections-en/07-thalamus.tex` with `\section{Thalamus}\label{sec:thalamus}`. From FINDINGS section 4 it needs:
- the fixed contrast and the drop rules (03 points here for both);
- COBRE raw and centred correlations, d and p;
- excess occupancy and dwell over surrogates showing no group difference (drop rule (i));
- UCLA: same sign, smaller, p = .26 with scanner as covariate, **did not replicate**, data globally regressed and unscrubbed, inside-scanner d;
- vigilance proxies cannot rule out a constant difference in alertness;
- the figures `thalamus_{cobre,ucla}_{effects,halves,observed_expected}.png`.

## 2. [supp] number not called post hoc

`02-data.tex:58` "In it \num{\suppMedPat} of the \num{\nPatUcla} patients analysed and ..."
Replace the start with: `In it (a post hoc count) \num{\suppMedPat} of the \num{\nPatUcla} patients analysed and`
This also makes the claim at 09 ("marked post hoc wherever they are quoted") true.

## 3. H7b leaves out the scanner split for the tuned and pooled gains

`05-replication.tex:187`, after the sentence ending "...in the quieter half $p=\num{\xTunedGainLowMotionTransferP}$." add:

`Inside the scanners the tuned difference is \num{\xTunedGainScanATransfer} ($p=\num{\xTunedGainScanATransferP}$) and \num{\xTunedGainScanBTransfer} ($p=\num{\xTunedGainScanBTransferP}$), and the pooled difference \num{\xPooledGainScanATransfer} ($p=\num{\xPooledGainScanATransferP}$) and \num{\xPooledGainScanBTransfer} ($p=\num{\xPooledGainScanBTransferP}$), all post hoc.`

## 4. Small

- `05-replication.tex:96` "This claim did not replicate." Use the pre-stated wording: `This claim is dropped in transfer by the pre-stated rule.`
- `05-replication.tex:204` "did not replicate and is dropped." Replace with: `did not replicate: it is dropped in transfer by the pre-stated rule, although the rule is not met within UCLA.`
- `00-abstract.tex`, thalamus sentence: after "with scanner as covariate" inside the parenthesis add `, on globally regressed, unscrubbed data`.
- `04-gain.tex:151` "added after the review" becomes `run post hoc, after the review`.
- `05-replication.tex:78` and `:163` "Seven" / "seven" are typed by hand: use `\num{\xLowAcN}` (reword 78 so it does not start with a number: `A further \num{\xLowAcN} UCLA scans have ...`).
- `05-replication.tex:190` "COBRE does not show it ($p=.80$ on cortex)": correct as labelled. FINDINGS quotes .75 (114 regions, `\xVarMinusPooledAdjCobreP`). Change only if both languages should quote the FINDINGS value.

## Checked, no problem found

- H3 (dropped in transfer, 20 components named as pre-specified), H7b unresolved, thalamic difference "did not replicate", UCLA medication, 4 s results, limits (ghost flag, seven scans, unscrubbed thalamus, slice timing), deviations (mechanistic not run on UCLA, `supplement.py` post hoc).
- No sentence claims directed coupling, an illness mechanism or clinical use.
- Macros used in the nine sections: all defined; the values compared with FINDINGS match (apart from the note on .80/.75 above).
- All `\cite` keys are in `references.bib`; all `\includegraphics` files are in `figures/`; the only missing label is `sec:thalamus`.
- Not checked: section 07, the Persian sections, the built PDF.
