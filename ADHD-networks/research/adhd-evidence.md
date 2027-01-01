# ADHD in large-scale brain networks: what is established and what is only repeated

Research note for the whole-brain simulator. Written 2027-01-01. No clinical advice is intended or implied.

**How citations were checked.** Every paper below was looked up on PubMed on 2027-01-01 and its abstract read (authors, year, journal, sample size, main result). Numbers come from those abstracts unless a full-text source is named. "Verified: abstract" means the claim is in the abstract. "Verified: full text" means I read the passage in the PubMed Central full text. Claims I could not check are marked UNVERIFIED.

## Short answer

- **Established, but small:** slightly smaller subcortical volumes and cortical surface area in children (Cohen's d about −0.1 to −0.2), absent or non-significant in adults; more variable reaction times (Hedges' g 0.76 in children, 0.46 in adults); a highly polygenic genetic basis.
- **Real in youth, but very small:** weaker anticorrelation between the default network and attention networks at rest (d = 0.14 to 0.17 in 1,301 matched pairs), and altered striatal connectivity (d ≤ 0.15). Both come from children and adolescents; neither has an adult replication of that size.
- **Repeated but weak:** a fixed map of task under-activation in fronto-striatal regions; reduced default-mode suppression as a stable trait; a dopamine transporter abnormality; a noradrenaline abnormality. Each has early positive studies, and each fails, reverses or shrinks in the largest or best-controlled analyses.
- **For the simulator:** adult ADHD-versus-control differences in task activation maps should be expected to be small or null. On the UCLA dataset itself, the one published stop-signal comparison found no group difference in activation.

## 1. Task fMRI meta-analyses

| Meta-analysis | Studies | Method | Main result |
| --- | --- | --- | --- |
| [Dickstein 2006](https://doi.org/10.1111/j.1469-7610.2006.01671.x) | 16 | ALE | Lower activation in anterior cingulate, dorsolateral and inferior prefrontal cortex, basal ganglia, thalamus, parietal cortex |
| [Cortese 2012](https://doi.org/10.1176/appi.ajp.2012.11101521) | 55 (39 child, 16 adult) | ALE, mapped to 7 networks | Children: lower in frontoparietal and ventral attention; higher in default, ventral attention, somatomotor. Adults: lower in frontoparietal; higher in visual, dorsal attention, default |
| [Hart 2012](https://doi.org/10.1016/j.neubiorev.2012.08.003) | 11 timing studies (150 ADHD, 145 controls) | SDM | Lower in left inferior prefrontal/insula, cerebellum, left inferior parietal |
| [Hart 2013](https://doi.org/10.1001/jamapsychiatry.2013.277) | 21 inhibition data sets (287 vs 320); 13 attention (171 vs 178) | SDM | Inhibition: lower in right inferior frontal, supplementary motor area, anterior cingulate, striatum, thalamus. Attention: lower in right dorsolateral prefrontal, posterior basal ganglia, thalamus, parietal |
| [McCarthy 2014](https://doi.org/10.1017/S0033291713001037) | 20 (334 vs 372); go/no-go, stop, n-back | SDM | Lower frontal activation in all three tasks; medication exposure and washout length changed the result |
| [Lei 2015](https://doi.org/10.1037/neu0000200) | 23 response-inhibition studies | ALE | Lower in supplementary motor area, insula, caudate, precentral; higher in postcentral, inferior frontal, precuneus. Caudate reduction larger in children |
| [Samea 2019](https://doi.org/10.1016/j.neubiorev.2019.02.011) | 96 structural and functional, 1,914 unique participants, children and adolescents only | ALE, current best-practice thresholds | **No significant convergence** in the pooled analysis, by modality, or by direction. Only restricted sub-analyses survived: left pallidum/putamen (task fMRI, neutral stimuli) and left inferior frontal gyrus (males only) |
| [Yu 2023](https://doi.org/10.3389/fpsyt.2022.1070142) | 36 fMRI, 29 morphometry | SDM | Lower activation in frontal-temporal regions, right postcentral gyrus, left insula |
| [Tamon 2024](https://doi.org/10.1176/appi.ajp.20230270) | 243 (ADHD and autism combined); 3,084 ADHD, 2,654 autism, 6,795 controls | ALE, tasks matched by cognitive domain | ADHD-specific: higher amygdala, lower globus pallidus. Shared with autism: lower middle frontal gyrus, parahippocampal gyrus, insula |

All rows: verified from the abstract.

**Where they conflict.**

- The early analyses (2006 to 2015) agree on "less frontal and striatal activation". Samea 2019, with six times more studies than Dickstein and stricter thresholds, found nothing in the pooled analysis. Its authors attribute this to heterogeneous samples, designs, preprocessing and statistics.
- The inferior frontal gyrus is lower in Hart 2013 and **higher** in Lei 2015, for the same cognitive function (response inhibition).
- Cortese 2012 found default-network hyperactivation. Hart 2013 and McCarthy 2014 report only reductions. Tamon 2024, the largest, reports neither the classic right inferior frontal deficit nor a default-network effect in its abstract; its ADHD-specific findings are amygdala and pallidum.
- Samea covered children and adolescents only. It does not directly test the adult maps in Cortese 2012.

**Likely reasons.**

- Task mix. Cortese 2012 states that dysfunction "largely reflected task features". Pooling go/no-go, n-back, timing and reward tasks averages different maps.
- Sample size. Hart 2013's inhibition analysis averages about 14 patients per data set (287/21).
- Medication. McCarthy 2014 and Hart 2012 both found that treatment history moved frontal results; Hart 2013 found it moved caudate results.
- Age. Hart 2013: supplementary motor area and basal ganglia were under-activated only in children, inferior frontal cortex and thalamus only in adults.
- Method. Coordinate-based methods use only reported peaks, so they inherit each study's threshold and cannot see sub-threshold or null results. ALE and SDM also differ: SDM uses the sign of effects and was used with more lenient thresholds in the earlier papers (my reading of the methods as described in the abstracts, not a tested claim).

A "Cortese 2021 umbrella review" of task fMRI was named in the brief. I did not find one. Cortese 2021 is a resting-state meta-analysis (section 2). UNVERIFIED that any such task-fMRI umbrella review exists.

## 2. Default-mode interference

**The hypothesis.** [Sonuga-Barke and Castellanos 2007](https://doi.org/10.1016/j.neubiorev.2007.02.005) proposed that very-low-frequency (<0.1 Hz) default-network activity persists into task periods and produces periodic lapses. This is a theory paper with no new data. Verified: abstract.

**Early support, all small samples.**

- [Castellanos 2008](https://doi.org/10.1016/j.biopsych.2007.06.025): 20 adults with ADHD, 20 controls, resting state. Reduced negative coupling between dorsal anterior cingulate and precuneus/posterior cingulate (p < .0004 corrected), and reduced connectivity within the default network.
- [Fassbender 2009](https://doi.org/10.1016/j.brainres.2009.02.070): 12 children with ADHD, 13 controls. Less medial prefrontal deactivation as working-memory load rose; less deactivation went with more variable reaction times.
- [Peterson 2009](https://doi.org/10.1176/appi.ajp.2009.08050724): 16 youths with ADHD (known stimulant responders), 20 controls, Stroop task. Off medication, less suppression of ventral anterior cingulate; on medication, suppression matched controls.
- [Liddle 2011](https://doi.org/10.1111/j.1469-7610.2010.02333.x): 18 children with ADHD (methylphenidate responders), 18 matched controls, go/no-go. Off medication with low incentive, default-network deactivation was attenuated. With high incentive the groups did not differ. On methylphenidate there was no attenuation in either condition.

All verified from abstracts. Note what Liddle 2011 implies for a model: the deficit is **state-dependent**. It disappears with incentive alone. A fixed "weaker default-mode suppression" parameter does not describe it; a suppression strength that depends on motivation or salience does.

**Replication in large samples.**

- [Cortese 2021](https://doi.org/10.1016/j.jaac.2020.08.014), preregistered: 30 resting-state studies, 1,094 ADHD and 884 controls. **No significant spatial convergence** of hyper- or hypo-connectivity, including in child-only and non-medication-naive sensitivity analyses. Verified: abstract.
- [Sutcubasi 2020](https://doi.org/10.1080/15622975.2020.1775889): 20 seed-based studies, 944 ADHD and 1,121 controls, a different method (multilevel kernel density). Found reduced connectivity in the default-network core and, in children and adolescents only, reduced connectivity between default and control, affective and salience networks. Verified: abstract. This directly disagrees with Cortese 2021 on largely the same literature. The difference is method and what counts as convergence (network-level versus voxel-level).
- ADHD-200 competition: on 973 participants, a classifier using only site, age, sex, handedness and IQ reached 62.52% accuracy and beat every imaging-based entry from 21 teams ([Brown 2012](https://doi.org/10.3389/fnsys.2012.00069)). Verified: abstract. Resting-state connectivity carried little diagnostic signal beyond demographics.
- [Norman 2023](https://doi.org/10.1038/s41386-022-01408-z), mega-analysis of several large cohorts with one processing pipeline: 1,301 youths with ADHD and 1,301 controls matched 1:1 on in-scanner motion and demographics (mean age 10.86). ADHD went with **less anticorrelation** between the default network and the salience/ventral attention network (d = 0.14), the somatomotor network (d = 0.14) and the dorsal attention network (d = 0.17). Robust to comorbidity and stimulant medication. The same pattern appeared for ADHD traits in 10,113 youths (partial r = 0.06). Verified: abstract. This is the best evidence for the hypothesis, and it is the direction Castellanos 2008 reported. The authors call the effects "small, indicating subtle group differences".
- [Norman 2025](https://doi.org/10.1038/s44220-025-00431-5), 2,026 ADHD and 2,409 neurotypical youths aged 6 to 19: default-to-dorsal-attention hyperconnectivity again, in both ADHD and autism, so it is not specific to ADHD. Effect sizes described as small. Verified: abstract.
- [Norman 2024](https://doi.org/10.1176/appi.ajp.20230026), mega-analysis of six data sets: 1,696 youths with ADHD, 6,737 controls, four subcortical seeds. ADHD showed **greater** connectivity between striatal seeds and temporal, fronto-insular and supplementary motor regions, and between amygdala and dorsal anterior cingulate. Robust to motion matching. **Largest peak effect d = 0.15.** Verified: abstract. The full text acknowledges ABCD as a data source; I did not list the other five cohorts.
- ABCD task fMRI, children aged 9 to 10: the best model predicting ADHD symptoms from working-memory activation explained **2%** of variance out of sample. It used reduced activation in task-positive regions and reduced deactivation in task-negative regions. Inhibition and reward tasks gave no generalizable model ([Owens 2021](https://doi.org/10.1038/s41398-020-01192-8)). Verified: abstract.

**Verdict.** The hypothesis has replicated in direction and shrunk in size. Two large-sample results agree with it: less default-network anticorrelation at rest (Norman 2023, d = 0.14 to 0.17) and less task-negative deactivation under working-memory load (Owens 2021, 2% of variance). Against it: the coordinate-based meta-analysis finds no spatial convergence (Cortese 2021), and imaging added nothing to demographics for classification (Brown 2012). These are compatible. An effect of d = 0.15 is real at n = 2,602 and invisible at n = 40, which is the size of most studies a coordinate meta-analysis pools. Castellanos 2008 (20 + 20) could not have detected an effect that small, so its reported significance most likely overstated the true size. All the large-sample evidence is from children and adolescents. For adults there is only the original small study.

## 3. Structure

- **Subcortical, ENIGMA-ADHD** ([Hoogman 2017](https://doi.org/10.1016/S2215-0366(17)30049-4)): 1,713 ADHD, 1,529 controls, 23 sites, ages 4 to 63. Cohen's d: accumbens −0.15, amygdala −0.19, caudate −0.11, hippocampus −0.11, putamen −0.14, intracranial volume −0.10. **Pallidum (p = 0.95) and thalamus (p = 0.39) did not differ.** Children (<15 years) versus adults (>21): accumbens −0.19 vs −0.10, amygdala −0.18 vs −0.14, caudate −0.13 vs −0.07, hippocampus −0.12 vs −0.06, putamen −0.18 vs −0.08, intracranial volume −0.14 vs 0.01. Case-control differences in adults were non-significant. Stimulant use and comorbidity did not change results. Verified: abstract.
- **Cortical, ENIGMA-ADHD** ([Hoogman 2019](https://doi.org/10.1176/appi.ajp.2019.18091033)): 2,246 ADHD, 1,934 controls, 36 centres. Children had lower surface area, mainly frontal, cingulate and temporal; largest effect total surface area, **d = −0.21**. No surface-area or thickness difference in adolescents or adults. Verified: abstract.
- **ABCD** ([Bernanke 2022](https://doi.org/10.1016/S2215-0366(21)00505-8)): 949 ADHD, 9,787 without, ages 9 to 10. Only 11 of 79 measures differed after correction, d from −0.11 to −0.06. Verified: abstract.
- **Maturation delay** ([Shaw 2007](https://doi.org/10.1073/pnas.0707741104)): 223 ADHD, 223 controls, 824 scans. Median age at which half the cortical points reached peak thickness was 10.5 years in ADHD and 7.5 in controls, most delayed in prefrontal cortex. Verified: abstract. This is a single-cohort result; the ENIGMA age pattern (effects in children, not adults) fits it but does not test the three-year figure.

The consequence for an adult data set: no structural group difference should be assumed.

## 4. Dopamine, noradrenaline, stimulants, variability

- **PET** ([Volkow 2009](https://doi.org/10.1001/jama.2009.1308)): 53 never-medicated adults with ADHD, 44 controls. Lower dopamine transporter and D2/D3 receptor availability in left accumbens, midbrain and caudate (for example accumbens transporter 0.63 vs 0.71, p = .004). Receptor availability correlated with attention ratings at r = 0.31 to 0.35. Verified: abstract.
- **Conflict on transporter density** ([Fusar-Poli 2012](https://doi.org/10.1176/appi.ajp.2011.11060940)): 9 PET and SPECT studies, 169 ADHD, 173 controls. Pooled, striatal transporter density was **14% higher** in ADHD, the opposite of Volkow 2009, with large heterogeneity. Meta-regression: density was higher in previously medicated patients and lower in drug-naive ones. Verified: abstract. So the sign of the "ADHD effect" tracks stimulant exposure.
- **Genetics.** [Demontis 2019](https://doi.org/10.1038/s41588-018-0269-7): 20,183 cases, 35,191 controls, 12 loci. [Demontis 2023](https://doi.org/10.1038/s41588-022-01285-8): 38,691 cases, 186,843 controls, 27 loci, 76 candidate genes enriched for early brain development; 84 to 98% of ADHD-influencing variants are shared with other psychiatric disorders. Risk was associated with several neuronal subtypes including midbrain dopaminergic neurons. Verified: abstracts. The 2019 full text states that "the significant loci do not coincide with candidate genes proposed to play a role in ADHD" and that of nine previously proposed candidate genes only SLC9A9 showed weak association (p = 3.4 × 10⁻⁴); the gene set "dopamine receptor binding" was nominally associated (p = 0.0010) but did not survive correction. Verified: full text. I did not check which nine genes were tested, so that the list includes the dopamine transporter and D4 receptor genes is UNVERIFIED.
- **Stimulant effect on activation** ([Rubia 2014](https://doi.org/10.1016/j.biopsych.2013.10.016)): 14 fMRI data sets, 212 children. Stimulants most consistently increased right inferior frontal cortex/insula activation; putamen only at a lenient threshold. In the paper's own trial (20 adolescents), methylphenidate had no effect on working-memory networks. Verified: abstract.
- **Variability.** [Kofler 2013](https://doi.org/10.1016/j.cpr.2013.06.001), 319 studies: reaction-time variability is higher in ADHD (Hedges' g = 0.76 children and adolescents, 0.46 adults), reduced by stimulants (g = −0.74). Mean reaction time is not slower once variability is accounted for. **Not specific:** adolescents and adults with ADHD were indistinguishable from clinical control groups, children only slightly more variable (g = 0.25). [Karalunas 2014](https://doi.org/10.1111/jcpp.12217): the variability is explained by the ex-Gaussian tail parameter and by slower drift rate (d = 0.63 to 0.99), plus a smaller non-decision-time difference (d = 0.32). Verified: abstracts.
- **Noradrenaline.** Two PET studies of the noradrenaline transporter in adults disagree. [Vanicek 2014](https://doi.org/10.1001/jamapsychiatry.2014.1226): 22 medication-free adults with ADHD without comorbidity, 22 matched controls; **no difference** in any region, including thalamus and the midbrain/pons region that contains the locus coeruleus (F < 0.01, p = .96), and no relation to symptom severity. [Ulke 2019](https://doi.org/10.1038/s41398-019-0619-y): 20 adults with ADHD, 20 controls, a different tracer; reduced availability in right fronto-parietal-thalamic-cerebellar regions (p = .002). Verified: abstracts. Two studies of about 20 per group with opposite conclusions do not establish a noradrenaline difference. The "global gain" idea otherwise rests on drug pharmacology and on the drift-rate findings above.

## 5. The UCLA CNP data set (OpenNeuro ds000030)

Source: [Poldrack 2016](https://doi.org/10.1038/sdata.2016.110), full text read on PubMed Central.

- **Who.** 130 healthy adults, 50 schizophrenia, 49 bipolar, **43 ADHD** (Table 1: 17 predominantly inattentive, 19 combined, 7 predominantly hyperactive-impulsive). Ages 21 to 50. Right-handed. The [preprocessed release](https://doi.org/10.12688/f1000research.11964.2) (Gorgolewski 2017) covers 265 participants and includes unthresholded group and single-subject statistical maps for every task. Verified: abstract.
- **Recruitment.** Controls by community advertisement in Los Angeles. Patients by a separate route: outreach to clinics and online portals. Recruitment route is therefore confounded with group.
- **Diagnosis.** DSM-IV-TR by SCID-I plus an Adult ADHD Interview derived from the K-SADS. Controls were excluded for sub-threshold ADHD (4 or more symptoms) or ADHD medication in the past 12 months.
- **Medication.** "Stable medications were permitted for the patients." **The data descriptor describes no washout.** Urine screening covered cocaine, methamphetamine, morphine, THC and benzodiazepines.
- **Comorbidity.** 81% of patients (all three groups together) had at least one comorbid diagnosis. The ADHD-only figure is in the descriptor's Table 2 and `phenotype/scid.tsv`; I did not extract it.
- **Tasks.** Balloon analog risk task, paired-associate memory encoding and retrieval, stop signal, spatial working memory capacity (SCAP), task switching, breath holding, and a 304-second eyes-open rest scan. One run per task.

**Published ADHD-versus-control task results from this cohort.**

- [Congdon 2014](https://doi.org/10.1016/j.pscychresns.2014.02.002), stop-signal task, 35 adults with ADHD and 62 controls recruited through the CNP: **no difference in task performance and no difference in neural activation.** Within ADHD, the 25 currently taking psychostimulants showed less stopping-related activation than the 10 who were not. Verified: abstract; recruitment through CNP verified in full text. The medicated participants were on a stable dose of amphetamine, lisdexamfetamine or extended-release methylphenidate; I found no statement in the full text that doses were withheld on the scan day. This is a subset of the cohort, analysed before the public release. So in this cohort the medication effect within ADHD is larger than the ADHD-versus-control effect.
- [Hudgins 2025](https://doi.org/10.1007/s11682-025-01006-9) used ds000030 (31 ADHD, 39 controls after their selection) and reports abnormal functional connectivity among 115 default and salience regions in ADHD at rest and during the working-memory task. Verified: abstract. This is connectivity, not an activation map, and the abstract gives no effect size; with 115 regions and 31 patients I rate it exploratory.
- [Romer 2026](https://doi.org/10.1016/j.bpsc.2025.11.010) analysed SCAP, task-switching and stop-signal activation in 257 CNP adults, but against a general psychopathology factor across all diagnoses, not ADHD versus controls. Higher scores went with greater posterior cerebellar activation (R² 0.078 to 0.108). Verified: abstract.
- I found no published ADHD-versus-control comparison of SCAP, task-switching or risk-task **activation maps** on ds000030. Searched: PubMed for "Neuropsychiatric Phenomics" with ADHD (12 results, mostly classification and resting-state papers) and one web search. This is an absence in a short search, not proof that none exists.
- Section 02 of today's internal review reports the behaviour: SCAP accuracy on answered trials was 85.2% and 84.7% in ADHD versus 88.2% and 84.6% in controls at 1.5 and 4.5 seconds, and the omission difference (6.85% versus 2.28%) is driven by four ADHD runs.

**Implication.** 43 adults, some on stimulants, with no washout, against a differently recruited control group, in an age range where ENIGMA finds no structural difference and the one published activation comparison is null. A model that "reproduces the ADHD-versus-control pattern" on this data set may be fitting noise, medication, or recruitment. The group contrast needs a permutation null and a medication covariate before any parameter is interpreted.

## 6. Candidate model parameters

| Parameter | Strongest support | Strongest contrary or null | Rating |
| --- | --- | --- | --- |
| Global gain (noradrenaline) | Reduced noradrenaline transporter availability in right attention regions, 20 vs 20 ([Ulke 2019](https://doi.org/10.1038/s41398-019-0619-y)); slower drift rate, d = 0.63 to 0.99 ([Karalunas 2014](https://doi.org/10.1111/jcpp.12217)), which is behavioural and only compatible with lower gain | No transporter difference in any region, 22 vs 22, p = .96 ([Vanicek 2014](https://doi.org/10.1001/jamapsychiatry.2014.1226)) | Weak |
| Striatal dopamine gain | Lower transporter and D2/D3 availability in never-medicated adults ([Volkow 2009](https://doi.org/10.1001/jama.2009.1308)) | Transporter density 14% higher when pooled; sign depends on medication history ([Fusar-Poli 2012](https://doi.org/10.1176/appi.ajp.2011.11060940)) | Mixed |
| Default-mode suppression strength | Less default-network anticorrelation at rest, d = 0.14 to 0.17, 1,301 matched pairs ([Norman 2023](https://doi.org/10.1038/s41386-022-01408-z)); reduced task-negative deactivation predicts symptoms in ABCD ([Owens 2021](https://doi.org/10.1038/s41398-020-01192-8)) | Task effect is 2% of variance and vanishes with incentive alone ([Liddle 2011](https://doi.org/10.1111/j.1469-7610.2010.02333.x)); no spatial convergence across 30 resting studies ([Cortese 2021](https://doi.org/10.1016/j.jaac.2020.08.014)); youth only | Established in youth as a small effect; untested at scale in adults. Model it as state-dependent |
| Fronto-striatal coupling | Altered striatal connectivity in 1,696 vs 6,737 youths, robust to motion ([Norman 2024](https://doi.org/10.1176/appi.ajp.20230026)) | Direction is **greater** connectivity, and d ≤ 0.15; youths only | Established as non-zero in youth, very small, sign opposite to the usual "weaker coupling" assumption |
| Thalamic gating | Thalamic under-activation in inhibition and attention tasks ([Hart 2013](https://doi.org/10.1001/jamapsychiatry.2013.277)) | Thalamic volume does not differ, p = 0.39 ([Hoogman 2017](https://doi.org/10.1016/S2215-0366(17)30049-4)); no convergence in Samea 2019 | Weak |
| Noise / variability | Reaction-time variability g = 0.76 (children), 0.46 (adults), 319 studies ([Kofler 2013](https://doi.org/10.1016/j.cpr.2013.06.001)) | Not specific: equal to clinical controls in adolescents and adults (same paper) | Established as behaviour; mechanism (noise versus drift versus lapses) open |

## Final claim table

| Claim | Source | Verified | Strength of evidence |
| --- | --- | --- | --- |
| Early meta-analyses find lower fronto-striatal task activation | Dickstein 2006; Hart 2013; McCarthy 2014 | yes (abstracts) | Moderate: consistent across 2006 to 2015, small underlying studies |
| Largest child/adolescent coordinate meta-analysis finds no convergence (96 studies) | Samea 2019 | yes (abstract) | Strong as a null for regional convergence |
| Inferior frontal gyrus direction conflicts (lower vs higher) in inhibition | Hart 2013 vs Lei 2015 | yes (abstracts) | Conflict is real |
| Default-network hyperactivation during tasks | Cortese 2012 | yes (abstract) | Moderate; not reproduced in Hart 2013, McCarthy 2014 or Tamon 2024 abstracts |
| Reduced cingulate-precuneus anticorrelation at rest in adults | Castellanos 2008 (n = 20 + 20) | yes (abstract) | Weak on its own: single small study |
| Less default-network anticorrelation with attention networks in youth, d = 0.14 to 0.17 | Norman 2023 (1,301 + 1,301) | yes (abstract) | Strong for existence, effect very small |
| Default-to-dorsal-attention hyperconnectivity is shared with autism | Norman 2025 | yes (abstract) | Moderate |
| Resting-state findings do not converge spatially (30 studies) | Cortese 2021 | yes (abstract) | Strong as a null |
| Default-network dysconnectivity in children | Sutcubasi 2020 (20 studies) | yes (abstract) | Mixed: contradicts Cortese 2021 |
| Demographics beat resting-state imaging for classification (973 participants) | Brown 2012 | yes (abstract) | Strong |
| Striatal-cortical connectivity is greater in ADHD youth, d ≤ 0.15 | Norman 2024 | yes (abstract) | Strong for existence, effect very small |
| Working-memory activation explains 2% of symptom variance in ABCD | Owens 2021 | yes (abstract) | Strong |
| Default-network deactivation deficit disappears with incentive or methylphenidate | Liddle 2011 (n = 18 + 18) | yes (abstract) | Weak to moderate: small, responders only |
| Subcortical volumes smaller, d −0.10 to −0.19; pallidum and thalamus not different; adults non-significant | Hoogman 2017 | yes (abstract) | Strong |
| Cortical surface area lower in children only, d = −0.21 | Hoogman 2019 | yes (abstract) | Strong |
| Peak cortical thickness reached at 10.5 vs 7.5 years | Shaw 2007 | yes (abstract) | Moderate: one large longitudinal cohort |
| Lower dopamine transporter and D2/D3 in never-medicated adults | Volkow 2009 | yes (abstract) | Moderate: one centre |
| Transporter density depends on stimulant history; pooled 14% higher | Fusar-Poli 2012 (9 studies) | yes (abstract) | Moderate |
| ADHD is polygenic: 27 loci, 84 to 98% of variants shared with other disorders | Demontis 2023 | yes (abstract) | Strong |
| Genome-wide loci do not coincide with earlier candidate genes; only SLC9A9 of nine showed weak association | Demontis 2019 | yes (full text) | Strong |
| The nine candidate genes tested include the dopamine transporter and D4 receptor genes | not checked | **no, UNVERIFIED** | not rated |
| Stimulants raise right inferior frontal/insula activation | Rubia 2014 (14 data sets, 212 children) | yes (abstract) | Moderate |
| Reaction-time variability higher (g = 0.76 / 0.46), not specific to ADHD | Kofler 2013 (319 studies) | yes (abstract) | Strong |
| Variability reflects slower drift and a longer tail (d = 0.63 to 0.99) | Karalunas 2014 | yes (abstract) | Moderate |
| Noradrenaline transporter availability differs in adult ADHD | Ulke 2019 (reduced, 20 + 20) vs Vanicek 2014 (no difference, 22 + 22) | yes (abstracts) | Weak: two small studies disagree |
| CNP: 43 ADHD adults, patient-specific recruitment, stable medication permitted, no washout described | Poldrack 2016 | yes (full text) | Strong (data set fact) |
| CNP stop-signal: no ADHD-control difference in performance or activation (35 vs 62) | Congdon 2014 | yes (abstract, full text for recruitment) | Moderate: one task, subset of cohort |
| CNP: ADHD subtypes 17 inattentive, 19 combined, 7 hyperactive-impulsive; 81% of all patients have a comorbid diagnosis | Poldrack 2016, Table 1 and text | yes (full text) | Strong (data set fact) |
| ds000030: abnormal default/salience connectivity in ADHD at rest and during SCAP (31 ADHD) | Hudgins 2025 | yes (abstract) | Weak: exploratory, many regions, no effect size in abstract |
| No published SCAP or task-switching ADHD-versus-control activation map on ds000030 | short search | **no, UNVERIFIED absence** | not rated |
| A "Cortese 2021 umbrella review" of task fMRI exists | none found | **no, UNVERIFIED** | not rated |
