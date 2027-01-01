# Scoring plan, written before any prediction was scored

Written 2027-01-01 19:34 UTC, before the activation maps had been parcellated and before the simulator had produced a
single map. Later changes are listed at the bottom with the time and the reason.

## Data

UCLA CNP (OpenNeuro ds000030), first-level activation maps from the published derivatives
(Gorgolewski et al. 2017), averaged within 128 regions: 100 Schaefer cortical parcels, 14 deep structures,
14 cerebellar network parcels. Control participants only for this stage.

Task families and the one map per family used for the primary test (task versus baseline):
stop-signal (Go), task switching (all trials), balloon risk task (Accept), spatial working memory (all trials),
paired-associate retrieval (main retrieval contrast). If a family has no usable first-level output it is dropped and
that is reported.

## Split

Controls are split once at random, seed 0, half training and half test. Training participants give (a) the seed
regions of each task and (b) the maps that parameters are fitted to. Test participants give the maps that predictions
are scored against. Nothing from the test half enters any fit.

## What each method receives

For a held-out task T every method receives the same input: the K = 10 regions with the largest positive group
t-value in the **training** half for T (the "driven regions"), with their training-half values, and the task's event
timing. K is fixed at 10; K = 5 and 20 are reported as sensitivity checks only.

Free parameters of every method are fitted on the training-half maps of the **other** task families (leave one
family out), never on T.

## Methods compared

1. Simulator (full): Wilson-Cowan regions on the structural connectome with feedforward inhibition, targeted
   default-mode suppression, cortico-striato-thalamic loop, cerebellar loop, gain.
2. Simulator ablations: excitatory coupling only; without targeted default-mode suppression; without deep structures.
3. Group-mean map: the mean of the training-half maps of the other task families. Uses no seed information.
4. Structural spread: seed values diffused along the structural connectome, `(I - aW)^-1 s`, `a` fitted.
5. Distance: seed values spread by Euclidean distance, `exp(-d/l)`, `l` fitted. This is the smoothness control.
6. Seed-restricted activity flow: `pred_j = sum over seeds of a_i FC_ij`, resting connectivity from the HCP group
   matrix (an independent sample). Same information as the simulator.
7. Full activity flow (Cole et al. 2016), reference only: `pred_j = sum over all i != j of a_i FC_ij` with the
   training-half map of T itself as `a`. It sees the whole task map, so it is not a like-for-like competitor.
8. Ceiling: the training-half map of T itself against the test-half map.

## Score

Primary: Pearson correlation across regions between the predicted map and the test-half group t-map, over regions that
are **not** driven regions and that every like-for-like method can predict (the 114 regions with resting
connectivity), averaged over held-out task families.

Secondary: (a) the same on all 128 regions for methods that cover them; (b) cosine similarity, which unlike Pearson
penalises a wrong sign; (c) the partial correlation after the group-mean map (method 3) is regressed out of both
prediction and target, which asks whether a method explains what is specific to a task; (d) whether default-mode
regions come out below baseline.

## Uncertainty and null models

- Spatial null: each correlation is compared with 2000 surrogate maps that keep the spatial autocorrelation of the
  measured map (Moran spectral randomisation on the region-centroid distance matrix). A plain correlation p-value is
  not reported.
- Differences between methods: bootstrap over test participants (2000 resamples, recomputing the test group maps),
  95% interval of the difference in mean correlation.
- Ten further random train/test splits are run to show how much the answer depends on the split.

## What would show the simulator adds nothing

Decided now:

- **Adds nothing over the baselines** if the full simulator's primary score does not exceed the best of methods 3 to 6
  with a bootstrap interval for the difference that excludes zero. If it beats methods 4 to 6 but not the group-mean
  map, the conclusion is "the simulator uses seeds better than structural spread does, but knowing the seeds and the
  wiring predicts a new task no better than the average of other tasks".
- **The dynamics add nothing** if the full simulator does not beat its own excitatory-only ablation by an interval
  that excludes zero. Then the structural connectome is doing the work and the population dynamics are decoration.
- **No task-specific knowledge** if the partial correlation in (c) is not above the spatial null for at least four of
  the task families.
- A method that is within the interval of another is reported as tied, not as better.

## ADHD stage, decided now

- Data quality first: participants are excluded by rules fixed before looking at group differences: missed responses
  above 25% of trials in a task, or mean framewise displacement above 0.5 mm when available. Results are given with
  and without exclusions.
- The measured ADHD-minus-control map of each task is first tested for reliability (split-half over participants).
  If it is not reliable, no parameter story is told.
- Candidate single-parameter changes: global gain, striatal gain, default-mode suppression, reticular gating,
  cortico-striatal coupling, global coupling. For each, the sign and size are fitted on all task families but one and
  the predicted difference map is tested on the family left out, against a null that permutes diagnosis labels
  (1000 permutations, whole procedure repeated in each).
- A parameter "reproduces the ADHD pattern" only if its held-out correlation is above the 95th percentile of the
  permutation null in at least four families with the same sign of change. Anything less is reported as not supported.

## Changes after this was written

1. 19:47 UTC, before any prediction was scored on real data. At this point only the raw group maps of the first
   20 downloaded controls had been looked at, as a data check. **Driven regions are taken from the 100 cortical
   parcels only.** Reason: in those first maps the largest t-values sat in small cerebellar parcels. The cerebellar
   nodes are the one part of the model whose wiring is hand-set rather than measured, so seeding from them would
   test the hand-set rule and not the connectome; and stimuli and responses enter and leave through cortex. The
   original rule (any of the 128 regions) is run as a sensitivity check and reported next to the primary result.
2. 19:47 UTC, same state of knowledge. Search bounds of the fitted parameters were widened (coupling 0 to 10,
   default-network suppression 0 to 30, deep-structure coupling 0 to 8) after tests on synthetic data showed that
   the first bounds kept the network in a regime where activity barely spreads. No real data were involved.
3. 20:05 UTC, AFTER the first scoring run, on the advice of an independent adversarial review of the scoring code
   (it found no leakage). The first run is kept unchanged in `results/prediction_first_run.json`: simulator 0.382,
   average of other tasks 0.402, structural spread 0.323, distance 0.224, seed-only activity flow 0.242. Changes:
   - The optimiser was strengthened (240 random starts, polish from the best three) because repeated fits of one
     split ranged from 0.360 to 0.392. This changes the numbers slightly and is a post hoc change.
   - Ablations are now run on every split, not only the primary one.
   - Bootstrap intervals are reported as the point value plus or minus 1.96 bootstrap standard errors; the
     percentile interval was biased downward. They reflect test-participant sampling only.
   - The partial-correlation null now residualises every surrogate.
   - Score (c), "task-specific knowledge", is withdrawn as a claim. The reviewer showed that a distance-only
     prediction passes it on structureless smooth maps, because the seeds are the task's own peaks and the
     surrogates leave the seeds in place. The numbers are still reported.
   - ADHD stage: diagnosis labels are permuted per participant, once for all tasks; the split-half reliability is
     compared with the same statistic under permutation; "supported" also requires reliable difference maps, as
     the plan said; a percent-signal-change run was added for the three tasks that allow it.
4. Disclosures from the same review. (a) The fitting and the scoring of section 3 use the fixed-point maps, not
   the event timing; the full time-resolved pipeline is run once per held-out task with the fitted parameters and
   reported beside it. (b) Of the 20 controls whose raw maps were inspected before change 1, 8 fall in the test
   half of split 0. (c) The split depends on the list of participants with data; it was made when all main
   contrasts had been downloaded, and the training ids are saved in `data/private/`. (d) Fitting uses all 128
   regions while the primary score uses 114; this is the same for the simulator, structural spread and distance.
   (e) The structural-spread baseline uses the model's wiring, which includes the hand-set cerebellar links.
   (f) When seeds are chosen from all 128 regions, seed-only activity flow loses its cerebellar seeds.
