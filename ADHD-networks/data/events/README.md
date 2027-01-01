# Task timing (design only)

One CONTROL participant's `events.tsv` per task from OpenNeuro ds000030 (UCLA CNP, CC0), reduced to
onset, duration and condition labels. No responses, reaction times or accuracy are kept. Times are seconds
from the start of the run. Built by `pipeline/07_events.py`.

| task | file | TR (s) | volumes | run length (s) | events kept | columns |
|---|---|---|---|---|---|---|
| stopsignal | `stopsignal.tsv` | 2.0 | 184 | 368 | 128 (96 GO, 32 STOP) | onset, duration, trial_type |
| taskswitch | `taskswitch.tsv` | 2.0 | 208 | 416 | 96 | onset (cue), duration (cue-to-probe), probe_onset, switching, congruency, csi |
| scap | `scap.tsv` | 2.0 | 291 | 582 | 48 | onset, duration, load (1/3/5/7), delay (1.5/3/4.5 s) |
| bart | `bart.tsv` | 2.0 | 267 | 534 | 147 (this participant) | onset, duration, trial_type (BALOON/CONTROL) |
| pamret | `pamret.tsv` | 2.0 | 268 | 536 | 104 | onset, duration, trial_type (CORRECTLY/INCORRECTLY paired stimulus, CONTROL) |

TR and volume counts: `fmri(tr)` and `fmri(npts)` in the FEAT `design.fsf`, and they agree with `spacing_tr` and
`size_t` of every run in the MRIQC group table (`derivatives/mriqc/funcMRIQC.csv`). The `task-*_bold.json`
sidecars of release 1.0.0 carry no `RepetitionTime` field.

## Is the timing the same for every participant? (first 3 CONTROL participants compared)

- **taskswitch**: yes. Same 96 trials, same switch/congruency/CSI sequence, onsets within 0.017 s.
- **pamret**: yes. Same 104 trials and labels, onsets within 0.017 s.
- **scap**: same 48 trials and the same load/delay sequence, but onsets differ by up to 2.02 s between
  participants: in some runs every onset is shifted by a constant 2 s (one TR; see `onset_noTriggerAdjust`
  in the source files), otherwise onsets agree within 0.017 s.
- **stopsignal**: no. Always 96 GO + 32 STOP trials, but the GO/STOP order differs between participants and
  onsets differ by up to 9.6 s. The stop-signal delay is adaptive (staircase) and is left out.
- **bart**: no. The task is self-paced: the three participants have 147, 163 and 153 events. The file is one
  participant's realisation; the choice made on each pump (accept, cash out, explode) is participant
  behaviour and is left out of this public file. The file is ignored by git and is rebuilt by `pipeline/07_events.py`.

In the stopsignal source file the `NULL` rows (blank intervals) are dropped. In taskswitch, `duration` is the
cue-to-probe interval (CSI: SHORT about 0.2 s, LONG about 1.2 s); the stimulus stays up until the response.
