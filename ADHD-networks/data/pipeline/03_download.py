"""Download chosen cope maps + FEAT masks + design.con for CONTROL/ADHD participants.
Usage: 03_download.py main|rest . Resume-safe, 8 connections. Files go to private/raw/task/."""
import os, sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))  # -I drops the script dir
from s3util import *
import json
import csv
phase = sys.argv[1]
con = json.load(open(os.path.join(DATA, "contrasts.json")))
feat = json.load(open(os.path.join(RAW, "meta", "feat_tasks.json")))
dx = {r["participant_id"]: r["diagnosis"] for r in csv.DictReader(open(os.path.join(RAW, "meta", "participants.tsv")), delimiter="\t")}
# The link is slow and shared, so order matters: task by task (most useful first), and within a
# task the smaller ADHD group first, so that whatever is finished is a complete, balanced set.
subs = sorted(feat, key=lambda s: (dx[s] != "ADHD", s))
MAIN_ORDER = ["stopsignal", "scap", "taskswitch", "bart", "pamret"]
REST_ORDER = [("stopsignal", 12), ("scap", 19), ("taskswitch", 39), ("stopsignal", 5), ("stopsignal", 7),
              ("scap", 11), ("scap", 5), ("scap", 7), ("scap", 9), ("bart", 7), ("bart", 9), ("pamret", 25), ("pamret", 49)]
pairs = []
def add(s, t, rel, name):
    pairs.append((BUCKET + DERIV + f"task/{s}/{t}.feat/{rel}", os.path.join(RAW, "task", s, t, name)))
if phase == "main":
    for t in MAIN_ORDER:
        for s in subs:
            if t in feat[s]:
                add(s, t, "mask.nii.gz", "mask.nii.gz")
                add(s, t, f"stats/cope{con['main'][t]}.nii.gz", f"cope{con['main'][t]}.nii.gz")
else:
    assert sorted(REST_ORDER + [(t, c) for t, c in con["main"].items()]) == sorted((t, int(c)) for t in con["chosen"] for c in con["chosen"][t])
    def copes(lst):
        for t, c in lst:
            for s in subs:
                if t in feat[s]:
                    add(s, t, f"stats/cope{c}.nii.gz", f"cope{c}.nii.gz")
    def extra(tasks, name):
        for t in tasks:
            for s in subs:
                if t in feat[s]:
                    add(s, t, name, name)
    copes(REST_ORDER[:9])
    extra(MAIN_ORDER, "design.con")           # contrast names + regressor heights of every participant
    extra(MAIN_ORDER[:3], "mean_func.nii.gz")  # needed for percent signal change (FEAT ran without intensity scaling)
    copes(REST_ORDER[9:])
    # mean_func of bart and pamret is not fetched (download budget); their psc stays NaN
res = fetch_many(pairs, 8)
from collections import Counter
print(phase, Counter(res))
for (u, _), r in zip(pairs, res):
    if r in ("missing", "failed"):
        print(r.upper(), u)
