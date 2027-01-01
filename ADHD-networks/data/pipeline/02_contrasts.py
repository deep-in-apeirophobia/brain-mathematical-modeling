"""Read one participant's design.con per task and write DATA/contrasts.json:
{"chosen": {task: {cope: name}}, "main": {task: cope}, "all": {task: {cope: name}}}."""
import os, sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))  # -I drops the script dir
from s3util import *
import json, re
CHOSEN = {
    "stopsignal": [1, 5, 7, 12],
    "taskswitch": [1, 39],
    "bart": [1, 7, 9],
    "scap": [1, 5, 7, 9, 11, 19],
    "pamret": [1, 25, 49],
}
SRC = {"stopsignal": "sub-10171", "taskswitch": "sub-10171", "bart": "sub-10171", "scap": "sub-10506", "pamret": "sub-10506"}
out = {"chosen": {}, "main": {}, "all": {}, "source_participant_design": SRC}
for t, s in SRC.items():
    dest = os.path.join(RAW, "probe", t + ".design.con")
    fetch(BUCKET + DERIV + f"task/{s}/{t}.feat/design.con", dest)
    names = dict((int(a), b.strip()) for a, b in re.findall(r"/ContrastName(\d+)\s+(.*)", open(dest).read()))
    out["all"][t] = {str(k): v for k, v in sorted(names.items())}
    out["chosen"][t] = {str(k): names[k] for k in CHOSEN[t]}
    out["main"][t] = 1
json.dump(out, open(os.path.join(DATA, "contrasts.json"), "w"), indent=1)
print(json.dumps(out["chosen"]))
