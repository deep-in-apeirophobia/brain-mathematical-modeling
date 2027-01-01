"""List which FEAT task directories exist per CONTROL/ADHD participant and find MRIQC tables.
Writes private/raw/meta/feat_tasks.json and private/raw/meta/mriqc_files.txt."""
import csv, json, os
from concurrent.futures import ThreadPoolExecutor
import sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))  # -I drops the script dir
from s3util import *

meta = os.path.join(RAW, "meta")
rows = list(csv.DictReader(open(os.path.join(meta, "participants.tsv")), delimiter="\t"))
subs = [r["participant_id"] for r in rows if r["diagnosis"] in ("CONTROL", "ADHD")]

def one(s):
    _, p = s3_list(DERIV + "task/" + s + "/")
    return s, sorted(x.rstrip("/").split("/")[-1].replace(".feat", "") for x in p)

with ThreadPoolExecutor(8) as ex:
    res = dict(ex.map(one, subs))
json.dump(res, open(os.path.join(meta, "feat_tasks.json"), "w"), indent=0)
keys, prefs = s3_list(DERIV + "mriqc/")
with open(os.path.join(meta, "mriqc_files.txt"), "w") as f:
    for k, s in keys:
        if not k.endswith(".pdf"):
            f.write(f"{s}\t{k}\n")
    for p in prefs:
        f.write("DIR\t" + p + "\n")
from collections import Counter
print(Counter(t for v in res.values() for t in v), len(subs))
