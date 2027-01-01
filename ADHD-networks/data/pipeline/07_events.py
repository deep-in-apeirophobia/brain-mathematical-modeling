"""Events: download events.tsv (GitHub mirror of ds000030 1.0.0) for CONTROL/ADHD participants,
write per-participant behaviour QC (private/behaviour_qc.csv), design-only timing files (events/{task}.tsv),
and events/README.md (TR, volumes, whether timing is identical across participants).
Run: python3 -I pipeline/07_events.py"""
import os, sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))  # -I drops the script dir
from s3util import *
import csv, json, re

TASKS = ["stopsignal", "taskswitch", "scap", "bart", "pamret"]
rows = [r for r in csv.DictReader(open(os.path.join(RAW, "meta", "participants.tsv")), delimiter="\t")
        if r["diagnosis"] in ("CONTROL", "ADHD")]
dx = {r["participant_id"]: r["diagnosis"] for r in rows}
EV = os.path.join(RAW, "events")
pairs = [(GH + f"{s}/func/{s}_task-{t}_events.tsv", os.path.join(EV, s, f"{t}.tsv"))
         for r in rows for s in [r["participant_id"]] for t in TASKS if r.get(t) == "1"]
pairs += [(GH + f"task-{t}_bold.json", os.path.join(RAW, "meta", f"task-{t}_bold.json")) for t in TASKS]
res = fetch_many(pairs, 4)
print("events download:", {k: res.count(k) for k in set(res)})

def read(s, t):
    p = os.path.join(EV, s, f"{t}.tsv")
    if not os.path.exists(p):
        return None
    return list(csv.DictReader(open(p), delimiter="\t"))

def longest(flags):
    best = cur = 0
    for f in flags:
        cur = cur + 1 if f else 0
        best = max(best, cur)
    return best

def leading(flags):
    n = 0
    for f in flags:
        if not f:
            break
        n += 1
    return n

def na(v):
    return v is None or v.strip().lower() in ("n/a", "na", "", "nan")

qc = []
for r in rows:
    s = r["participant_id"]
    for t in ("stopsignal", "taskswitch", "scap", "bart"):
        ev = read(s, t)
        if ev is None:
            continue
        q = {"participant_id": s, "diagnosis": dx[s], "task": t}
        if t == "scap":
            miss = [e["ResponseAccuracy"] == "NO_RESPONSE" for e in ev]
            q.update(n_trials=len(ev), n_correct=sum(e["ResponseAccuracy"] == "CORRECT" for e in ev))
            q["accuracy"] = q["n_correct"] / len(ev)
            q["accuracy_of_responded"] = q["n_correct"] / max(1, len(ev) - sum(miss))
        elif t == "taskswitch":
            miss = [na(e["ButtonPressCode"]) or e["RespRecode"] == "0" for e in ev]
            q.update(n_trials=len(ev), n_correct=sum(e["CorrectResp"] == "1" for e in ev))
            q["accuracy"] = q["n_correct"] / len(ev)
            q["accuracy_of_responded"] = q["n_correct"] / max(1, len(ev) - sum(miss))
        elif t == "stopsignal":
            go = [e for e in ev if e["trial_type"] == "GO"]
            stop = [e for e in ev if e["trial_type"] == "STOP"]
            miss = [na(e["SubjectResponseButton"]) or e["SubjectResponseButtonCode"] == "0" for e in go]  # go omissions
            q.update(n_trials=len(go), n_correct=sum(e["TrialOutcome"] == "SuccessfulGo" for e in go), n_stop=len(stop),
                     n_stop_success=sum(e["TrialOutcome"] == "SuccessfulStop" for e in stop))
            q["accuracy"] = q["n_correct"] / max(1, len(go))
            q["accuracy_of_responded"] = q["n_correct"] / max(1, len(go) - sum(miss))
            q["stop_success_rate"] = q["n_stop_success"] / max(1, len(stop))
        else:  # bart is self-paced: no missed-response concept; only counts
            bal = [e for e in ev if e["trial_type"] == "BALOON"]
            miss = []
            q.update(n_trials=len(ev), n_balloons=len({e["trial_number"] for e in bal}),
                     n_explode=sum(e["action"] == "EXPLODE" for e in bal), n_cashout=sum(e["action"] == "CASHOUT" for e in bal))
        if t != "bart":
            q.update(n_missed=sum(miss), frac_missed=sum(miss) / max(1, len(miss)), longest_miss_run=longest(miss),
                     leading_misses=leading(miss))
        qc.append(q)
cols = ["participant_id", "diagnosis", "task", "n_trials", "n_missed", "frac_missed", "longest_miss_run", "leading_misses",
        "n_correct", "accuracy", "accuracy_of_responded", "n_stop", "n_stop_success", "stop_success_rate",
        "n_balloons", "n_explode", "n_cashout"]
with open(os.path.join(DATA, "private", "behaviour_qc.csv"), "w", newline="") as f:
    w = csv.DictWriter(f, cols)
    w.writeheader()
    for q in qc:
        w.writerow({k: (round(v, 4) if isinstance(v, float) else v) for k, v in q.items()})

print("behaviour QC summary (group level):")
for t in ("stopsignal", "taskswitch", "scap"):
    for g in ("CONTROL", "ADHD"):
        qq = sorted([q for q in qc if q["task"] == t and q["diagnosis"] == g], key=lambda q: -q["n_missed"])
        tot = sum(q["n_missed"] for q in qq)
        top4 = [q["n_missed"] for q in qq[:4]]
        print(f"  {t:11s} {g:8s} n={len(qq):3d} trials/run={qq[0]['n_trials']} total missed={tot:4d} top-4 participants={top4} (sum {sum(top4)})"
              f" max longest run={max(q['longest_miss_run'] for q in qq)} max leading misses={max(q['leading_misses'] for q in qq)}"
              f" n with >=25% missed={sum(q['frac_missed'] >= 0.25 for q in qq)}")

# ---- design-only timing for the simulator
OUT = os.path.join(DATA, "events")
os.makedirs(OUT, exist_ok=True)
def design(t, ev):
    if t == "stopsignal":  # NULL rows are blank intervals; stop-signal delay is adaptive (behaviour) and dropped
        return ["onset", "duration", "trial_type"], [[e["onset"], e["duration"], e["trial_type"]] for e in ev if e["trial_type"] != "NULL"]
    if t == "taskswitch":
        return ["onset", "duration", "probe_onset", "switching", "congruency", "csi"], [
            [e["onset"], e["duration"], e["ProbeOnset"], e["Switching"], e["Congruency"], e["CSI"]] for e in ev]
    if t == "scap":
        return ["onset", "duration", "load", "delay"], [[e["onset"], e["duration"], e["Load"], e["Delay"]] for e in ev]
    if t == "bart":  # self-paced; the participant's choices (action column) are left out of the public file
        return ["onset", "duration", "trial_type"], [[e["onset"], e["duration"], e["trial_type"]] for e in ev]
    return ["onset", "duration", "trial_type"], [[e["onset"], e["duration"], e.get("trial_type", "n/a")] for e in ev]

controls = [r["participant_id"] for r in rows if r["diagnosis"] == "CONTROL"]
notes = []
for t in TASKS:
    have = [s for s in controls if read(s, t)]
    if not have:
        notes.append(f"- **{t}**: no events file found."); continue
    hdr, body = design(t, read(have[0], t))
    with open(os.path.join(OUT, f"{t}.tsv"), "w") as f:
        f.write("\t".join(hdr) + "\n")
        for b in body:
            f.write("\t".join(f"{float(x):.3f}" if re.fullmatch(r"-?[\d.]+(e-?\d+)?", x) and i < 3 and hdr[i] != "load" else x for i, x in enumerate(b)) + "\n")
    # compare 3 participants: same number of events, same labels, onset differences
    d3 = [design(t, read(s, t))[1] for s in have[:3]]
    same_n = len({len(d) for d in d3}) == 1
    same_lab = same_n and all([x[2:] if t != "taskswitch" else x[3:] for x in d] == [x[2:] if t != "taskswitch" else x[3:] for x in d3[0]] for d in d3)
    md = max(abs(float(a[0]) - float(b[0])) for d in d3[1:] for a, b in zip(d, d3[0])) if same_n else float("nan")
    bj = json.load(open(os.path.join(RAW, "meta", f"task-{t}_bold.json")))
    notes.append((t, bj.get("RepetitionTime"), len(body), same_n, same_lab, md, [len(d) for d in d3], float(body[-1][0]) + float(body[-1][1])))
json.dump([n for n in notes if isinstance(n, tuple)], open(os.path.join(RAW, "meta", "timing_compare.json"), "w"))
for n in notes:
    print(n)
