"""Post-hoc mediation analysis (CHANGES.md #2), U1 primary configuration.

The pre-registered mediation (intervene on the day AD becomes diagnosable, onset + 180 d, in subjects without a
prior depressive episode) matched no subject: every AD subject had a depressive episode before that day. Here the
same four replays (control, cap N at its rest value, restore reward exposure, both) start on the AD onset day, for
subjects whose first depressive episode comes after AD onset and who have >= 2 years of follow-up.

Usage: nix-shell --run "python prototype/sim2_mediation_posthoc.py"   (after sim2_population.py)
"""

import json
import os
import sys
from multiprocessing import Pool
from pathlib import Path

sys.dont_write_bytecode = True
os.environ.setdefault("OMP_NUM_THREADS", "1")
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import numpy as np  # noqa: E402

import sim2_population as s2  # noqa: E402


def main():
    subj = json.loads((HERE / "results" / f"sim2{s2.TAG}_subjects_primary.json").read_text())
    jobs = {}
    for i, s in enumerate(subj):
        if s["AD"] is None or s["AD"] > s2.DAYS - 730:
            continue
        if s["MDE"] is None or s["MDE"] > s["AD"]:
            c, j = divmod(i, s2.CHUNK)
            jobs.setdefault(c, ([], []))
            jobs[c][0].append(j)
            jobs[c][1].append(s["AD"])
    cf_jobs = [(c, idx, t) for c, (idx, t) in jobs.items()]
    with Pool(15) as pool:
        cf = sum(pool.map(s2.run_cf, cf_jobs, chunksize=1), [])
    arms = ["control (replay)", "clamp excess threat output", "restore reward exposure", "both"]
    base = {(r["chunk"], r["idx"]): r for r in cf if r["arm"] == 0}
    out = dict(n_matched=sum(len(j[1]) for j in cf_jobs), intervention_day="AD onset (first day of the qualifying run)")
    for a, name in enumerate(arms):
        rows = [r for r in cf if r["arm"] == a]
        dep = np.array([r["MDE_after"] is not None for r in rows], float)
        ctrl = np.array([base[(r["chunk"], r["idx"])]["MDE_after"] is not None for r in rows], float)
        lat = [r["MDE_after"] - r["t_int"] for r in rows if r["MDE_after"] is not None]
        out[name] = dict(n=len(rows), P_MDE_after=float(dep.mean()), CI=s2.boot_ci(dep, np.mean),
                         paired_diff_vs_control=float((dep - ctrl).mean()), paired_diff_CI=s2.boot_ci(dep - ctrl, np.mean),
                         median_latency_days=float(np.median(lat)) if lat else None,
                         N_mean_after=float(np.mean([r["N_mean_after"] for r in rows])),
                         m_mean_after=float(np.mean([r["m_mean_after"] for r in rows])),
                         q_mean_after=float(np.mean([r["q_mean_after"] for r in rows])))
    # control replay must reproduce the original run
    orig = {(divmod(i, s2.CHUNK)): s for i, s in enumerate(subj)}
    out["control_replay_mismatches"] = int(sum(
        1 for r in cf if r["arm"] == 0 and (orig[(r["chunk"], r["idx"])]["MDE"] is not None) != (r["MDE_after"] is not None)))
    (HERE / "results" / f"sim2{s2.TAG}_mediation_posthoc.json").write_text(json.dumps(out, indent=1))
    print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
