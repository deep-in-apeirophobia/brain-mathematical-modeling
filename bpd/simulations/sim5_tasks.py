"""Simulation 5: task fMRI. An emotional-faces and a reward-cue block design on each kind of day, with
BOLD activations (GLM betas) and task-state coupling."""

import numpy as np

import common
import model_b as mb
import style

SEEDS = 6
SECONDS = 480.0
BLOCK = 30.0  # s on, s off
# Task inputs (the design document names the target regions but not the input sizes).
FACES = {"Amy": 0.3, "AI": 0.2}
REWARD = {"VS": 0.3, "AI": 0.2}


def ext_fn(targets):
    vec = np.zeros(mb.N)
    for k, v in targets.items():
        vec[mb.IDX[k]] = v

    def f(t):
        return vec if (t % (2 * BLOCK)) >= BLOCK else None
    return f


def regressor(n_tr, tr=2.0):
    t = np.arange(0, n_tr * tr, 0.1)
    box = ((t % (2 * BLOCK)) >= BLOCK).astype(float)
    h = mb.hrf(0.1)
    return np.convolve(box, h)[: len(t)][::int(tr / 0.1)]


def run_task(p, m, s, targets, seed):
    rates = mb.run_fast(p, np.full(SEEDS, m), np.full(SEEDS, s), SECONDS, ext_fn=ext_fn(targets),
                        sigma=common.SCAN_SIGMA, seed=seed)
    y = mb.bold(rates)
    x = regressor(y.shape[0])
    keep = slice(10, None)
    X = np.c_[x[keep], np.ones(len(x[keep]))]
    betas, couplings = [], []
    for b in range(SEEDS):
        Y = y[keep, b, :]
        coef, *_ = np.linalg.lstsq(X, Y, rcond=None)
        betas.append(coef[0])
        couplings.append(np.corrcoef((Y - X @ coef).T))  # task-state coupling: residuals after the task
    return np.mean(betas, 0), np.mean(couplings, 0)


def main():
    days = common.representative_days()
    conds = ([("healthy", mb.HEALTHY, 0.0, 0.0), ("baseline", mb.BD, 0.0, 0.0)]
             + [(k, mb.BD, v["m"], v["s"]) for k, v in days.items()])
    out = {}
    ri = mb.REGIONS.index
    for j, (name, p, m, s) in enumerate(conds):
        bf, cf = run_task(p, m, s, FACES, 200 + j)
        br, cr = run_task(p, m, s, REWARD, 300 + j)
        out[name] = {"faces": dict(zip(mb.REGIONS, bf.tolist())), "reward": dict(zip(mb.REGIONS, br.tolist())),
                     "hub_vs_reward": float(cr[ri("Hub"), ri("VS")]),
                     "hub_amy_faces": float(cf[ri("Hub"), ri("Amy")]),
                     "sg_amy_faces": float(cf[ri("SG"), ri("Amy")])}
    h = out["healthy"]
    for name in out:
        out[name]["faces_ratio"] = {r: out[name]["faces"][r] / h["faces"][r] for r in mb.REGIONS}
        out[name]["reward_ratio"] = {r: out[name]["reward"][r] / h["reward"][r] for r in mb.REGIONS}
    data = {"seeds": SEEDS, "seconds": SECONDS, "block": BLOCK, "faces_input": FACES, "reward_input": REWARD,
            "conditions": out}
    style.save_results("sim5_tasks", data)
    figure(data)


LABELS = {"baseline": "BD baseline", "euthymic": "euthymic day", "manic": "manic day", "depressed": "depressed day"}


def figure(d):
    plt = style.plt
    fig, ax = plt.subplots(1, 3, figsize=(7.2, 2.6), gridspec_kw={"width_ratios": [1.2, 1.2, 0.8]})
    names = ["baseline", "euthymic", "manic", "depressed"]
    for k, (task, regs) in enumerate([("faces", ["Amy", "AI", "Hub"]), ("reward", ["VS", "Hub", "AI"])]):
        a = ax[k]
        x = np.arange(len(regs))
        w = 0.2
        for j, name in enumerate(names):
            vals = [d["conditions"][name][task + "_ratio"][r] for r in regs]
            a.bar(x + (j - 1.5) * w, vals, w, color=style.STATE[name], label=LABELS[name])
        a.axhline(1, color=style.INK_2, lw=0.8)
        a.set_xticks(x, [common.LABEL[r] for r in regs], fontsize=7)
        a.grid(axis="x", visible=False)
        if k == 0:
            a.set_ylabel("response / healthy")
            a.legend(loc="upper left", fontsize=6.5)
            a.set_ylim(0, 3.4)
        style.panel_label(a, "ab"[k], "Faces task" if task == "faces" else "Reward task")
    a = ax[2]
    order = ["healthy"] + names
    vals = [d["conditions"][n]["hub_vs_reward"] for n in order]
    a.bar(np.arange(5), vals, 0.6, color=[style.STATE[n] for n in order])
    a.set_xticks(np.arange(5), ["H", "B", "E", "M", "D"])
    a.set_ylabel("vlPFC/OFC – VS correlation")
    a.grid(axis="x", visible=False)
    style.panel_label(a, "c", "Reward coupling")
    fig.tight_layout()
    style.save(fig, "sim5_tasks")


if __name__ == "__main__":
    main()
