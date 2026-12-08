"""Fast mathematical and artifact checks, run after run_all.py.

These check numerical identities and substantive model predictions, not plotting
details. Uses only the simulation environment's existing dependencies.
"""

import json
import re
from pathlib import Path
import numpy as np
from scipy.integrate import quad
from scipy.stats import norm
from model import expectile, success_rate, ratchet, avoidance
import style


def main():
    # Check the expectile with independent quadrature, rather than repeating the
    # closed-form expression used by the root finder.
    for tau in [.1, .5, .7, .8, .9, .95]:
        e = expectile(tau)
        above = quad(lambda x: (x-e)*norm.pdf(x), e, np.inf)[0]
        below = quad(lambda x: (e-x)*norm.pdf(x), -np.inf, e)[0]
        assert abs(tau*above-(1-tau)*below) < 1e-10
        assert abs(expectile(1-tau)+e) < 1e-10
    assert abs(success_rate(.5)-.5) < 1e-12
    assert np.all(np.diff(success_rate(np.linspace(.5, .97, 50))) < 0)

    # Exact pathwise location/scale invariance, including the success labels.
    noise = np.random.default_rng(701).standard_normal((500, 12))
    s, ok = ratchet(noise, .9, initial=-1.)
    shifted, shifted_ok = ratchet(noise, .9, mu=3., sigma=2., initial=1.)
    assert np.allclose(shifted, 3+2*s, atol=1e-12)
    assert np.array_equal(ok, shifted_ok)

    # A tau change has no effect once the gate is closed. A sufficiently small
    # lambda opens it even with a frozen pessimistic success estimate.
    stuck = avoidance(noise, .5, 2., initial_p=.2, initial_s=expectile(.9))
    assert not stuck["attempt"].any()
    assert np.ptp(stuck["belief"], axis=0).max() == 0
    assert np.ptp(stuck["standard"], axis=0).max() == 0
    resumed = avoidance(noise, .9, .1, initial_p=.2, initial_s=expectile(.9))
    assert resumed["attempt"].all()

    def load(name):
        return json.loads((style.RES_DIR / (name+".json")).read_text())
    s1, s2, s3 = [load(n) for n in ["sim1_ratchet", "sim2_mood", "sim3_avoidance"]]
    assert s2["max_abs_error"] < .006
    for row in s1["groups"].values():
        assert row["boost_success"] > row["pre_success"]+.2
        assert abs(row["late_success"]-row["analytic_p"]) < .015
        assert abs(row["stationary_cumulative_success"][-1]-row["analytic_p"]) < .015
    assert s3["cohort"]["correlations"]["strivings_procrastination"]["r"] > 0
    assert s3["published"]["sirois2017"]["strivings_procrastination_r"] < 0
    macro_text = (style.RES_DIR / "macros.tex").read_text()
    declared = set(re.findall(r"\\newcommand\{\\(Sim[A-Za-z]+)\}", macro_text))
    cited, bibkeys = set(), set()
    for p in (style.ROOT.parent / "bib").glob("*.bib"):
        bibkeys.update(re.findall(r"@\w+\s*\{([^,]+),", p.read_text()))
    for name in ["04-model.tex", "05-sims.tex", "07-appendix.tex"]:
        text = (style.ROOT.parent / "sections-en" / name).read_text()
        assert set(re.findall(r"\\(Sim[A-Za-z]+)", text)) <= declared
        for keys in re.findall(r"\\cite\{([^}]+)\}", text):
            cited.update(keys.split(","))
    assert cited <= bibkeys, cited-bibkeys
    for name in ["sim1_ratchet", "sim2_mood", "sim3_avoidance", "sim3_cohort", "model_schematic"]:
        assert (style.FIG_DIR / (name+".pdf")).stat().st_size > 1000
    style.save_results("validation", {"checks": "quadrature, symmetry, invariance, frozen gate, recovery, Monte Carlo, macro/citation/figure completeness", "passed": True})
    print("All mathematical and artifact checks passed.")


if __name__ == "__main__":
    main()
