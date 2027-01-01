"""Run the frozen thalamus-sensorimotor contrast (thalamus.py, unchanged) on UCLA CNP. Real data.

    ./py thalamus_ucla.py

The only UCLA release with the thalamus that this laptop could fetch is the Bryant et al. Zenodo set
(data/README_ucla_zenodo.md): 82 FreeSurfer regions, ICA-AROMA, white matter, CSF AND the global grey-matter
signal already regressed out, no scrubbing. So the "raw" version here is NOT comparable with COBRE's raw version:
a global signal is already gone, which makes it closest to COBRE's centred version. Indices come from the release's
region table: thalamus 34 and 75; pre-, post- and paracentral cortex 22, 63, 20, 61, 15, 56.
"""

import numpy as np
import pandas as pd

import core
import thalamus

THAL = [34, 75]
SMN = [22, 63, 20, 61, 15, 56]


def load():
    d = core.DATA / "ucla_zenodo"
    sub = pd.read_csv(d / "ucla_zenodo_subjects.csv")
    ts = np.load(d / "ucla_zenodo_ts.npz", allow_pickle=False)["ts"].astype(float)
    series = [(x - x.mean(0)) / x.std(0) for x in ts]
    return dict(name="UCLA (Zenodo release, global signal regressed)", sub=sub, series=series,
                frames=[np.arange(len(x)) for x in series], patient=(sub["group"] == "Patient").to_numpy(),
                regions=np.arange(ts.shape[2]))


if __name__ == "__main__":
    co = load()
    res = thalamus.run(co, THAL, SMN, "thalamus_ucla", strata=co["sub"]["scanner"].astype(str).to_numpy())
    print(thalamus.drop_rule(res))
