"""Fetch the small static inputs: participants table, MRIQC group BOLD table, the three atlases with their
lookup tables, and one cope map + mask (sub-10171 stopsignal) that defines the target grid.
Run: python3 -I pipeline/00_fetch_static.py"""
import os, sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))  # -I drops the script dir
from s3util import *
TF = "https://templateflow.s3.amazonaws.com/"
CB = "https://raw.githubusercontent.com/DiedrichsenLab/cerebellar_atlases/master/Buckner_2011/"
A, M, P = (os.path.join(RAW, d) for d in ("atlas", "meta", "probe"))
pairs = [
    (GH + "participants.tsv", os.path.join(M, "participants.tsv")),
    (GH + "dataset_description.json", os.path.join(M, "dataset_description.json")),
    (BUCKET + DERIV + "mriqc/funcMRIQC.csv", os.path.join(M, "funcMRIQC.csv")),
    (TF + "tpl-MNI152NLin2009cAsym/tpl-MNI152NLin2009cAsym_res-02_atlas-Schaefer2018_desc-100Parcels7Networks_dseg.nii.gz", os.path.join(A, "schaefer100.nii.gz")),
    (TF + "tpl-MNI152NLin2009cAsym/tpl-MNI152NLin2009cAsym_atlas-Schaefer2018_desc-100Parcels7Networks_dseg.tsv", os.path.join(A, "schaefer100.tsv")),
    (TF + "tpl-MNI152NLin6Asym/tpl-MNI152NLin6Asym_res-02_atlas-HOSPA_desc-th25_dseg.nii.gz", os.path.join(A, "hospa.nii.gz")),
    (TF + "tpl-MNI152NLin6Asym/tpl-MNI152NLin6Asym_atlas-HOSPA_dseg.tsv", os.path.join(A, "hospa.tsv")),
    (CB + "atl-Buckner7_space-MNI_dseg.nii", os.path.join(A, "buckner7.nii")),
    (CB + "atl-Buckner7.tsv", os.path.join(A, "buckner7.tsv")),
    (BUCKET + DERIV + "task/sub-10171/stopsignal.feat/stats/cope1.nii.gz", os.path.join(P, "cope1.nii.gz")),
    (BUCKET + DERIV + "task/sub-10171/stopsignal.feat/mask.nii.gz", os.path.join(P, "mask.nii.gz")),
]
print(dict(zip([os.path.basename(d) for _, d in pairs], fetch_many(pairs, 4))))
