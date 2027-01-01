"""Build the 128-region label volume on the cope grid: Schaefer-100 (7 networks) + 14 Harvard-Oxford
subcortical + 14 Buckner-7 cerebellar network x hemisphere regions. Writes DATA/atlas.npz and
DATA/atlas_labels.csv. Run: uv run --no-project --with nibabel --with numpy --with scipy python -I pipeline/04_atlas.py"""
import os, sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))  # -I drops the script dir
from s3util import *
import csv, numpy as np, nibabel as nib
from scipy.ndimage import map_coordinates

A = os.path.join(RAW, "atlas")
ref = nib.load(os.path.join(RAW, "probe", "cope1.nii.gz"))
shape, aff = ref.shape[:3], ref.affine
ijk = np.indices(shape).reshape(3, -1)
mm = aff[:3, :3] @ ijk + aff[:3, 3:4]

def resample(path):
    img = nib.load(path)
    d = np.asarray(img.dataobj).squeeze()
    inv = np.linalg.inv(img.affine)
    vox = inv[:3, :3] @ mm + inv[:3, 3:4]
    return map_coordinates(d, vox, order=0, mode="constant", cval=0).reshape(shape).round().astype(int)

conn = np.load(os.path.join(DATA, "connectome.npz"), allow_pickle=True)
names = [str(n) for n in conn["names"]]
assert len(names) >= 114, len(names)

# --- cortex
sch = resample(os.path.join(A, "schaefer100.nii.gz"))
tsv = list(csv.DictReader(open(os.path.join(A, "schaefer100.tsv")), delimiter="\t"))
sch_names = [r["name"] for r in tsv]
assert [int(r["index"]) for r in tsv] == list(range(1, 101))
assert sch_names == names[:100], "Schaefer label order differs from connectome.npz"
lab = np.where((sch >= 1) & (sch <= 100), sch, 0)

# --- subcortex (Harvard-Oxford, MNI152NLin6Asym; small template mismatch to 2009cAsym accepted)
ho = resample(os.path.join(A, "hospa.nii.gz"))
hot = {r["name"]: int(r["index"]) for r in csv.DictReader(open(os.path.join(A, "hospa.tsv")), delimiter="\t")}
sub = [("accumb", "Accumbens"), ("amyg", "Amygdala"), ("caud", "Caudate"), ("hippo", "Hippocampus"),
       ("pal", "Pallidum"), ("put", "Putamen"), ("thal", "Thalamus")]
sub_names = [h + s for h in "LR" for s, _ in sub]
assert sub_names == names[100:114], (sub_names, names[100:114])
k = 101
for h, H in (("L", "Left"), ("R", "Right")):
    for s, S in sub:
        lab[(ho == hot[f"{H} {S}"]) & (lab == 0)] = k
        k += 1

# --- cerebellum (Buckner 2011, 7 networks). Lookup table gives Network1..7 with the Yeo-7 colours:
# 1 purple Vis, 2 blue SomMot, 3 green DorsAttn, 4 violet SalVentAttn, 5 cream Limbic, 6 orange Cont, 7 red Default.
YEO = ["Vis", "SomMot", "DorsAttn", "SalVentAttn", "Limbic", "Cont", "Default"]
YEO_HEX = ["781286", "4682b4", "00760e", "c43afa", "dcf8a4", "e69422", "cd3e4e"]
lut = list(csv.DictReader(open(os.path.join(A, "buckner7.tsv")), delimiter="\t"))
for r, hx in zip(lut, YEO_HEX):
    a, b = r["color"].lstrip("#").lower(), hx
    assert max(abs(int(a[i:i+2], 16) - int(b[i:i+2], 16)) for i in (0, 2, 4)) <= 2, (r, hx)
bk = resample(os.path.join(A, "buckner7.nii"))
x = mm[0].reshape(shape)
cb_names = []
for h, side in (("L", x < 0), ("R", x >= 0)):
    for n, net in enumerate(YEO, 1):
        lab[(bk == n) & side & (lab == 0)] = k
        cb_names.append(f"{h}cereb_{net}")
        k += 1
assert k == 129
if len(names) >= 128:
    assert names[114:128] == cb_names, (names[114:128], cb_names)

regions = names[:100] + sub_names + cb_names
network = [n.split("_")[2] for n in names[:100]] + ["Subcortex"] * 14 + [n.split("_")[1] for n in cb_names]
group = ["cortex"] * 100 + ["subcortex"] * 14 + ["cerebellum"] * 14
hemi = [("L" if "_LH_" in n else "R") for n in names[:100]] + [n[0] for n in sub_names + cb_names]
nvox = np.array([(lab == i).sum() for i in range(1, 129)])
cent = np.array([mm[:, (lab == i).ravel()].mean(1) if nvox[i - 1] else [np.nan] * 3 for i in range(1, 129)])
small = nvox < 8
np.savez_compressed(os.path.join(DATA, "atlas.npz"), labels=lab.astype(np.int16), affine=aff, regions=np.array(regions),
                    network=np.array(network), group=np.array(group), hemisphere=np.array(hemi),
                    n_voxels=nvox, centroid_mm=cent.astype(np.float32), small=small)
with open(os.path.join(DATA, "atlas_labels.csv"), "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["index", "region", "network", "group", "hemisphere", "n_voxels", "x_mm", "y_mm", "z_mm", "fewer_than_8_voxels"])
    for i in range(128):
        w.writerow([i + 1, regions[i], network[i], group[i], hemi[i], nvox[i], *np.round(cent[i], 1), int(small[i])])
print("grid", shape, "voxel mm", np.abs(np.diag(aff)[:3]), "label order OK")
print("voxels: min", nvox.min(), "small:", [regions[i] for i in np.where(small)[0]])
for i in list(range(100, 128)):
    print(regions[i], nvox[i], np.round(cent[i], 0))
print("connectome keys", list(conn.keys()), len(names))
