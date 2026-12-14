"""Render the Neuromorphometrics volume from SPM (see README for attribution)."""
import sys
from pathlib import Path

import nibabel as nib
import numpy as np
from PIL import Image
from scipy import ndimage as ndi

# Look from the subject's left. Rows run superior to inferior, columns anterior to posterior.
atlas = nib.load(sys.argv[1])
assert atlas.shape == (121, 145, 121) and nib.aff2axcodes(atlas.affine) == ('L', 'A', 'S')
volume = np.asarray(atlas.dataobj, dtype=np.uint8)[110:59:-1, 135:7:-1, 107:9:-1].transpose(0, 2, 1)
tissue = (volume >= 100) | np.isin(volume, [30, 32, 37, 45, 48, 55, 58, 60, 62, 75])
scale = 4


def project(mask):
    # Interpolate each depth plane, saving the first visible surface per ray.
    depth = np.full(tuple(scale * s for s in mask.shape[1:]), -1., dtype='f')
    before = np.zeros_like(depth)
    for z, plane in enumerate(ndi.gaussian_filter(mask.astype('f'), .48)):
        after = ndi.zoom(plane, scale, order=1)
        hit = (depth < 0) & (after >= .42)
        depth[hit] = z - 1 + (.42 - before[hit]) / (after[hit] - before[hit])
        before = after
    return depth


def shade(depth, gold=False):
    valid = depth >= 0
    z = depth[tuple(ndi.distance_transform_edt(~valid, return_distances=False, return_indices=True))]
    z = ndi.gaussian_filter(z, 2.2)
    dy, dx = np.gradient(z * scale)
    light = (.8 - .55 * dy - .25 * dx) / np.sqrt(1 + dx**2 + dy**2)
    recess = np.maximum(0, z - ndi.gaussian_filter(z, 13))
    intensity = np.clip(.25 + .68 * light - .12 * recess, 0, 1)
    if gold:
        return [224, 97, 8] + intensity[..., None] * [45, 118, 52]
    return [21, 54, 72] + intensity[..., None] * [141, 174, 158]


def render(label, cut):
    selected = volume == label
    # Excise overlying tissue in a window following the target's silhouette.
    # Keep the entire labeled structure and tissue behind it in the volume.
    visible = tissue.copy()
    if cut:
        distance = ndi.distance_transform_edt(~selected.any(axis=0))
        far = np.where(selected)[0].max()
        visible &= (distance > 6) | (np.arange(len(volume))[:, None, None] > far) | selected
    depth = project(visible)
    rgb = shade(depth)
    if label:
        target = project(selected)
        hit = (target >= 0) & (target <= depth + .85)
        assert hit.any()
        rgb[hit] = shade(target, True)[hit]
    rgba = np.dstack((rgb, (depth >= 0) * 255))
    return Image.fromarray(np.uint8(np.clip(rgba, 0, 255))).resize((384, 294), Image.Resampling.LANCZOS)


# Neutral, postcentral gyrus, hippocampus, superior parietal lobule,
# thalamus, anterior insula, basal forebrain. Order matches NetworkLinks.vue.
frames = [(None, False), (177, False), (48, True), (199, False), (60, True), (103, True), (75, True)]
strip = Image.new('RGBA', (384, 294 * len(frames)))
for i, frame in enumerate(frames):
    strip.paste(render(*frame), (0, i * 294))
strip.save(Path(__file__).with_name('atlas.webp'), quality=82, method=6)
