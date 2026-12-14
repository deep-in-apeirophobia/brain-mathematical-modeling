"""Pack both fsaverage5 surfaces and deep structure meshes for the slide 7 renderer."""
import gzip
import json
import struct
import sys
from pathlib import Path

import nibabel as nib
import numpy as np
from scipy.ndimage import gaussian_filter
from skimage.measure import marching_cubes

data = Path(sys.argv[1])
payload = bytearray()


def mesh(points, faces, groups, precision=1):
    # Store xyz in separate planes and delta-code the triangle indices for gzip.
    xyz = np.rint(points.T * precision)
    assert xyz.min() >= -128 and xyz.max() <= 127
    payload.extend(struct.pack('<II', len(points), faces.size))
    payload.extend(xyz.astype('i1').tobytes())
    payload.extend(np.broadcast_to(groups, len(points)).astype('u1').tobytes())
    payload.extend(np.diff(faces.flatten(), prepend=0).astype('<i2').tobytes())


codes = {'Vis': 1, 'SomMot': 1, 'DorsAttn': 2, 'SalVentAttn': 3, 'Default': 4}
for side in ('lh', 'rh'):
    points, faces = nib.load(data / f'{side}.gii.gz').agg_data()
    labels, _, names = nib.freesurfer.read_annot(data / f'{side}.annot')
    groups = np.zeros(len(points), dtype=int)
    for i, name in enumerate(names):
        if name.startswith(b'7Networks_'):
            code = codes.get(name.decode().split('_')[2], 0)
            groups[labels == i] = code
            if code:
                assert (labels == i).any()
    mesh(points, faces, groups)

atlas = nib.load(data / 'labels.nii')
volume = np.asarray(atlas.dataobj)
for code, labels in [(5, [47, 48]), (6, [75, 76]), (7, [59, 60])]:
    mask = np.isin(volume, labels).astype('f')
    points, faces, _, _ = marching_cubes(gaussian_filter(mask, .55), .45)
    mesh(nib.affines.apply_affine(atlas.affine, points), faces, code, 2)

# Keep the specimen in its own coordinate system, independent of the MNI atlas.
parts, triangles, ids = [], [], []
for i in range(1, 17):
    part = json.loads((data / f'aan-{i}.json').read_text())
    triangles.append(np.asarray(part['faces']) + len(ids))
    parts.append(part['vertices'])
    ids.extend([7 + i] * len(part['vertices']))
points = np.vstack(parts)
points -= (points.max(0) + points.min(0)) / 2
mesh(points, np.vstack(triangles), ids, 4)
Path(__file__).with_name('networks.gz').write_bytes(gzip.compress(payload, mtime=0))
