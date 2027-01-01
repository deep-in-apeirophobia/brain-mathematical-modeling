"""Rasterise four cortical views of fsaverage5 into parcel-id and shading rasters
and bundle them with brainviews.src.js into the self-contained brainviews.js.

    uv run --no-project --with numpy --with pillow python build_views.py

Inputs  (relative to this file): ../../data/surface.npz, ../../data/connectome.npz
Outputs (next to this file):     brainviews.js, demo_data.js, preview/*.png
"""
import base64
import json
from pathlib import Path

import numpy as np
from PIL import Image

HERE = Path(__file__).resolve().parent
DATA = HERE.parent.parent / "data"

W, H = 300, 220          # id raster size per view
SHADE_DIV = 2            # shading raster is stored at W/2 x H/2 (it is smooth)
SS = 2                   # shading is rendered at SS x and box-filtered down
MARGIN = 3               # px of empty border around the brain
WALL = 255

# name, hemisphere, camera side on the x axis (+1 = looking from +x towards -x)
VIEWS = [
    ("left-lateral", "left", -1),
    ("left-medial", "left", +1),
    ("right-lateral", "right", +1),
    ("right-medial", "right", -1),
]
NETWORKS = ["Vis", "SomMot", "DorsAttn", "SalVentAttn", "Limbic", "Cont", "Default"]
SUBCORTEX = ["accumb", "amyg", "caud", "hippo", "pal", "put", "thal"]


def check_labels(lab, nl, names):
    """Verify the schaefer_100 coding instead of assuming it."""
    left, right = lab[:nl], lab[nl:]
    assert lab.min() == 0 and lab.max() == 100, (lab.min(), lab.max())
    assert set(np.unique(left)) == set(range(0, 51)), "left must hold 0 and 1-50"
    assert set(np.unique(right)) == {0, *range(51, 101)}, "right must hold 0 and 51-100"
    for i in range(100):
        hemi = "LH" if i < 50 else "RH"
        assert names[i].startswith(f"7Networks_{hemi}_"), (i, names[i])


def vertex_normals(xyz, tri):
    fn = np.cross(xyz[tri[:, 1]] - xyz[tri[:, 0]], xyz[tri[:, 2]] - xyz[tri[:, 0]])
    vn = np.zeros_like(xyz, dtype=np.float64)
    for k in range(3):
        np.add.at(vn, tri[:, k], fn)
    vn /= np.linalg.norm(vn, axis=1, keepdims=True) + 1e-12
    # make them point outwards
    if np.sum(vn * (xyz - xyz.mean(0))) < 0:
        vn = -vn
    return vn


def rasterise(px, py, depth, tri, w, h):
    """Z-buffered barycentric fill. Returns (tri index or -1, bary weights) per pixel."""
    x = px[tri]; y = py[tri]; d = depth[tri]                      # (T, 3)
    x0 = np.ceil(x.min(1)).astype(int); x1 = np.floor(x.max(1)).astype(int)
    y0 = np.ceil(y.min(1)).astype(int); y1 = np.floor(y.max(1)).astype(int)
    area = (x[:, 1] - x[:, 0]) * (y[:, 2] - y[:, 0]) - (x[:, 2] - x[:, 0]) * (y[:, 1] - y[:, 0])
    ok = np.abs(area) > 1e-9
    c_pix, c_dep, c_tri, c_w = [], [], [], []
    for dy in range(int((y1 - y0).max()) + 1):
        for dx in range(int((x1 - x0).max()) + 1):
            qx = x0 + dx; qy = y0 + dy
            m = ok & (qx <= x1) & (qy <= y1) & (qx >= 0) & (qx < w) & (qy >= 0) & (qy < h)
            if not m.any():
                continue
            t = np.nonzero(m)[0]
            X = qx[t].astype(float); Y = qy[t].astype(float)
            xa, ya = x[t], y[t]
            w0 = ((xa[:, 1] - X) * (ya[:, 2] - Y) - (xa[:, 2] - X) * (ya[:, 1] - Y)) / area[t]
            w1 = ((xa[:, 2] - X) * (ya[:, 0] - Y) - (xa[:, 0] - X) * (ya[:, 2] - Y)) / area[t]
            w2 = 1.0 - w0 - w1
            ins = (w0 >= -1e-6) & (w1 >= -1e-6) & (w2 >= -1e-6)
            t = t[ins]; w0 = w0[ins]; w1 = w1[ins]; w2 = w2[ins]
            c_pix.append(qy[t] * w + qx[t])
            c_dep.append(w0 * d[t, 0] + w1 * d[t, 1] + w2 * d[t, 2])
            c_tri.append(t)
            c_w.append(np.stack([w0, w1, w2], 1))
    pix = np.concatenate(c_pix); dep = np.concatenate(c_dep)
    tr = np.concatenate(c_tri); bw = np.concatenate(c_w)
    order = np.lexsort((dep, pix))                # per pixel, nearest (largest depth) last
    pix, tr, bw = pix[order], tr[order], bw[order]
    last = np.r_[pix[1:] != pix[:-1], True]
    tri_img = np.full(w * h, -1, dtype=np.int64)
    bary = np.zeros((w * h, 3))
    tri_img[pix[last]] = tr[last]
    bary[pix[last]] = bw[last]
    return tri_img.reshape(h, w), bary.reshape(h, w, 3)


def rle(a):
    """(value, run length <= 255) byte pairs, row-major."""
    a = np.asarray(a, dtype=np.uint8).ravel()
    out = bytearray()
    starts = np.r_[0, np.nonzero(a[1:] != a[:-1])[0] + 1, a.size]
    for s, e in zip(starts[:-1], starts[1:]):
        n, v = int(e - s), int(a[s])
        while n > 0:
            k = min(n, 255)
            out += bytes((v, k))
            n -= k
    return bytes(out)


def main():
    s = np.load(DATA / "surface.npz", allow_pickle=True)
    c = np.load(DATA / "connectome.npz", allow_pickle=True)
    names = [str(n) for n in c["names"]]
    nets = [str(n) for n in c["nets"]]
    lab = s["schaefer_100"].astype(int)
    nl = len(s["left_xyz"])
    check_labels(lab, nl, names)
    labels = {"left": lab[:nl], "right": lab[nl:]}

    # one common scale for all views, from the union of both inflated hemispheres
    ext = np.concatenate([s["left_infl"], s["right_infl"]])
    ymin, ymax = ext[:, 1].min(), ext[:, 1].max()
    zmin, zmax = ext[:, 2].min(), ext[:, 2].max()
    scale = min((W - 2 * MARGIN) / (ymax - ymin), (H - 2 * MARGIN) / (zmax - zmin))

    (HERE / "preview").mkdir(exist_ok=True)
    net_rgb = np.array([[120, 18, 134], [70, 130, 180], [0, 118, 14], [196, 58, 250],
                        [220, 248, 164], [230, 148, 34], [205, 62, 78]], dtype=float)
    net_of = np.array([NETWORKS.index(n) for n in nets[:100]])

    out_views = []
    for name, hemi, side in VIEWS:
        xyz = s[f"{hemi}_infl"].astype(np.float64)
        tri = s[f"{hemi}_tri"]
        sulc = s[f"{hemi}_sulc"].astype(np.float64)
        vl = labels[hemi]
        # camera on the +x (side=+1) or -x side; anterior (+y) is then on the
        # right (+1) or left (-1) of the image; z is up.
        u = side * xyz[:, 1]
        v = xyz[:, 2]
        depth = side * xyz[:, 0]
        uc = side * (ymin + ymax) / 2
        vc = (zmin + zmax) / 2

        def project(w, h, k):
            px = (u - uc) * scale * k + (w - 1) / 2
            py = (h - 1) / 2 - (v - vc) * scale * k
            return px, py

        # --- parcel ids at native resolution, nearest vertex, no antialiasing
        px, py = project(W, H, 1)
        timg, bary = rasterise(px, py, depth, tri, W, H)
        hit = timg >= 0
        near = np.take_along_axis(tri[np.maximum(timg, 0)], bary.argmax(2)[..., None], 2)[..., 0]
        ids = np.where(hit, np.where(vl[near] == 0, WALL, vl[near]), 0).astype(np.uint8)

        # --- shading: head-light Lambert on the inflated surface x sulcal depth
        vn = vertex_normals(xyz, tri)
        light = np.array([side * 1.0, 0.0, 0.35]); light /= np.linalg.norm(light)
        lam = np.clip(vn @ light, 0, 1)
        vshade = (0.50 + 0.50 * lam ** 0.7) * (0.82 - 0.18 * np.tanh(1.8 * sulc))
        ws, hs = W * SS, H * SS
        pxs, pys = project(ws, hs, SS)
        # keep pixel centres aligned with the native grid
        pxs += (SS - 1) / 2 - (ws - 1) / 2 + SS * (W - 1) / 2
        pys += (SS - 1) / 2 - (hs - 1) / 2 + SS * (H - 1) / 2
        timg2, bary2 = rasterise(pxs, pys, depth, tri, ws, hs)
        sh = (vshade[tri[np.maximum(timg2, 0)]] * bary2).sum(2)
        hit2 = timg2 >= 0
        f = SS * SHADE_DIV
        num = (sh * hit2).reshape(H // SHADE_DIV, f, W // SHADE_DIV, f).sum((1, 3))
        den = hit2.reshape(H // SHADE_DIV, f, W // SHADE_DIV, f).sum((1, 3))
        shade = np.where(den > 0, num / np.maximum(den, 1), 0.0)
        # dilate into empty cells so bilinear upsampling stays clean at the silhouette
        for _ in range(3):
            empty = den == 0
            if not empty.any():
                break
            p = np.pad(shade, 1); q = np.pad((den > 0).astype(float), 1)
            nb = sum(p[1 + a:p.shape[0] - 1 + a, 1 + b:p.shape[1] - 1 + b]
                     for a in (-1, 0, 1) for b in (-1, 0, 1))
            nq = sum(q[1 + a:q.shape[0] - 1 + a, 1 + b:q.shape[1] - 1 + b]
                     for a in (-1, 0, 1) for b in (-1, 0, 1))
            fill = empty & (nq > 0)
            shade[fill] = nb[fill] / nq[fill]
            den = np.where(fill, 1, den)
        shade8 = np.clip(np.round(shade / vshade.max() * 255), 0, 255).astype(np.uint8)

        out_views.append({
            "name": name, "w": W, "h": H,
            "ids": base64.b64encode(rle(ids)).decode(),
            "sw": W // SHADE_DIV, "sh": H // SHADE_DIV,
            "shade": base64.b64encode(shade8.tobytes()).decode(),
        })

        # --- previews for eyeballing
        up = np.asarray(Image.fromarray(shade8).resize((W, H), Image.BILINEAR), dtype=float) / 255
        rgb = np.full((H, W, 3), 255.0)
        cortex = (ids > 0) & (ids < WALL)
        rgb[cortex] = net_rgb[net_of[ids[cortex] - 1]]
        rgb[ids == WALL] = 150
        rgb[ids > 0] *= up[ids > 0][:, None]
        Image.fromarray(rgb.astype(np.uint8)).save(HERE / "preview" / f"{name}_networks.png")
        g = np.where(ids > 0, up * 255, 255).astype(np.uint8)
        Image.fromarray(g).save(HERE / "preview" / f"{name}_shade.png")
        idp = np.zeros((H, W, 3), np.uint8)
        idp[..., 0] = (ids.astype(int) * 67) % 256
        idp[..., 1] = (ids.astype(int) * 131) % 256
        idp[..., 2] = (ids.astype(int) * 29 + 40 * (ids > 0)) % 256
        Image.fromarray(idp).save(HERE / "preview" / f"{name}_ids.png")
        present = np.unique(ids[cortex])
        print(f"{name}: {hit.mean():.0%} covered, {len(present)} parcels visible "
              f"({present.min()}-{present.max()}), wall px {(ids == WALL).sum()}")

    data = json.dumps({"views": out_views}, separators=(",", ":"))
    src = (HERE / "brainviews.src.js").read_text()
    assert "/*__DATA__*/null" in src
    js = src.replace("/*__DATA__*/null", data)
    (HERE / "brainviews.js").write_text(js)
    print(f"brainviews.js: {len(js.encode()) / 1000:.1f} kB")

    # region names and network index for the demo (0-6 networks, 7 = subcortex)
    reg_names = names[:114]
    reg_net = [NETWORKS.index(n) for n in nets[:100]] + [7] * 14
    for hemi in "LR":
        for i, n in enumerate(NETWORKS):
            reg_names.append(f"{hemi}cereb_{n}")
            reg_net.append(i)
    (HERE / "demo_data.js").write_text(
        "// generated by build_views.py from data/connectome.npz\n"
        f"window.DEMO_DATA = {json.dumps({'networks': NETWORKS + ['Subcortex'], 'names': reg_names, 'net': reg_net, 'centroid': np.round(c['centroid'][:114], 1).tolist()})};\n")


if __name__ == "__main__":
    main()
