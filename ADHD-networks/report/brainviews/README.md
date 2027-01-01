# brainviews

Dependency-free brain maps for the standalone HTML report: four cortical views of the
fsaverage5 inflated surface (Schaefer-100, 7 networks) plus tiles for 14 subcortical
structures and 14 cerebellar network parcels, drawn on one `<canvas>`.

| File | What it is |
| --- | --- |
| `brainviews.js` | The built, self-contained script to inline or load in the report. **126 kB** (limit 400 kB). |
| `brainviews.src.js` | The renderer source. `build_views.py` injects the rasters at `/*__DATA__*/null`. Edit this one. |
| `build_views.py` | Rasterises the views and writes `brainviews.js`, `demo_data.js` and `preview/*.png`. |
| `demo.html`, `demo_data.js` | Demo: network map, diverging map, row layout, click to pick. |
| `preview/` | Per view: `_ids.png` (false colour ids), `_shade.png`, `_networks.png`. For eyeballing. |

## Rebuild

```sh
cd ADHD-networks/report/brainviews
uv run --no-project --with numpy --with pillow python build_views.py
```

Takes about 3 s on one core. Reads `../../data/surface.npz` and `../../data/connectome.npz`.
Open `demo.html` from disk to check the result (`demo.html#dark`, `#light`, and
`#light-test` prints a pick self-test under the row layout).

## Region indices (128 values)

- 0-99: Schaefer-100 parcels in the order of `names[:100]` in `connectome.npz` (0-49 left, 50-99 right).
- 100-113: subcortex, L then R: accumbens, amygdala, caudate, hippocampus, pallidum, putamen, thalamus.
- 114-127: cerebellum, L then R: Vis, SomMot, DorsAttn, SalVentAttn, Limbic, Cont, Default.

`NaN`, `null` and `undefined` mean "no data" and are drawn in `colors.nodata`.

## API

```js
drawBrain(canvas, values, opts)   // -> {vmax, layout}
pickRegion(canvas, event)         // -> region index 0-127, or -1
drawColorbar(canvas, opts)
```

`drawBrain` options (all optional):

| Option | Default | Meaning |
| --- | --- | --- |
| `layout` | 2 x 2 | `'row'` gives 4 x 1 (L lateral, L medial, R medial, R lateral). The 2 x 2 grid has lateral views on top, medial below, left hemisphere on the left. |
| `vmax` | 98th percentile of the finite `abs(values)` | Symmetric range of the diverging map. The value used is returned as `vmax`. |
| `mode` | diverging | `'categorical'`: values are integer indices into `palette`. |
| `palette` | | Array of CSS colours for categorical mode. |
| `highlight` | `[]` | Region indices to outline (cortex parcels and tiles). |
| `colors` | see below | `{neg, zero, pos, nodata, wall, bg, text, outline}`, any CSS colour string (not `var(...)`; resolve those with `getComputedStyle` first). |
| `shading` | `1` | 0 to 1, strength of the gyri/sulci shading. |
| `strip` | `true` | `false` hides the subcortex and cerebellum tiles. |
| `width` | `canvas.clientWidth` | CSS width to lay out for, if the canvas is not in the page yet. |
| `padding`, `dpr` | `4`, `devicePixelRatio` | |

Default colours: `neg #2a6fbb`, `zero #ecebe6`, `pos #c8323c`, `nodata #a9acb2`,
`wall #74787f`, `outline #111111` (with an automatic contrasting inner halo),
`bg` transparent, `text` the canvas's computed CSS `color`. So with no options the
map sits on the page background and the labels follow the theme.

Sizing: give the canvas a CSS width (`width: 100%`). `drawBrain` sets the backing store
to `clientWidth x devicePixelRatio`, and sets `height: auto` plus `aspect-ratio` on the
canvas, so the height follows the layout. Call it again on resize and on theme change.

`pickRegion(canvas, event)` takes any event with `clientX`/`clientY` and uses the layout
of the last `drawBrain` call on that canvas. The medial wall and empty space give -1.

`drawColorbar(canvas, {vmax, colors, label, format, width, height})`: horizontal bar with
`-vmax`, `0`, `+vmax` labels; `format` is an optional number formatter.

Also exported: `BRAINVIEWS.views`, `BRAINVIEWS.decode(i)` (decoded rasters of view `i`),
`BRAINVIEWS.extraNames` (names of regions 100-127), `BRAINVIEWS.defaultColors`.

## Data format

`window.BRAINVIEWS.views[i] = {name, w, h, ids, sw, sh, shade}` for `left-lateral`,
`left-medial`, `right-lateral`, `right-medial`.

- `ids`: base64 of a run-length coding, `(value, run length 1-255)` byte pairs in row-major
  order, of the `w x h` (300 x 220) uint8 id raster: 0 background, 1-100 parcel, 255 medial wall.
  No antialiasing; each pixel takes the label of the nearest vertex of the front-most triangle.
- `shade`: base64 of a plain uint8 raster at `sw x sh` (150 x 110), upsampled bilinearly on
  load. Head-light Lambert shading of the inflated surface times a sulcal-depth term
  (sulci darker), 255 = brightest.

Both differ from "plain base64 of uint8 at full size" to keep the file small (about
700 kB otherwise); use `BRAINVIEWS.decode(i)` to get plain full-size arrays.

## Label coding, as checked by `build_views.py`

`schaefer_100` in `surface.npz` has 20484 labels, left hemisphere first. 0 is the medial
wall (864 left, 872 right vertices). The left hemisphere holds exactly 1-50 and the right
exactly 51-100, and label `k` is `names[k-1]` (`7Networks_LH_*` for 1-50, `7Networks_RH_*`
for 51-100). The build asserts all of this and stops if it does not hold.

Note that `connectome.npz` has 116 names (one `Lcereb` and one `Rcereb`), while this
renderer takes 14 cerebellar values, seven networks per side.
