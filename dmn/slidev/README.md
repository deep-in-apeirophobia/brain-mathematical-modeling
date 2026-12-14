# DMN presentation

For optional Agent Platform (AP) control, copy `ap-display.example.html` to `ap-display.html` and set the page URL, keeping `?view=remote#live`. Set the trusted display origin in `ap-live.js` before embedding it in the AP export. Open `http://<Tailscale IP>:3030/ap` on the display and the private `/remote/<key>` link on the phone. The display forwards the current slide and highlight using origin-checked messages. The plain AP link stays self-paced. Tap the active region on slide 2 or network on slide 7 to clear it.

Slide 7 rotates once every 24 seconds while a system is selected. Hover the model to view the DMN. Both hemisphere surfaces carry the [Schaefer 100 parcel / 7 network labels](https://github.com/ThomasYeoLab/CBIG/tree/master/stable_projects/brain_parcellation/Schaefer2018_LocalGlobal/Parcellations/FreeSurfer5.3/fsaverage5/label). Salience includes ventral attention; sensory combines visual and somatomotor labels. See `CBIG-license.md`. The separate brainstem inset uses all 16 EXC001 regions, [OpenNeuro ds004640 v1.0.4](https://openneuro.org/datasets/ds004640/versions/1.0.4), CC0, via [neuroatlas-viewer](https://github.com/wkqchahwk/neuroatlas-viewer/tree/HEAD/web/atlases/aan-exc001/meshes). The models illustrate anatomy across different reference datasets, not a subject-specific registration. The hypothalamus is not separately delineated.

Regenerate `networks.gz` with `uv run --with scikit-image --with nibabel python build_networks.py DATA_DIR`. Put the Nilearn fsaverage5 pial surfaces in that directory as `lh.gii.gz` and `rh.gii.gz`, the corresponding Schaefer annotations as `lh.annot` and `rh.annot`, the SPM volume as `labels.nii`, and the brainstem meshes as `aan-1.json` through `aan-16.json`.

Slide 7 uses the [Neuromorphometrics atlas from SPM](https://github.com/spm/spm/blob/main/tpm/labels_Neuromorphometrics.xml), derived from the MICCAI 2012 Multi-Atlas Labeling Challenge. MRI scans originate from [OASIS](https://www.oasis-brains.org/). Labeled data provided by Neuromorphometrics, Inc. (http://Neuromorphometrics.com/) under academic subscription, CC BY-NC. The rendered views show representative left hemisphere structures, not full functional network maps. The renderer removes overlying tissue around deep structures for visibility.

To regenerate `atlas.webp`, download `labels_Neuromorphometrics.nii` from the same directory in SPM, then run `uv run --with numpy --with scipy --with pillow --with nibabel python render_atlas.py /path/to/labels_Neuromorphometrics.nii`.

Run these commands from `dmn/slidev` with Node 22 and pnpm 11:

```sh
pnpm install --frozen-lockfile --ignore-scripts
pnpm build
HOST=$(tailscale ip -4) node serve.mjs
```

Open `http://<Tailscale IP>:3030/` on the display. On the phone, use the same address with the private remote path printed at startup. Both devices need Tailscale access. Use the phone for navigation to keep the notes and display in sync. The display's keyboard only changes its own slide. For local editing use `pnpm dev`.

The remote reads each slide's `<header>` and final HTML comment in `slides.md`. Keep one of each per slide. Rebuild and restart after changes. To stop the current user service, run `systemctl --user stop dmn-slides`.

The anatomy slides render the left [fsaverage5 pial surface](https://github.com/nilearn/nilearn/blob/main/nilearn/datasets/data/fsaverage5/pial_left.gii.gz) from FreeSurfer via Nilearn. `cortex.bin` stores 10,242 XYZ triples as little-endian float32 followed by 20,480 triangle index triples as little-endian uint16. Shading illustrates folding. Numbered markers show approximate locations projected onto the surface, including deeper structures. The architecture diagram comes from the parent report.
