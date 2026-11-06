# Kanade UMAP Explorer

Static (no backend) WebGL explorer of a precomputed Kanade UMAP: 20,000 cells (10k WT + 10k AD), 2,000 HVGs, 4-bit decile expression.
Not deployed. The Data & Downloads page is intentionally "TBD".

## Run locally
```bash
cd explorer
npm install
npm run dev        # uses public/data if present, else the SYNTHETIC demo in public/demo
npm run build && npm run preview
npm run typecheck && npm run lint && npm test
VITE_BASE=/my-repo/ npm run build   # project-scoped GitHub Pages base
```
Python tests: `python -m pytest scripts/tests`. Demo regeneration: `python scripts/make_demo_data.py`.

## Import real data
```bash
../tools/kanade-env/bin/python scripts/prepare_data.py \
  --input ../data/processed/s3_kanade/runs/cap500_hvg2k_mix_sexd1_unsup10_kl1_bd4_pw30_bw30_seed0_batchGSE/result.h5ad \
  --output public/data \
  --cells-csv data/s3_1_4_batch_umap.csv --embedding-csv data/s3_1_4_batch_umap.csv --embedding-cols umap_R2_1,umap_R2_2 \
  --genes-file <one-gene-per-line 2000 HVG list> \
  --expression-layer raw_logcp10k_hvg --quantization detected-positive \
  --sample-column sample --age-unit weeks --seed 42
python scripts/validate_data.py public/data
```
Use `--embedding-key X_umap` for an obsm embedding. For signed Kanade R2 colouring use `--expression-layer R2 --quantization pooled-all`.
The converter writes to a temp dir and replaces `public/data` only after validation.

Real build used here: seed0 `result.h5ad`. Cells and UMAP (`umap_R2_1/2`) come from the paper-figure file `data/s3_1_4_batch_umap.csv` (20,000 cells, WT 12,188 / AD 7,812). Without `--cells-csv`, the converter instead samples `--n-per-condition` cells per condition (GSM-stratified, seed 42). Colouring is `raw_logcp10k_hvg` detected-positive deciles.

## Windows and genes
The centre shows 1–6 linked UMAP windows (start: one large metadata window; `+ Window` adds up to 6). Each window picks a metadata field or one of the selected genes, a colormap (viridis, magma, plasma, inferno, cividis, turbo, YlOrBr, Blues) for gene/age colouring, and a scope (all cells, or WT only / AD only, so WT vs AD can be compared with the same pooled scale). Legends sit at the bottom-right of each window. The narrow right tab only selects genes: search, or panels (most variable / most detected / highest mean / microglia markers); click a gene to show it in a window. Zoom/pan can be linked or unlinked.

## Caveats
- `public/data` is git-ignored, but **everything in `public/` ends up in `dist/`**. Do not deploy a `dist/` built with real data without approval.
- Deciles are conditional on detection. They are not fold changes or absolute expression, and raw and R2 deciles are different quantities.
- Rendering is WebGL only (regl-scatterplot); the optional SVG detail view at high zoom is not implemented.
- Lasso: Shift+drag. Compare mode shares coordinates, camera and colour scale.
See `docs/DATA_FORMAT.md`.
