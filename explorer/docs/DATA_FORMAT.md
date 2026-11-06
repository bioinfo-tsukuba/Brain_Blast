# Data format (schema_version 1)
Directory (`public/demo` synthetic, `public/data` real, git-ignored): `manifest.json`, `cells.json`, `genes.json`, `embedding.bin`, `expression/chunk_NNN.bin`, `quality_report.json` (converter only).

- `embedding.bin`: little-endian float32 `[x0,y0,x1,y1,...]`; the shared, precomputed Kanade UMAP (never recomputed).
- `cells.json`: array in the same order as embedding and expression: cell_id, original_cell_id, condition, sample_id, age_weeks (normalised to weeks), sex (Male/Female/null), tissue, gse_id, technology, cell_type, cluster, genotype (null = unknown).
- `genes.json`: gene_id, symbol, detected_fraction, mean_input, bin_min (smallest input value of deciles 1..10), chunk, index.
- Expression chunks: gene-major, ≤32 genes per chunk, `ceil(N/2)` bytes per gene; even cell index in the low nibble, odd in the high nibble (padding nibble = 15).
- Codes: 0 undetected (detected-positive only), 1..10 decile, 15 missing; others reserved.

## Quantisation
Pooled over all displayed WT+AD cells, with one threshold set per gene (never per condition).
Ties: equal values are grouped; each group gets p=(n_below+n_equal/2)/n and bin=min(10,floor(10p)+1).
- `detected-positive`: raw zero → 0; strictly positive finite values → deciles among positives; non-finite → 15. Refused if the layer contains negatives.
- `pooled-all`: all finite values → deciles (for signed Kanade R2); code 0 unused; non-finite → 15.
Edge cases: all zero → all 0; constant positive → single bin; no valid values → all 15.
