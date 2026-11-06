#!/usr/bin/env python3
"""Generate an obviously SYNTHETIC demo dataset using the production schema. Not measured data."""
import argparse, json
from pathlib import Path
import numpy as np
from kx_format import *

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--output", default=str(Path(__file__).resolve().parents[1] / "public/demo"))
    ap.add_argument("--n-per-condition", type=int, default=600)
    ap.add_argument("--n-genes", type=int, default=64)
    ap.add_argument("--seed", type=int, default=42)
    a = ap.parse_args()
    rng = np.random.default_rng(a.seed)
    out = Path(a.output); out.mkdir(parents=True, exist_ok=True)
    n = 2 * a.n_per_condition
    cond = np.array(["WT"] * a.n_per_condition + ["AD"] * a.n_per_condition)
    sample = np.array([f"DEMO_S{(i % 3) + 1 if c == 'WT' else (i % 3) + 4}" for i, c in enumerate(cond)])
    cl = rng.integers(0, 4, n)
    centers = np.array([[-4, 0], [0, 4], [4, 0], [0, -4]], float)
    xy = centers[cl] + rng.normal(0, 1.0, (n, 2)) + np.where(cond[:, None] == "AD", [0.6, 0.3], 0)
    perm = rng.permutation(n); cond, sample, cl, xy = cond[perm], sample[perm], cl[perm], xy[perm]
    age = rng.choice([8.0, 24.0, 52.0, None], n, p=[.3, .3, .3, .1])
    sex = rng.choice(["Male", "Female", None], n, p=[.45, .45, .1])
    tissue = rng.choice(["Cortex", "Hippocampus"], n)
    ctype = np.array(["DEMO type A", "DEMO type B", "DEMO type C", "DEMO type D"])[cl]
    cells = [dict(cell_id=f"demo:{sample[i]}:{i:05d}", original_cell_id=f"DEMO{i:05d}", condition=str(cond[i]),
                  sample_id=str(sample[i]), age_weeks=None if age[i] is None else float(age[i]),
                  sex=None if sex[i] is None else str(sex[i]), tissue=str(tissue[i]), gse_id=f"DEMO_GSE{1 + (sample[i][-1] > '3')}",
                  technology="snRNA-seq" if tissue[i] == "Cortex" else "scRNA-seq", cell_type=str(ctype[i]),
                  cluster=str(cl[i]), genotype=str(cond[i])) for i in range(n)]
    genes = []
    def it():
        for g in range(a.n_genes):
            mu = np.maximum(0, rng.normal(0.5, 1, 4)); eff = rng.normal(0, .4)
            lam = mu[cl] * (1 + (cond == "AD") * eff)
            v = np.where(rng.random(n) < 0.35, 0, np.log1p(rng.poisson(np.abs(lam) * 3 + .2)))
            if g == 5: v[rng.random(n) < .01] = np.nan
            codes = quantize_gene(v, "detected-positive")
            genes.append(dict(gene_id=f"DEMO{g:04d}", symbol=f"Demo{g:02d}" if g % 7 else "Demo_dup", detected_fraction=float(np.mean(codes[codes != MISSING] > 0)),
                              mean_input=float(np.nanmean(v)), var_input=float(np.nanvar(v)), bin_min=bin_minima(v, codes)))
            yield codes
    refs = write_chunks(out, it(), n, a.n_genes)
    for g, (f, i) in zip(genes, refs): g.update(chunk=f, index=i)
    (out / "embedding.bin").write_bytes(xy.astype("<f4").tobytes())
    (out / "cells.json").write_text(json.dumps(cells))
    (out / "genes.json").write_text(json.dumps(genes))
    manifest = dict(schema_version=SCHEMA_VERSION, title="Kanade UMAP Explorer", is_demo=True, n_cells=n, n_genes=a.n_genes,
        condition_counts={"WT": a.n_per_condition, "AD": a.n_per_condition},
        embedding=dict(name="SYNTHETIC demo embedding", file="embedding.bin", dtype="float32", shape=[n, 2], order="cell-major_xy"),
        cells_file="cells.json", genes_file="genes.json",
        expression=dict(source_layer="synthetic", quantization="detected-positive", scope=f"pooled_WT_AD_{n}_cells",
                        dtype="packed_uint4", genes_per_chunk=GENES_PER_CHUNK, missing_code=MISSING),
        sampling=dict(seed=a.seed, strategy="synthetic"), provenance=dict(source="SYNTHETIC DEMO - not measured data", umap_key="synthetic", normalization="synthetic"))
    (out / "manifest.json").write_text(json.dumps(manifest, indent=1))
    print("demo written to", out, "bytes expr:", sum(p.stat().st_size for p in (out / "expression").iterdir()))
main()
