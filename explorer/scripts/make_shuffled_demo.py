#!/usr/bin/env python3
"""Build a DEMO dataset from real data with deliberate perturbation (NOT measured data):
 - each metadata column: an independent random `frac` of cells has its values permuted among themselves
 - UMAP xy: + N(0, sigma^2) noise
 - each gene's expression codes: a random `frac` of cells permuted among themselves
 - cell_id / original_cell_id replaced by anonymous ids (barcodes are not kept)
Usage: make_shuffled_demo.py [--input public/data] [--output public/demo]"""
import argparse, json
from pathlib import Path
import numpy as np
from kx_format import *

META = ["condition", "sample_id", "age_weeks", "sex", "tissue", "gse_id", "technology", "cell_type", "cluster", "genotype"]

def shuffle_subset(arr, frac, rng):
    """Permute a random frac of positions among themselves (returns a copy)."""
    out = arr.copy(); n = len(arr)
    idx = rng.choice(n, int(round(frac * n)), replace=False)
    out[idx] = arr[rng.permutation(idx)]
    return out

def main():
    root = Path(__file__).resolve().parents[1]
    ap = argparse.ArgumentParser()
    ap.add_argument("--input", default=str(root / "public/data"))
    ap.add_argument("--output", default=str(root / "public/demo"))
    ap.add_argument("--frac", type=float, default=0.2)
    ap.add_argument("--noise-sd", type=float, default=1.0)
    ap.add_argument("--seed", type=int, default=42)
    a = ap.parse_args()
    rng = np.random.default_rng(a.seed)
    src, out = Path(a.input), Path(a.output)
    m = json.loads((src / "manifest.json").read_text())
    N, G = m["n_cells"], m["n_genes"]
    cells = json.loads((src / m["cells_file"]).read_text()); genes = json.loads((src / m["genes_file"]).read_text())
    out.mkdir(parents=True, exist_ok=True)

    # metadata (independent shuffle per column -> e.g. one GSM can be both sc and sn)
    cols = {}
    for k in META:
        v = np.empty(N, dtype=object); v[:] = [c.get(k) for c in cells]
        cols[k] = shuffle_subset(v, a.frac, rng)
    new_cells = []
    for i in range(N):
        d = {"cell_id": f"demo:{i:05d}", "original_cell_id": f"DEMO{i:05d}"}
        d.update({k: cols[k][i] for k in META})
        new_cells.append(d)

    # embedding noise
    xy = np.fromfile(src / m["embedding"]["file"], "<f4").reshape(N, 2)
    xy = (xy + rng.normal(0, a.noise_sd, xy.shape)).astype("<f4")

    # expression: per-gene shuffle of codes
    st = stride(N); gpc = m["expression"]["genes_per_chunk"]; cache = {}
    def it():
        for g in genes:
            nonlocal cache
            if g["chunk"] not in cache: cache = {g["chunk"]: (src / g["chunk"]).read_bytes()}
            buf = cache[g["chunk"]]; i = g["index"]
            yield shuffle_subset(unpack_nibbles(buf[i * st:(i + 1) * st], N), a.frac, rng)
    refs = write_chunks(out, it(), N, G)
    for g, (f, i) in zip(genes, refs): g.update(chunk=f, index=i)

    cc = {}
    for c in new_cells: cc[c["condition"]] = cc.get(c["condition"], 0) + 1
    m.update(is_demo=True, condition_counts=cc,
             provenance=dict(source=f"DEMO derived from real data: {a.frac:.0%} of each metadata column and each gene shuffled, UMAP + N(0,{a.noise_sd}^2) noise. Not for biological interpretation.",
                             umap_key="perturbed", normalization=m.get("provenance", {}).get("normalization")),
             sampling=dict(seed=a.seed, strategy="shuffled_demo"))
    (out / "embedding.bin").write_bytes(xy.tobytes())
    (out / "cells.json").write_text(json.dumps(new_cells))
    (out / "genes.json").write_text(json.dumps(genes))
    (out / "manifest.json").write_text(json.dumps(m, indent=1))
    print("demo written to", out)
main()
