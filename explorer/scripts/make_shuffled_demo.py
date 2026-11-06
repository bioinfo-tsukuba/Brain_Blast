#!/usr/bin/env python3
"""Build a DEMO dataset from real data with deliberate perturbation / anonymisation (NOT measured data):
 - metadata: age_weeks, sex kept; condition -> Model 1/2 (random assignment, then --frac-model=20% shuffled);
   every other column -> anonymous labels (Region 1.., GSE 1.., ... in random order)
 - genes: renamed Gene 1.. in decreasing order of variance (var_input), written in that order
 - UMAP xy: + N(0, sigma^2) noise
 - each gene's expression codes: a random `frac` of cells permuted among themselves
 - cell_id / original_cell_id replaced by anonymous ids (barcodes are not kept)
Usage: make_shuffled_demo.py [--input public/data] [--output public/demo]"""
import argparse, json
from pathlib import Path
import numpy as np
from kx_format import *

KEEP = ["age_weeks", "sex"]
ANON = {"condition": "Model", "tissue": "Region", "gse_id": "GSE", "sample_id": "Sample", "technology": "Type", "genotype": "Genotype",
        "cell_type": "Cell type", "cluster": "Cluster"}

def anonymise(vals, prefix, rng):
    """None stays None; other labels -> 'prefix k', k=1.. in RANDOM order (frequency order would reveal WT vs AD)."""
    order = sorted({v for v in vals if v is not None}, key=str)
    order = [order[i] for i in rng.permutation(len(order))]
    mp = {v: f"{prefix} {k + 1}" for k, v in enumerate(order)}
    return [None if v is None else mp[v] for v in vals]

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
    ap.add_argument("--frac", type=float, default=0.5)
    ap.add_argument("--frac-model", type=float, default=0.2, help="fraction of Model labels shuffled")
    ap.add_argument("--noise-sd", type=float, default=1.0)
    ap.add_argument("--seed", type=int, default=42)
    a = ap.parse_args()
    rng = np.random.default_rng(a.seed)
    src, out = Path(a.input), Path(a.output)
    m = json.loads((src / "manifest.json").read_text())
    N, G = m["n_cells"], m["n_genes"]
    cells = json.loads((src / m["cells_file"]).read_text()); genes = json.loads((src / m["genes_file"]).read_text())
    out.mkdir(parents=True, exist_ok=True)

    # metadata
    anon = {k: anonymise([c.get(k) for c in cells], pre, rng) for k, pre in ANON.items()}
    anon["condition"] = shuffle_subset(np.array(anon["condition"], dtype=object), a.frac_model, rng)
    new_cells = []
    for i in range(N):
        d = {"cell_id": f"demo:{i:05d}", "original_cell_id": f"DEMO{i:05d}"}
        d.update({k: cells[i].get(k) for k in KEEP})
        d.update({k: anon[k][i] for k in ANON})
        new_cells.append(d)

    # embedding noise
    xy = np.fromfile(src / m["embedding"]["file"], "<f4").reshape(N, 2)
    xy = (xy + rng.normal(0, a.noise_sd, xy.shape)).astype("<f4")

    # expression: genes ranked by variance (desc), anonymised, per-gene shuffle of codes
    st = stride(N); cache = {}
    order = sorted(range(G), key=lambda j: -genes[j]["var_input"])
    def it():
        nonlocal cache
        for j in order:
            g = genes[j]
            if g["chunk"] not in cache: cache = {g["chunk"]: (src / g["chunk"]).read_bytes()}
            i = g["index"]
            yield shuffle_subset(unpack_nibbles(cache[g["chunk"]][i * st:(i + 1) * st], N), a.frac, rng)
    refs = write_chunks(out, it(), N, G)
    new_genes = []
    for r, (j, (f, i)) in enumerate(zip(order, refs)):
        g = dict(genes[j]); g.update(gene_id=f"gene_{r + 1:04d}", symbol=f"Gene {r + 1}", chunk=f, index=i)
        new_genes.append(g)
    genes = new_genes

    cc = {}
    for c in new_cells: cc[c["condition"]] = cc.get(c["condition"], 0) + 1
    m.update(title="GEXplorer", is_demo=True, condition_counts=cc, embedding={**m["embedding"], "name": "UMAP"},
             expression={**m["expression"], "scope": f"pooled_all_{N}_cells"},
             provenance=dict(source=f"DEMO derived from real data: labels anonymised, {a.frac:.0%} of each gene's cells shuffled, UMAP + N(0,{a.noise_sd}^2) noise. Not for biological interpretation.",
                             umap_key="perturbed", normalization=m.get("provenance", {}).get("normalization")),
             sampling=dict(seed=a.seed, strategy="shuffled_demo"))
    (out / "embedding.bin").write_bytes(xy.tobytes())
    (out / "cells.json").write_text(json.dumps(new_cells))
    (out / "genes.json").write_text(json.dumps(genes))
    (out / "manifest.json").write_text(json.dumps(m, indent=1))
    print("demo written to", out)
main()
