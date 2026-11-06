#!/usr/bin/env python3
"""Validate an exported data directory (no h5ad needed). Usage: validate_data.py public/demo"""
import json, sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).parent))
from kx_format import *

def validate(d):
    d = Path(d); m = json.loads((d / "manifest.json").read_text())
    assert m["schema_version"] == SCHEMA_VERSION, "schema_version"
    N, G = m["n_cells"], m["n_genes"]
    cells = json.loads((d / m["cells_file"]).read_text()); genes = json.loads((d / m["genes_file"]).read_text())
    assert len(cells) == N and len(genes) == G, "cells/genes length"
    assert len({c["cell_id"] for c in cells}) == N, "cell_id not unique"
    assert len({g["gene_id"] for g in genes}) == G, "gene_id not unique"
    emb = np.fromfile(d / m["embedding"]["file"], dtype="<f4")
    assert emb.size == 2 * N and np.isfinite(emb).all(), "embedding"
    cc = {}
    for c in cells: cc[c["condition"]] = cc.get(c["condition"], 0) + 1
    assert cc == m["condition_counts"], "condition counts"
    for c in cells:
        assert c["age_weeks"] is None or isinstance(c["age_weeks"], (int, float)), "age"
    q = m["expression"]["quantization"]; st = stride(N); gpc = m["expression"]["genes_per_chunk"]
    cache = {}
    for i, g in enumerate(genes):
        assert g["chunk"] == f"expression/chunk_{i // gpc:03d}.bin" and g["index"] == i % gpc, f"chunk ref {i}"
        if g["chunk"] not in cache: cache = {g["chunk"]: (d / g["chunk"]).read_bytes()}
        buf = cache[g["chunk"]]
        assert len(buf) % st == 0 and (g["index"] + 1) * st <= len(buf), "chunk size"
        codes = unpack_nibbles(buf[g["index"] * st:(g["index"] + 1) * st], N)
        bad = (codes > 10) & (codes != MISSING)
        assert not bad.any(), f"reserved code in gene {g['gene_id']}"
        if q == "pooled-all": assert not (codes == 0).any(), "code 0 in pooled-all"
    tot = sum(p.stat().st_size for p in (d / "expression").iterdir())
    print(f"OK {d}: {N} cells, {G} genes, expression {tot/1e6:.2f} MB")

if __name__ == "__main__":
    validate(sys.argv[1])
