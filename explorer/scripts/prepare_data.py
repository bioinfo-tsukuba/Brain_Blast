#!/usr/bin/env python3
"""Convert an AnnData .h5ad (+ precomputed embedding) into the static explorer format.

Run with the project env (anndata/scipy/pandas), e.g. tools/kanade-env/bin/python.
The embedding is NEVER recomputed: give --embedding-key (obsm) or --embedding-csv (index = obs_names).
"""
import argparse, json, shutil, sys, tempfile, time
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).parent))
from kx_format import *


def die(msg): sys.exit(f"ERROR: {msg}")


def sample_cells(obs, cond_col, sample_col, groups, n, seed):
    """Deterministic: per condition, allocate n across samples proportionally (largest remainder, capped)."""
    rng = np.random.default_rng(seed)
    chosen = []
    for g in groups:
        sub = obs.index[obs[cond_col] == g]
        if len(sub) < n:
            die(f"condition {g!r} has {len(sub)} < {n} cells (use --allow-small to take all)")
        sizes = obs.loc[sub, sample_col].value_counts()
        q = sizes / sizes.sum() * n
        alloc = np.floor(q).astype(int)
        rest = n - alloc.sum()
        for s in (q - alloc).sort_values(ascending=False, kind="stable").index[:rest]:
            alloc[s] += 1
        alloc = alloc.clip(upper=sizes)
        while alloc.sum() < n:  # redistribute if capped
            room = (sizes - alloc)[(sizes - alloc) > 0].sort_values(ascending=False, kind="stable")
            alloc[room.index[0]] += 1
        for s, k in alloc.items():
            if k:
                idx = obs.index[(obs[cond_col] == g) & (obs[sample_col] == s)]
                chosen.extend(rng.choice(np.asarray(idx), k, replace=False))
    return chosen


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--input", required=True); ap.add_argument("--output", required=True)
    ap.add_argument("--embedding-key"); ap.add_argument("--embedding-csv")
    ap.add_argument("--embedding-cols", default="umap1,umap2")
    ap.add_argument("--cells-csv", help="use exactly the cells (and order) of this CSV (column --cells-id-col) instead of sampling")
    ap.add_argument("--cells-id-col", default="cell_id")
    ap.add_argument("--embedding-name", default="Kanade UMAP")
    ap.add_argument("--genes-file", help="one gene per line (or TSV with header, first column)")
    ap.add_argument("--expression-layer", required=True, help="layer name, or 'X'")
    ap.add_argument("--quantization", required=True, choices=MODES)
    ap.add_argument("--condition-column", default="Model"); ap.add_argument("--groups", default="WT,AD")
    ap.add_argument("--sample-column", default="sample_id"); ap.add_argument("--age-column", default="age_weeks")
    ap.add_argument("--age-unit", required=True, choices=list(AGE_TO_WEEKS))
    ap.add_argument("--sex-column", default="Sex"); ap.add_argument("--tissue-column", default="Tissue")
    ap.add_argument("--gse-column", default="GSE"); ap.add_argument("--technology-column", default="scsn")
    ap.add_argument("--celltype-column"); ap.add_argument("--cluster-column"); ap.add_argument("--genotype-column", default="Genotype")
    ap.add_argument("--orig-id-column", default="barcode")
    ap.add_argument("--n-per-condition", type=int, default=10000); ap.add_argument("--allow-small", action="store_true")
    ap.add_argument("--seed", type=int, default=42); ap.add_argument("--title", default="Kanade UMAP Explorer")
    ap.add_argument("--source-note", default="TBD"); ap.add_argument("--normalization", default="TBD")
    a = ap.parse_args()
    import anndata as ad
    t0 = time.time()
    A = ad.read_h5ad(a.input, backed="r")
    print("obs columns:", list(A.obs.columns)); print("layers:", list(A.layers)); print("obsm:", list(A.obsm))
    obs = A.obs
    for c in (a.condition_column, a.sample_column, a.age_column):
        if c not in obs.columns: die(f"obs column {c!r} not found")
    if not (obs.index.is_unique): die("obs_names not unique")
    groups = a.groups.split(",")
    if a.embedding_key:
        if a.embedding_key not in A.obsm: die(f"obsm {a.embedding_key!r} missing")
        emb = pd.DataFrame(np.asarray(A.obsm[a.embedding_key])[:, :2], index=obs.index, columns=["x", "y"])
    elif a.embedding_csv:
        cols = a.embedding_cols.split(",")
        e = pd.read_csv(a.embedding_csv, index_col=0 if not a.cells_csv else a.cells_id_col)
        miss = [c for c in cols if c not in e.columns]
        if miss: die(f"embedding columns {miss} not in {a.embedding_csv}")
        e = e[cols]; e.columns = ["x", "y"]
        emb = e.reindex(obs.index)  # NaN for cells without coordinates (checked for selected cells below)
    else:
        die("provide --embedding-key or --embedding-csv (embedding is never recomputed)")
    if a.genes_file:
        genes = [l.split("\t")[0].strip() for l in open(a.genes_file) if l.strip()]
        if genes[0].lower() in ("gene", "gene_id", "symbol"): genes = genes[1:]
    else:
        if "highly_variable" not in A.var or int(A.var["highly_variable"].sum()) != 2000:
            die("no --genes-file and var['highly_variable'] does not have exactly 2000 True")
        genes = list(A.var_names[A.var["highly_variable"].values])
    if a.genes_file and len(genes) != 2000: print(f"WARNING: {len(genes)} genes (expected 2000)")
    missing = [g for g in genes if g not in A.var_names]
    if missing: die(f"{len(missing)} genes not in var: {missing[:5]}")
    if len(set(genes)) != len(genes): die("duplicate genes in list")
    n = a.n_per_condition
    if a.cells_csv:
        ids = pd.read_csv(a.cells_csv, usecols=[a.cells_id_col])[a.cells_id_col].tolist()
        if len(set(ids)) != len(ids): die("duplicate ids in --cells-csv")
        nf = [i for i in ids if i not in obs.index]
        if nf: die(f"{len(nf)} cells of --cells-csv not in h5ad obs_names, e.g. {nf[:3]}")
    elif a.allow_small:
        n = min(n, *(int((obs[a.condition_column] == g).sum()) for g in groups))
    if not a.cells_csv:
        ids = sample_cells(obs, a.condition_column, a.sample_column, groups, n, a.seed)
    order = obs.index.get_indexer(ids)
    if not a.cells_csv:
        order = order[np.lexsort((order, obs[a.condition_column].values[order] != groups[0]))]  # cond-major, original order inside
    if emb.iloc[order].isna().any().any(): die("embedding has NaN for selected cells")
    sel = obs.iloc[order]
    N = len(sel)
    print("selected", N, sel[a.condition_column].value_counts().to_dict())
    # expression: stream per gene block, only selected rows, only HVG columns
    gidx = A.var_names.get_indexer(genes)
    layer = A.X if a.expression_layer == "X" else A.layers[a.expression_layer]
    t = time.time()
    M = layer[np.sort(order)]  # backed sparse/dense row selection (sorted)
    rank = np.argsort(np.argsort(order))
    import scipy.sparse as sp
    M = M.tocsc() if sp.issparse(M) else np.asarray(M)
    print(f"loaded rows in {time.time()-t:.0f}s")
    # M rows are in sorted(order) order -> restore selection order
    inv = rank
    ginfo = []
    def it():
        for gi, j in enumerate(gidx):
            col = M[:, j]; col = col.toarray().ravel() if sp.issparse(M) else col
            col = col[inv].astype(np.float64)
            codes = quantize_gene(col, a.quantization)
            ok = codes != MISSING
            ginfo.append(dict(gene_id=genes[gi], symbol=genes[gi],
                              detected_fraction=float(np.mean(col[ok] > 0)) if ok.any() else None,
                              mean_input=float(np.nanmean(col)) if ok.any() else None,
                              var_input=float(np.nanvar(col)) if ok.any() else None, bin_min=bin_minima(col, codes)))
            yield codes
    out = Path(a.output)
    tmp = Path(tempfile.mkdtemp(prefix=out.name + ".tmp.", dir=out.parent if out.parent.exists() else None))
    try:
        refs = write_chunks(tmp, it(), N, len(genes))
        for g, (f, i) in zip(ginfo, refs): g.update(chunk=f, index=i)
        (tmp / "embedding.bin").write_bytes(emb.iloc[order].to_numpy("<f4").tobytes())
        def col(c): return sel[c].tolist() if c and c in sel.columns else [None] * N
        ageraw = pd.to_numeric(sel[a.age_column], errors="coerce") * AGE_TO_WEEKS[a.age_unit]
        cells = []
        for i, (cid, r) in enumerate(sel.iterrows()):
            ag = ageraw.iloc[i]
            cells.append(dict(cell_id=str(cid), original_cell_id=str(r.get(a.orig_id_column, cid)),
                condition=str(r[a.condition_column]), sample_id=str(r[a.sample_column]),
                age_weeks=None if pd.isna(ag) else round(float(ag), 3), sex=norm_sex(r.get(a.sex_column)),
                tissue=None if pd.isna(r.get(a.tissue_column)) else str(r.get(a.tissue_column)),
                gse_id=None if a.gse_column not in sel else str(r[a.gse_column]),
                technology=None if a.technology_column not in sel else str(r[a.technology_column]),
                cell_type=None if not a.celltype_column else str(r[a.celltype_column]),
                cluster=None if not a.cluster_column else str(r[a.cluster_column]),
                genotype=None if a.genotype_column not in sel else str(r[a.genotype_column])))
        (tmp / "cells.json").write_text(json.dumps(cells))
        (tmp / "genes.json").write_text(json.dumps(ginfo))
        cc = sel[a.condition_column].value_counts().to_dict()
        manifest = dict(schema_version=SCHEMA_VERSION, title=a.title, is_demo=False, n_cells=N, n_genes=len(genes),
            condition_counts={k: int(v) for k, v in cc.items()},
            embedding=dict(name=a.embedding_name, file="embedding.bin", dtype="float32", shape=[N, 2], order="cell-major_xy"),
            cells_file="cells.json", genes_file="genes.json",
            expression=dict(source_layer=a.expression_layer, quantization=a.quantization, scope=f"pooled_{'_'.join(groups)}_{N}_cells",
                            dtype="packed_uint4", genes_per_chunk=GENES_PER_CHUNK, missing_code=MISSING),
            sampling=dict(seed=a.seed, strategy="fixed_cell_list" if a.cells_csv else "condition_and_sample_stratified"),
            provenance=dict(source=a.source_note, umap_key=a.embedding_key or a.embedding_csv, normalization=a.normalization,
                            age_unit_input=a.age_unit))
        (tmp / "manifest.json").write_text(json.dumps(manifest, indent=1))
        rep = dict(input=a.input, expression_layer=a.expression_layer, quantization=a.quantization, seed=a.seed,
                   condition_counts=manifest["condition_counts"], per_sample=sel.groupby([a.condition_column, a.sample_column], observed=True).size().rename("n").reset_index().to_dict("records"),
                   age_unit=a.age_unit, age_missing=int(ageraw.isna().sum()),
                   output_bytes=sum(p.stat().st_size for p in tmp.rglob("*") if p.is_file()), elapsed_sec=time.time() - t0)
        (tmp / "quality_report.json").write_text(json.dumps(rep, indent=1))
        sys.path.insert(0, str(Path(__file__).parent)); import validate_data
        validate_data.validate(tmp)
        if out.exists(): shutil.rmtree(out)
        tmp.rename(out)
    except BaseException:
        shutil.rmtree(tmp, ignore_errors=True); raise
    print("wrote", out)

main()
