"""Marker sanity check of the s2_1_1 cell classes: per class, N_TOP CMA markers and their expression in all seven
classes (for distribution plots elsewhere).

Input: data/original/bfm_ddqc_doublet/<sample>/ for every sample with status "ok" in
data/processed/s2_ddqc_scrublet_CMA/1_1_gsm_summary.tsv (sample = GSM, or GSM_k for split merged libraries); cell
classes from the "class" column of <sample>/cell_type.tsv.gz (barcodes in the same order as barcodes.tsv.gz).
  - classes: exc, inh, ast, odc, opc, mg, vascular (other / Unknown cells are not used)
  - candidate markers of a class: positive CMA markers (same database / tissue filter as s2_1_1: mouse, Uberon
    cerebral cortex or hippocampal formation) of the CL cell types mapped to that class by
    data/original/7_cma_celltype_class.csv; a gene can be a candidate of several classes
  - expression: Seurat LogNormalize, log1p(count / cell total * SCALE_FACTOR), cell total = column sum over all
    features (as s2_2_1); features are matched to marker symbols exactly, else case-insensitively; features mapped to
    the same symbol are summed
  - per sample x cell class x gene (only sample x class with >= MIN_CELLS cells): median, mean and detected fraction
    (count > 0) over the cells of the class, zeros included; a gene absent from the sample's features is NaN (not 0)
  - selection per class C (--select): candidate genes of C present in the features of >= MIN_SAMPLE_FRAC of the
    samples with >= MIN_CELLS cells of C, top N_TOP genes by
      vote (default): majority vote of the s2_1_1 top contributing markers (1_1_cluster_summary.tsv,
          top_contributing_markers of the clusters with assigned_class C, i.e. the 5 markers of the assigned CL cell
          type with the largest combined_score * cluster-mean scaled expression / sqrt(sum)); a gene gets one vote per
          sample in which it is a top marker of at least one cluster of class C; ranked by the fraction of the
          samples with a class C cluster that vote for it (ties: number of clusters, mean_of_median, gene symbol).
          Circular by construction: these markers decided the cluster labels
      expr: mean over the samples of the per-sample median in C (ties: mean of the per-sample mean, gene symbol);
          favours highly expressed, not necessarily specific genes

data/processed/s2_ddqc_scrublet_CMA/2_2_marker_ranking_<select>.tsv     - every candidate gene of every class,
    columns: marker_class, gene, n_samples_class (samples with >= MIN_CELLS cells of the class), n_samples_present,
    frac_samples_present, eligible (frac >= MIN_SAMPLE_FRAC), mean_of_median, median_of_median,
    frac_samples_median_gt0, mean_of_mean, mean_detected_frac, n_samples_vote_class (samples with a cluster of the
    class), n_samples_vote, frac_samples_vote, n_clusters_vote, rank (eligible genes only), selected
data/processed/s2_ddqc_scrublet_CMA/2_2_marker_expression_<select>.tsv.gz - the selected genes in all seven classes, one row
    per sample x selected (marker_class, gene) x cell_class with >= MIN_CELLS cells, columns: GSM, sample, Mesoregion,
    scsn, marker_class, marker_rank, gene, cell_class, n_cells, median, mean, detected_frac (NaN: gene absent)
data/processed/s2_ddqc_scrublet_CMA/2_2_class_qc.tsv            - one row per sample x cell class (the seven classes with
    >= 1 cell; no MIN_CELLS limit), columns: GSM, sample, Mesoregion, scsn, cell_class, n_cells, then for nUMI (cell
    total = column sum over all features) and nGene (features with count > 0; s2_1_1 features are unique symbols):
    <x>_mean, <x>_median, <x>_q25, <x>_q75, <x>_min, <x>_max over the cells of the class
data/processed/s2_ddqc_scrublet_CMA/2_2_marker_failed.tsv      - samples that could not be summarized (sample, error)
"""

import argparse
import gzip
import os
import warnings
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.io
import scipy.sparse
from tqdm import tqdm

REPO = Path(__file__).resolve().parents[1]
BFM = REPO / "data/original/bfm_ddqc_doublet"
OUT = REPO / "data/processed/s2_ddqc_scrublet_CMA"
SUMMARY = OUT / "1_1_gsm_summary.tsv"
CLUSTERS = OUT / "1_1_cluster_summary.tsv"
META = REPO / "data/original/6_metadata_261003.csv"
CMA_DB = REPO.parent / "cell-io-CountDataProcessor/tools/cellmarkeraccordion/v1.0.0/original_mouse_healthy.csv"
CLASS_TABLE = REPO / "data/original/7_cma_celltype_class.csv"
UBERONS = ["UBERON:0000956", "UBERON:0002421"]  # cerebral cortex, hippocampal formation (s2_1_1)
CLASSES = ["exc", "inh", "ast", "odc", "opc", "mg", "vascular"]
SCALE_FACTOR = 1e4
MIN_CELLS = 10
MIN_SAMPLE_FRAC = 0.5
N_TOP = 5
GENE_CHUNK = 128


def load_markers():
    """class -> sorted candidate marker symbols."""
    db = pd.read_csv(CMA_DB, dtype=str, keep_default_na=False, encoding="utf-8-sig",
                     usecols=["species", "Uberon_ID", "CL_celltype", "marker", "marker_type"])
    db = db[(db["species"] == "Mouse") & db["Uberon_ID"].isin(UBERONS) & (db["marker"] != "")]
    if (db["marker_type"] != "positive").any():
        raise ValueError("negative markers in the selected tissues")
    t = pd.read_csv(CLASS_TABLE, dtype=str, keep_default_na=False)
    missing = sorted(set(db["CL_celltype"]) - set(t["CL_celltype"]))
    if missing:
        raise ValueError(f"{CLASS_TABLE.name} lacks a class for {missing}")
    db = db.assign(cls=db["CL_celltype"].map(dict(zip(t["CL_celltype"], t["class"]))))
    return {c: sorted(set(db.loc[db["cls"] == c, "marker"])) for c in CLASSES}


def load_sample(sample):
    """Raw counts (features x cells, CSR), feature symbols and cell classes of one bfm_ddqc_doublet sample."""
    d = BFM / sample
    with gzip.open(d / "barcodes.tsv.gz", "rt") as f:
        barcodes = [line.rstrip("\n") for line in f]
    symbols = pd.read_csv(d / "features.tsv.gz", sep="\t", header=None, dtype=str, keep_default_na=False,
                          quoting=3)[0].to_numpy(dtype=object)
    mat = scipy.io.mmread(d / "matrix.mtx.gz").tocsr()
    if mat.shape != (len(symbols), len(barcodes)):
        raise ValueError(f"shape {mat.shape} != features {len(symbols)} x barcodes {len(barcodes)}")
    ct = pd.read_csv(d / "cell_type.tsv.gz", sep="\t", dtype=str, keep_default_na=False)
    if ct["barcode"].tolist() != barcodes:
        raise ValueError("cell_type.tsv.gz barcodes differ from barcodes.tsv.gz")
    return mat, symbols, ct["class"].to_numpy(dtype=object)


def summarize(sample, genes):
    """Per class with >= MIN_CELLS cells: n_cells and genes x (median, mean, detected_frac) arrays (NaN: absent);
    per class with >= 1 cell: nUMI / nGene summary."""
    mat, symbols, cls = load_sample(sample)
    totals = np.asarray(mat.sum(axis=0)).ravel().astype(np.float64)
    if (totals <= 0).any():
        raise ValueError(f"{int((totals <= 0).sum())} cells with zero total count")
    exact = {g: i for i, g in enumerate(genes)}
    lower = {g.lower(): i for i, g in enumerate(genes)}
    f2g = np.array([exact.get(s, lower.get(s.lower(), -1)) for s in symbols])
    use = np.flatnonzero(f2g >= 0)
    agg = scipy.sparse.csr_matrix((np.ones(len(use)), (f2g[use], use)), shape=(len(genes), len(symbols)))
    counts = (agg @ mat).tocsr()
    present = np.zeros(len(genes), dtype=bool)
    present[np.unique(f2g[use])] = True
    norm = counts.multiply(SCALE_FACTOR / totals[None, :]).tocsr().log1p().tocsc()
    n_gene = np.diff(mat.tocsc().indptr)  # mmread gives no explicit zeros
    out, qc = {}, []
    for c in CLASSES:
        idx = np.flatnonzero(cls == c)
        if len(idx):
            row = {"cell_class": c, "n_cells": len(idx)}
            for name, v in (("nUMI", totals[idx]), ("nGene", n_gene[idx])):
                q25, med, q75 = np.quantile(v, [0.25, 0.5, 0.75])
                row.update({f"{name}_mean": v.mean(), f"{name}_median": med, f"{name}_q25": q25,
                            f"{name}_q75": q75, f"{name}_min": v.min(), f"{name}_max": v.max()})
            qc.append(row)
        if len(idx) < MIN_CELLS:
            continue
        sub = norm[:, idx].tocsr()
        med, mean, det = (np.full(len(genes), np.nan) for _ in range(3))
        for s in range(0, len(genes), GENE_CHUNK):
            dense = sub[s:s + GENE_CHUNK].toarray()
            med[s:s + GENE_CHUNK] = np.median(dense, axis=1)
            mean[s:s + GENE_CHUNK] = dense.mean(axis=1)
            det[s:s + GENE_CHUNK] = (dense > 0).mean(axis=1)
        for a in (med, mean, det):
            a[~present] = np.nan
        out[c] = (len(idx), med, mean, det)
    return out, qc


def safe(sample, genes):
    try:
        return sample, summarize(sample, genes), None
    except Exception as e:
        return sample, None, f"{type(e).__name__}: {e}"


def write_tsv(df, path):
    tmp = path.with_name(f".{path.name}.tmp")
    df.to_csv(tmp, sep="\t", index=False, compression="gzip" if path.suffix == ".gz" else None)
    os.replace(tmp, path)


def load_targets():
    """ok samples of the s2_1_1 summary with their GSM, Mesoregion and scsn."""
    summ = pd.read_csv(SUMMARY, sep="\t", dtype=str, keep_default_na=False)
    if summ["sample"].duplicated().any():
        raise ValueError(f"duplicated samples in {SUMMARY}")
    meta = pd.read_csv(META, dtype=str)
    meta = meta[meta["DL_status"] == "Target"]
    if meta.groupby("GSM")["scsn"].nunique(dropna=False).gt(1).any():
        raise ValueError(f"conflicting scsn among the Target rows of a GSM in {META.name}")
    ok = summ[summ["status"] == "ok"][["GSM", "sample", "Mesoregion"]]
    ok = ok.join(meta.drop_duplicates("GSM").set_index("GSM")["scsn"], on="GSM")
    print(f"{len(ok)} ok samples ({ok['GSM'].nunique()} GSMs); {len(summ) - len(ok)} non-ok samples skipped",
          flush=True)
    return ok.set_index("sample")


def marker_votes(samples):
    """Per (class, gene): samples / clusters in which the gene is a top contributing marker of a class cluster."""
    cl = pd.read_csv(CLUSTERS, sep="\t", dtype=str, keep_default_na=False,
                     usecols=["sample", "cluster", "assigned_class", "top_contributing_markers"])
    cl = cl[cl["sample"].isin(samples) & cl["assigned_class"].isin(CLASSES) & (cl["top_contributing_markers"] != "")]
    x = cl.assign(gene=cl["top_contributing_markers"].str.split(",")).explode("gene")
    x["gene"] = x["gene"].str.rsplit(":", n=1).str[0]
    v = x.groupby(["assigned_class", "gene"]).agg(n_samples_vote=("sample", "nunique"),
                                                  n_clusters_vote=("cluster", "size"))
    n = cl.groupby("assigned_class")["sample"].nunique().rename("n_samples_vote_class")
    return v.join(n, on="assigned_class").rename_axis(["marker_class", "gene"]).reset_index()


def rank_markers(markers, gidx, res, votes, select):
    rows = []
    for c in CLASSES:
        samples = [s for s in res if c in res[s]]
        if not samples:
            continue
        cand = np.array([gidx[g] for g in markers[c]])
        med = np.array([res[s][c][1][cand] for s in samples])  # samples x candidates
        mean = np.array([res[s][c][2][cand] for s in samples])
        det = np.array([res[s][c][3][cand] for s in samples])
        n_present = (~np.isnan(med)).sum(axis=0)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)  # all-NaN columns (gene absent everywhere)
            df = pd.DataFrame({"marker_class": c, "gene": markers[c], "n_samples_class": len(samples),
                               "n_samples_present": n_present, "frac_samples_present": n_present / len(samples),
                               "mean_of_median": np.nanmean(med, axis=0), "median_of_median": np.nanmedian(med, axis=0),
                               "frac_samples_median_gt0": (med > 0).sum(axis=0) / np.maximum(n_present, 1),
                               "mean_of_mean": np.nanmean(mean, axis=0), "mean_detected_frac": np.nanmean(det, axis=0)})
        v = votes[votes["marker_class"] == c].drop(columns="marker_class")
        outside = sorted(set(v["gene"]) - set(markers[c]))
        if outside:
            raise ValueError(f"{CLUSTERS.name}: top markers of class {c} that are no {c} candidates: {outside}")
        df = df.merge(v.drop(columns="n_samples_vote_class"), on="gene", how="left")
        df.insert(df.columns.get_loc("n_samples_vote"), "n_samples_vote_class",
                  int(votes.loc[votes["marker_class"] == c, "n_samples_vote_class"].max()) if len(v) else 0)
        df[["n_samples_vote", "n_clusters_vote"]] = df[["n_samples_vote", "n_clusters_vote"]].fillna(0).astype(int)
        df.insert(df.columns.get_loc("n_clusters_vote"), "frac_samples_vote",
                  df["n_samples_vote"] / max(df["n_samples_vote_class"].iat[0], 1))
        df["eligible"] = df["frac_samples_present"] >= MIN_SAMPLE_FRAC
        keys = (["n_samples_vote", "n_clusters_vote", "mean_of_median"] if select == "vote" else
                ["mean_of_median", "mean_of_mean"])
        el = df[df["eligible"]].sort_values(keys + ["gene"], ascending=[False] * len(keys) + [True], kind="stable")
        df["rank"] = pd.Series(np.arange(1, len(el) + 1), index=el.index).reindex(df.index).astype("Int64")
        df["selected"] = df["rank"].le(N_TOP).fillna(False).astype(bool)
        rows.append(df.sort_values(["rank", "gene"], na_position="last", kind="stable"))
    return pd.concat(rows, ignore_index=True)


def expression_table(sel, gidx, res, targets):
    rows = []
    for s in targets.index:
        if s not in res:
            continue
        t = targets.loc[s]
        for c, (n, med, mean, det) in res[s].items():
            for mc, rank, g in sel[["marker_class", "rank", "gene"]].itertuples(index=False):
                i = gidx[g]
                rows.append((t["GSM"], s, t["Mesoregion"], t["scsn"], mc, int(rank), g, c, n, med[i], mean[i], det[i]))
    return pd.DataFrame(rows, columns=["GSM", "sample", "Mesoregion", "scsn", "marker_class", "marker_rank", "gene",
                                       "cell_class", "n_cells", "median", "mean", "detected_frac"])


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--workers", type=int, default=16)
    ap.add_argument("--select", choices=["vote", "expr"], default="vote", help="marker selection (see above)")
    ap.add_argument("--gsm", nargs="+", help="only these samples (output files get suffix _subset)")
    args = ap.parse_args()
    for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
        os.environ.setdefault(v, "1")

    targets = load_targets()
    if args.gsm:
        unknown = sorted(set(args.gsm) - set(targets.index))
        if unknown:
            raise SystemExit(f"not ok samples in {SUMMARY.name}: {unknown}")
        targets = targets.loc[args.gsm]
    markers = load_markers()
    genes = sorted(set().union(*markers.values()))
    gidx = {g: i for i, g in enumerate(genes)}
    print("candidate markers: " + ", ".join(f"{c}={len(m)}" for c, m in markers.items()) + f"; union {len(genes)}",
          flush=True)

    res, qc, failed = {}, {}, []
    with ProcessPoolExecutor(args.workers) as ex, tqdm(total=len(targets), unit="sample") as bar:
        futs = [ex.submit(safe, s, genes) for s in targets.index]
        for fut in as_completed(futs):
            sample, r, err = fut.result()
            if err:
                failed.append((sample, err))
            else:
                res[sample], qc[sample] = r
            bar.update()
            bar.set_postfix(done=len(res), failed=len(failed))

    suffix = "_subset" if args.gsm else ""
    ranking = rank_markers(markers, gidx, res, marker_votes(set(res)), args.select)
    write_tsv(ranking, OUT / f"2_2_marker_ranking_{args.select}{suffix}.tsv")
    sel = ranking[ranking["selected"]].sort_values(["marker_class", "rank"], key=lambda x: x.map(
        {c: i for i, c in enumerate(CLASSES)}) if x.name == "marker_class" else x, kind="stable")
    write_tsv(expression_table(sel, gidx, res, targets), OUT / f"2_2_marker_expression_{args.select}{suffix}.tsv.gz")
    meta_cols = ["GSM", "Mesoregion", "scsn"]
    cq = pd.concat([pd.DataFrame(qc[s]).assign(sample=s, **targets.loc[s, meta_cols].to_dict())
                    for s in targets.index if qc.get(s)], ignore_index=True)  # qc[s] empty: no cell of the 7 classes
    cq = cq[["GSM", "sample", "Mesoregion", "scsn"] + [c for c in cq if c not in ["GSM", "sample", *meta_cols]]]
    write_tsv(cq.astype({"n_cells": int, "nUMI_min": int, "nUMI_max": int, "nGene_min": int, "nGene_max": int}),
              OUT / f"2_2_class_qc{suffix}.tsv")
    write_tsv(pd.DataFrame(sorted(failed), columns=["sample", "error"]), OUT / f"2_2_marker_failed{suffix}.tsv")
    for c in CLASSES:
        s = sel[sel["marker_class"] == c]
        print(f"{c}: " + ", ".join(f"{g} (vote {v:.2f}, median {m:.2f})" for g, v, m in
                                   zip(s["gene"], s["frac_samples_vote"], s["mean_of_median"])))
    print(f"{len(res)} samples summarized; {len(failed)} failed")
