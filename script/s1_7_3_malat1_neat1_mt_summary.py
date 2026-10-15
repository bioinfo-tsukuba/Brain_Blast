"""Malat1 / Neat1 expression and mitochondrial read rate per GSM (DL_status == "Target"), for plots elsewhere.

Features are resolved to gene symbols exactly as in s1_7_1 (non Gene Expression / spike-in / unnamed features dropped,
Ensembl-only features converted with BioMart). Cells and normalization are the same as in s1_7_2. Per GSM:
  - cells: barcodes whose total count over the kept features is >= MIN_TOTAL_COUNTS
  - Malat1 / Neat1: features matched by symbol case-insensitively (e.g. all-uppercase GSM8774896); features sharing
    a symbol are summed into one count vector
  - Seurat default normalization (LogNormalize): log1p(count / cell total count * SCALE_FACTOR), where the cell total
    is over all kept features (= nCount_RNA)
  - <gene>_mean_norm_count: mean normalized expression over all cells (zeros included)
  - <gene>_detected_frac: fraction of cells with raw count > 0
  - mt genes: symbols starting with "mt-" or "mt." (case-insensitive; e.g. "MT.CO1" in GSM8774896); per cell
    mt percent = 100 * mt count / cell total (= Seurat PercentageFeatureSet(pattern = "^mt-")),
    summarized as mean and median over cells

data/figure/s1_7_3_malat1_neat1_mt_summary.csv         - one row per GSM
                                                          columns: GSM, N_cells, Malat1_n_features,
                                                          Malat1_mean_norm_count, Malat1_detected_frac,
                                                          Neat1_n_features, Neat1_mean_norm_count,
                                                          Neat1_detected_frac, N_mt_genes, Mean_mt_percent,
                                                          Median_mt_percent, scsn (metadata: sc / sn)
data/figure/s1_7_3_malat1_neat1_mt_summary_failed.csv  - GSMs that could not be read, columns: GSM, error
<gene>_n_features is the number of features merged into the gene (0: gene absent -> expression columns are NaN).
"""

import gzip
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import pandas as pd
import scipy.io

from s1_7_1_total_counts_per_cell import BFM, META, OUT, load_biomart, resolve_features

MIN_TOTAL_COUNTS = 100
SCALE_FACTOR = 1e4
N_WORKERS = 32
GENES = ["Malat1", "Neat1"]


def summarize(gsm, ens2sym):
    d = BFM / gsm
    with gzip.open(d / "barcodes.tsv.gz", "rt") as f:
        n_bc = sum(1 for _ in f)
    feat = pd.read_csv(d / "features.tsv.gz", sep="\t", header=None, dtype=str, keep_default_na=False,
                       quoting=3)
    symbols, _ = resolve_features(feat, ens2sym)
    keep = symbols != None  # noqa: E711
    lower = np.array([s.lower() if s else "" for s in symbols], dtype=object)
    mat = scipy.io.mmread(d / "matrix.mtx.gz").tocoo()
    if mat.shape == (n_bc, len(feat)) and mat.shape != (len(feat), n_bc):
        mat = mat.T  # cells x genes -> genes x cells
    if mat.shape != (len(feat), n_bc):
        raise ValueError(f"shape {mat.shape} != features {len(feat)} x barcodes {n_bc}")
    sel = keep[mat.row]
    totals = np.bincount(mat.col[sel], weights=mat.data[sel], minlength=n_bc)
    is_cell = totals >= MIN_TOTAL_COUNTS
    n_cells = int(is_cell.sum())
    cell_tot = totals[is_cell]

    def counts_per_cell(feature_mask):
        """Raw counts per kept cell summed over the masked features (duplicate symbols are summed)."""
        m = feature_mask[mat.row]
        return np.bincount(mat.col[m], weights=mat.data[m], minlength=n_bc)[is_cell]

    row = {"GSM": gsm, "N_cells": n_cells}
    for g in GENES:
        fmask = keep & (lower == g.lower())
        row[f"{g}_n_features"] = int(fmask.sum())
        if fmask.any() and n_cells:
            c = counts_per_cell(fmask)
            row[f"{g}_mean_norm_count"] = np.log1p(c / cell_tot * SCALE_FACTOR).mean()
            row[f"{g}_detected_frac"] = (c > 0).mean()
        else:
            row[f"{g}_mean_norm_count"] = row[f"{g}_detected_frac"] = np.nan

    mt_mask = keep & np.array([s.startswith(("mt-", "mt.")) for s in lower])
    row["N_mt_genes"] = len(set(lower[mt_mask]))
    if mt_mask.any() and n_cells:
        mt_pct = 100 * counts_per_cell(mt_mask) / cell_tot
        row["Mean_mt_percent"], row["Median_mt_percent"] = mt_pct.mean(), np.median(mt_pct)
    else:
        row["Mean_mt_percent"] = row["Median_mt_percent"] = np.nan
    return row


def safe(args):
    gsm, ens2sym = args
    try:
        return gsm, summarize(gsm, ens2sym), None
    except Exception as e:
        return gsm, None, f"{type(e).__name__}: {e}"


if __name__ == "__main__":
    OUT.mkdir(parents=True, exist_ok=True)
    ens2sym = load_biomart()
    meta = pd.read_csv(META)
    target = meta[meta["DL_status"] == "Target"]
    gsms = target["GSM"].tolist()
    results, failed = [], []
    with ProcessPoolExecutor(N_WORKERS) as ex:
        for i, (gsm, row, err) in enumerate(ex.map(safe, ((g, ens2sym) for g in gsms)), 1):
            if err:
                failed.append((gsm, err))
            else:
                results.append(row)
            print(f"[{i}/{len(gsms)}] {gsm} {'FAILED ' + err if err else row['N_cells']}", flush=True)
    out = pd.DataFrame(results)
    out["scsn"] = out["GSM"].map(target.drop_duplicates("GSM").set_index("GSM")["scsn"])
    out.to_csv(OUT / "s1_7_3_malat1_neat1_mt_summary.csv", index=False)
    pd.DataFrame(failed, columns=["GSM", "error"]).to_csv(OUT / "s1_7_3_malat1_neat1_mt_summary_failed.csv",
                                                          index=False)
    print(f"{len(results)} GSMs summarized; {len(failed)} failed")
