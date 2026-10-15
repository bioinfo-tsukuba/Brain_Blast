"""Expression summary of X- and Y-linked genes per GSM (DL_status == "Target"), for plots elsewhere.

Features are resolved to gene symbols exactly as in s1_7_1 (non Gene Expression / spike-in / unnamed features dropped,
Ensembl-only features converted with BioMart). Per GSM:
  - cells: barcodes whose total count over the kept features is >= MIN_TOTAL_COUNTS
  - genes: symbols of data/original/0_sex_reference_genes.csv (matched by symbol only) that appear in the GSM's
    features; a feature symbol without an exact match is matched case-insensitively (e.g. all-uppercase
    GSM8774896, which has no Ensembl IDs); features sharing a symbol are summed into one count vector
  - Seurat default normalization (LogNormalize): log1p(count / cell total count * SCALE_FACTOR), where the cell total
    is over all kept features (= nCount_RNA)
  - per cell: sum of normalized X (Y) gene values and number of X (Y) genes with count > 0
  - Mean_sum_norm_count / Mean_feature_count: these per-cell values averaged over all cells (zeros included)

data/figure/s1_7_2_sex_summary.csv         - one row per GSM and chromosome (X, Y)
                                              columns: GSM, Chromosome, N_cells, N_genes, Mean_sum_norm_count,
                                              Mean_feature_count, Y_X_ratio_sum_norm_count,
                                              Y_X_ratio_feature_count (Y value / X value, same on both rows
                                              of a GSM), Sex (metadata)
data/figure/s1_7_2_sex_summary_failed.csv  - GSMs that could not be read, columns: GSM, error
"""

import gzip
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import pandas as pd
import scipy.io
import scipy.sparse

from s1_7_1_total_counts_per_cell import BFM, META, OUT, REPO, load_biomart, resolve_features

SEX_GENES = REPO / "data/original/0_sex_reference_genes.csv"
MIN_TOTAL_COUNTS = 100
SCALE_FACTOR = 1e4
N_WORKERS = 32
CHROMS = ["X", "Y"]


def load_sex_genes():
    df = pd.read_csv(SEX_GENES, dtype=str)
    return {c: set(df.loc[df["chromosome_name"] == c, "external_gene_name"].dropna()) for c in CHROMS}


def to_reference_symbols(symbols, sex_genes):
    """Feature symbol -> reference symbol (exact, else case-insensitive; reference has no case collisions)."""
    exact = set().union(*sex_genes.values())
    lower = {g.lower(): g for g in exact}
    return np.array([s if s is None or s in exact else lower.get(s.lower(), s) for s in symbols], dtype=object)


def summarize(gsm, ens2sym, sex_genes):
    d = BFM / gsm
    with gzip.open(d / "barcodes.tsv.gz", "rt") as f:
        n_bc = sum(1 for _ in f)
    feat = pd.read_csv(d / "features.tsv.gz", sep="\t", header=None, dtype=str, keep_default_na=False,
                       quoting=3)
    symbols, _ = resolve_features(feat, ens2sym)
    keep = symbols != None  # noqa: E711
    symbols = to_reference_symbols(symbols, sex_genes)
    mat = scipy.io.mmread(d / "matrix.mtx.gz").tocoo()
    if mat.shape == (n_bc, len(feat)) and mat.shape != (len(feat), n_bc):
        mat = mat.T  # cells x genes -> genes x cells
    if mat.shape != (len(feat), n_bc):
        raise ValueError(f"shape {mat.shape} != features {len(feat)} x barcodes {n_bc}")
    sel = keep[mat.row]
    totals = np.bincount(mat.col[sel], weights=mat.data[sel], minlength=n_bc)
    is_cell = totals >= MIN_TOTAL_COUNTS
    n_cells = int(is_cell.sum())
    cell_idx = np.cumsum(is_cell) - 1  # barcode -> column among kept cells

    rows = []
    for chrom in CHROMS:
        genes = sorted(set(symbols[keep]) & sex_genes[chrom])
        gene_idx = {g: i for i, g in enumerate(genes)}
        feat_to_gene = np.array([gene_idx.get(s, -1) for s in symbols])
        m = (feat_to_gene[mat.row] >= 0) & is_cell[mat.col]
        # duplicate (gene, cell) entries from features sharing a symbol are summed by tocsr()
        counts = scipy.sparse.coo_matrix((mat.data[m], (feat_to_gene[mat.row[m]], cell_idx[mat.col[m]])),
                                         shape=(len(genes), n_cells)).tocsr()
        counts.eliminate_zeros()
        if n_cells and genes:
            norm = counts.multiply(SCALE_FACTOR / totals[is_cell][None, :]).tocsr().log1p()
            sum_norm = np.asarray(norm.sum(axis=0)).ravel()
            n_features = counts.getnnz(axis=0)
            rows.append((chrom, len(genes), sum_norm.mean(), n_features.mean()))
        else:
            rows.append((chrom, len(genes), np.nan, np.nan))

    df = pd.DataFrame(rows, columns=["Chromosome", "N_genes", "Mean_sum_norm_count", "Mean_feature_count"])
    df.insert(0, "GSM", gsm)
    df.insert(2, "N_cells", n_cells)
    x, y = df.set_index("Chromosome").loc["X"], df.set_index("Chromosome").loc["Y"]
    with np.errstate(divide="ignore", invalid="ignore"):
        df["Y_X_ratio_sum_norm_count"] = np.float64(y["Mean_sum_norm_count"]) / x["Mean_sum_norm_count"]
        df["Y_X_ratio_feature_count"] = np.float64(y["Mean_feature_count"]) / x["Mean_feature_count"]
    return df


def safe(args):
    gsm, ens2sym, sex_genes = args
    try:
        return gsm, summarize(gsm, ens2sym, sex_genes), None
    except Exception as e:
        return gsm, None, f"{type(e).__name__}: {e}"


if __name__ == "__main__":
    OUT.mkdir(parents=True, exist_ok=True)
    ens2sym = load_biomart()
    sex_genes = load_sex_genes()
    print(f"sex reference genes: " + ", ".join(f"{c}={len(g)}" for c, g in sex_genes.items()), flush=True)
    meta = pd.read_csv(META)
    target = meta[meta["DL_status"] == "Target"]
    gsms = target["GSM"].tolist()
    results, failed = [], []
    with ProcessPoolExecutor(N_WORKERS) as ex:
        for i, (gsm, df, err) in enumerate(ex.map(safe, ((g, ens2sym, sex_genes) for g in gsms)), 1):
            if err:
                failed.append((gsm, err))
            else:
                results.append(df)
            print(f"[{i}/{len(gsms)}] {gsm} {'FAILED ' + err if err else df['N_cells'].iat[0]}", flush=True)
    out = pd.concat(results, ignore_index=True)
    out["Sex"] = out["GSM"].map(target.drop_duplicates("GSM").set_index("GSM")["Sex"])
    out.to_csv(OUT / "s1_7_2_sex_summary.csv", index=False)
    pd.DataFrame(failed, columns=["GSM", "error"]).to_csv(OUT / "s1_7_2_sex_summary_failed.csv", index=False)
    print(f"{len(results)} GSMs summarized; {len(failed)} failed")
