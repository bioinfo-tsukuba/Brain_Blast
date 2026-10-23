"""X/Y-linked gene, Malat1 / Neat1 and mitochondrial read summaries per sample after DDQC + Scrublet (for plots elsewhere).

Redo of s1_7_2 (sex genes) and s1_7_3 (Malat1 / Neat1 / mt) on the s2_1_1 output; output columns are unchanged.
Input: data/original/bfm_ddqc_doublet/<sample>/ for every sample with status "ok" in
data/processed/s2_ddqc_scrublet_CMA/1_1_gsm_summary.tsv (sample = GSM, or GSM_k for split merged libraries).
  - features are already mouse gene symbols (s2_1_1 resolved them with s1_7_1 resolve_features), so no BioMart step
  - cells: every barcode of the sample (already filtered by s2_1_1; no nUMI >= 100 filter here)
  - cell total (= nCount_RNA) is the column sum over all features
  - Seurat default normalization (LogNormalize): log1p(count / cell total * SCALE_FACTOR)
  - symbols are matched as in s1_7_2 / s1_7_3: sex reference genes exact, else case-insensitive; Malat1 / Neat1
    case-insensitive; mt genes: symbols starting with "mt-" or "mt." (case-insensitive); features mapped to the same
    gene are summed into one count vector
Sex / scsn come from the metadata row (DL_status == "Target") of the sample's GSM; for the split GSE185862 (Allen)
samples GSM_k, Sex is taken per sample from data/original/AT_HAMMING_GSE185862_sex.csv (synthetic_GSM = sample,
replicate = library tag, sex M / F -> Male / Female), overriding the GSM-level value (e.g. "Mix").

data/figure/s2_2_1_sex_summary.csv                - one row per sample and chromosome (X, Y)
                                                     columns: GSM (= sample), Chromosome, N_cells, N_genes,
                                                     Mean_sum_norm_count, Mean_feature_count,
                                                     Y_X_ratio_sum_norm_count, Y_X_ratio_feature_count
                                                     (Y value / X value, same on both rows of a sample), Sex
  N_genes: sex reference genes found in the features; per cell the normalized values of the chromosome's genes are
  summed (sum_norm) and genes with count > 0 counted (feature_count); Mean_*: averaged over all cells (zeros included)
data/figure/s2_2_1_malat1_neat1_mt_summary.csv    - one row per sample
                                                     columns: GSM (= sample), N_cells, Malat1_n_features,
                                                     Malat1_mean_norm_count, Malat1_detected_frac,
                                                     Neat1_n_features, Neat1_mean_norm_count, Neat1_detected_frac,
                                                     N_mt_genes, Mean_mt_percent, Median_mt_percent, scsn
  <gene>_n_features: features merged into the gene (0: absent -> NaN); <gene>_detected_frac: cells with count > 0;
  mt percent = 100 * mt count / cell total (= Seurat PercentageFeatureSet(pattern = "^mt-")), mean / median over cells
data/figure/s2_2_1_p_male_scsn.csv               - P(male) curve vs log10 Y/X ratio, per scsn (line for plots)
                                                     columns: scsn, log10_YX, p_male
  log10_YX = log10(Y_X_ratio_sum_norm_count + 1e-5); per scsn a 2-class Gaussian with tied variance is fitted to the
  samples labelled Male / Female (class means, pooled variance, prior = Male fraction); p_male = posterior of Male on
  a grid of log10_YX (P_MALE_GRID). Same model as s3_1_1 stage_sex (fig/sex_gmm.png), but fitted on all s2_2_1
  samples (s3_1_1 uses only Kanade-eligible samples). Samples with NaN ratio are dropped.
  --p-male-only: recompute only this file from the existing sex / malat1 summaries (no sample reading)
data/figure/s2_2_1_failed.csv                     - samples that could not be summarized, columns: GSM (= sample), error
"""

import argparse
import gzip
import os
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.io
import scipy.sparse
from tqdm import tqdm

REPO = Path(__file__).resolve().parents[1]
BFM = REPO / "data/original/bfm_ddqc_doublet"
SUMMARY = REPO / "data/processed/s2_ddqc_scrublet_CMA/1_1_gsm_summary.tsv"
META = REPO / "data/original/6_metadata_261003.csv"
SAMPLE_SEX = REPO / "data/original/AT_HAMMING_GSE185862_sex.csv"
SEX_LABEL = {"M": "Male", "F": "Female"}
SEX_GENES = REPO / "data/original/0_sex_reference_genes.csv"
OUT = REPO / "data/figure"
SCALE_FACTOR = 1e4
CHROMS = ["X", "Y"]
GENES = ["Malat1", "Neat1"]
YX_PSEUDO = 1e-5
P_MALE_GRID = np.round(np.arange(-5.1, -1.0 + 1e-9, 0.01), 2)


def load_sex_genes():
    df = pd.read_csv(SEX_GENES, dtype=str)
    return {c: set(df.loc[df["chromosome_name"] == c, "external_gene_name"].dropna()) for c in CHROMS}


def to_reference_symbols(symbols, sex_genes):
    """Feature symbol -> reference symbol (exact, else case-insensitive; reference has no case collisions)."""
    exact = set().union(*sex_genes.values())
    lower = {g.lower(): g for g in exact}
    return np.array([s if s in exact else lower.get(s.lower(), s) for s in symbols], dtype=object)


def load_sample(sample):
    """Raw counts (genes x cells, CSR) and feature symbols of one bfm_ddqc_doublet sample."""
    d = BFM / sample
    with gzip.open(d / "barcodes.tsv.gz", "rt") as f:
        n_bc = sum(1 for _ in f)
    symbols = pd.read_csv(d / "features.tsv.gz", sep="\t", header=None, dtype=str, keep_default_na=False,
                          quoting=3)[0].to_numpy(dtype=object)
    mat = scipy.io.mmread(d / "matrix.mtx.gz").tocsr()
    if mat.shape != (len(symbols), n_bc):
        raise ValueError(f"shape {mat.shape} != features {len(symbols)} x barcodes {n_bc}")
    return mat, symbols


def gene_counts(mat, feat_to_gene, n_genes):
    """Sum feature rows into gene rows (feat_to_gene = -1: not used) -> genes x cells CSR."""
    use = np.flatnonzero(feat_to_gene >= 0)
    agg = scipy.sparse.csr_matrix((np.ones(len(use)), (feat_to_gene[use], use)), shape=(n_genes, mat.shape[0]))
    counts = (agg @ mat).tocsr()
    counts.eliminate_zeros()
    return counts


def sex_summary(sample, mat, symbols, totals, sex_genes):
    n_cells = mat.shape[1]
    ref = to_reference_symbols(symbols, sex_genes)
    rows = []
    for chrom in CHROMS:
        genes = sorted(set(ref) & sex_genes[chrom])
        gene_idx = {g: i for i, g in enumerate(genes)}
        counts = gene_counts(mat, np.array([gene_idx.get(s, -1) for s in ref]), len(genes))
        if n_cells and genes:
            norm = counts.multiply(SCALE_FACTOR / totals[None, :]).tocsr().log1p()
            rows.append((chrom, len(genes), np.asarray(norm.sum(axis=0)).ravel().mean(),
                         counts.getnnz(axis=0).mean()))
        else:
            rows.append((chrom, len(genes), np.nan, np.nan))
    df = pd.DataFrame(rows, columns=["Chromosome", "N_genes", "Mean_sum_norm_count", "Mean_feature_count"])
    df.insert(0, "GSM", sample)
    df.insert(2, "N_cells", n_cells)
    x, y = df.set_index("Chromosome").loc["X"], df.set_index("Chromosome").loc["Y"]
    with np.errstate(divide="ignore", invalid="ignore"):
        df["Y_X_ratio_sum_norm_count"] = np.float64(y["Mean_sum_norm_count"]) / x["Mean_sum_norm_count"]
        df["Y_X_ratio_feature_count"] = np.float64(y["Mean_feature_count"]) / x["Mean_feature_count"]
    return df


def malat1_neat1_mt_summary(sample, mat, symbols, totals):
    n_cells = mat.shape[1]
    lower = np.array([s.lower() for s in symbols], dtype=object)

    def counts_per_cell(feature_mask):
        return np.asarray(mat[np.flatnonzero(feature_mask)].sum(axis=0)).ravel()

    row = {"GSM": sample, "N_cells": n_cells}
    for g in GENES:
        fmask = lower == g.lower()
        row[f"{g}_n_features"] = int(fmask.sum())
        if fmask.any() and n_cells:
            c = counts_per_cell(fmask)
            row[f"{g}_mean_norm_count"] = np.log1p(c / totals * SCALE_FACTOR).mean()
            row[f"{g}_detected_frac"] = (c > 0).mean()
        else:
            row[f"{g}_mean_norm_count"] = row[f"{g}_detected_frac"] = np.nan

    mt_mask = np.array([s.startswith(("mt-", "mt.")) for s in lower], dtype=bool)
    row["N_mt_genes"] = len(set(lower[mt_mask]))
    if mt_mask.any() and n_cells:
        mt_pct = 100 * counts_per_cell(mt_mask) / totals
        row["Mean_mt_percent"], row["Median_mt_percent"] = mt_pct.mean(), np.median(mt_pct)
    else:
        row["Mean_mt_percent"] = row["Median_mt_percent"] = np.nan
    return row


def summarize(sample, sex_genes):
    mat, symbols = load_sample(sample)
    totals = np.asarray(mat.sum(axis=0)).ravel().astype(np.float64)
    if (totals <= 0).any():
        raise ValueError(f"{int((totals <= 0).sum())} cells with zero total count")
    return sex_summary(sample, mat, symbols, totals, sex_genes), malat1_neat1_mt_summary(sample, mat, symbols, totals)


def safe(sample, sex_genes):
    try:
        return sample, summarize(sample, sex_genes), None
    except Exception as e:
        return sample, None, f"{type(e).__name__}: {e}"


def write_csv(df, path):
    tmp = path.with_name(f".{path.name}.tmp")
    df.to_csv(tmp, index=False)
    os.replace(tmp, path)


def p_male_curve(sex, scsn):
    """Tied-variance 2-Gaussian posterior P(male) on P_MALE_GRID per scsn (fit on Male / Female labelled samples)."""
    y = sex[sex["Chromosome"] == "Y"].copy()
    y["scsn"] = y["GSM"].map(scsn)
    y = y[y["Y_X_ratio_sum_norm_count"].notna()]
    y["log10_YX"] = np.log10(y["Y_X_ratio_sum_norm_count"] + YX_PSEUDO)
    rows = []
    for sc, d in y.groupby("scsn"):
        xm, xf = d.loc[d["Sex"] == "Male", "log10_YX"], d.loc[d["Sex"] == "Female", "log10_YX"]
        mu_m, mu_f = xm.mean(), xf.mean()
        var = (((xm - mu_m) ** 2).sum() + ((xf - mu_f) ** 2).sum()) / (len(xm) + len(xf) - 2)
        w_m = len(xm) / (len(xm) + len(xf))
        lm = np.log(w_m) - (P_MALE_GRID - mu_m) ** 2 / (2 * var)
        lf = np.log(1 - w_m) - (P_MALE_GRID - mu_f) ** 2 / (2 * var)
        rows.append(pd.DataFrame({"scsn": sc, "log10_YX": P_MALE_GRID, "p_male": 1 / (1 + np.exp(lf - lm))}))
        x = d["log10_YX"].to_numpy()
        pm = 1 / (1 + np.exp(np.log(1 - w_m) - (x - mu_f) ** 2 / (2 * var) - np.log(w_m) + (x - mu_m) ** 2 / (2 * var)))
        k = d["Sex"].isin(["Male", "Female"]).to_numpy()
        agree = ((pm[k] >= 0.5) == (d["Sex"].to_numpy()[k] == "Male")).mean()
        print(f"P(male) {sc}: n_male={len(xm)} n_female={len(xf)} mean_male={mu_m:.3f} mean_female={mu_f:.3f} "
              f"sd_tied={np.sqrt(var):.3f} weight_male={w_m:.3f} known-label agreement={agree:.1%} "
              f"p=0.5 at log10_YX={(mu_m + mu_f) / 2 + var * np.log((1 - w_m) / w_m) / (mu_m - mu_f):.3f}", flush=True)
    return pd.concat(rows, ignore_index=True)


def apply_sample_sex(ok, summ):
    """Override Sex with the per-sample table for the samples it lists (checked against GSM and library tag)."""
    ss = pd.read_csv(SAMPLE_SEX, dtype=str)
    if ss["synthetic_GSM"].duplicated().any():
        raise ValueError(f"duplicated synthetic_GSM in {SAMPLE_SEX.name}")
    bad = sorted(set(ss["sex"]) - set(SEX_LABEL))
    if bad:
        raise ValueError(f"unknown sex values in {SAMPLE_SEX.name}: {bad}")
    ss = ss.set_index("synthetic_GSM")
    hit = ok[ok["sample"].isin(ss.index)].copy()
    tag = summ.set_index("sample").loc[hit["sample"], "replicate_tag"].str.replace(r"^\|-", "", regex=True)
    ref = ss.loc[hit["sample"]]
    mism = hit["sample"][(ref["GSM"].to_numpy() != hit["GSM"].to_numpy()) | (ref["replicate"].to_numpy() != tag.to_numpy())]
    if len(mism):
        raise ValueError(f"{SAMPLE_SEX.name} GSM / replicate tag disagrees with {SUMMARY.name}: {list(mism)}")
    # every ok sample of a GSM listed in the table must be covered
    uncovered = ok[ok["GSM"].isin(set(ss["GSM"])) & ~ok["sample"].isin(ss.index)]
    if len(uncovered):
        raise ValueError(f"samples of {SAMPLE_SEX.name} GSMs without a sex entry: {list(uncovered['sample'])}")
    ok = ok.copy()
    ok.loc[hit.index, "Sex"] = ref["sex"].map(SEX_LABEL).to_numpy()
    unused = sorted(set(ss["GSM"]) - set(ok["GSM"]))
    print(f"Sex from {SAMPLE_SEX.name}: {len(hit)} samples ({hit['GSM'].nunique()} GSMs; GSM-level "
          f"{hit['Sex'].value_counts().to_dict()} -> {ok.loc[hit.index, 'Sex'].value_counts().to_dict()}); "
          f"{len(ss) - len(hit)} rows of GSMs not ok / not Target ignored: {unused}", flush=True)
    return ok


def load_targets():
    """Samples to summarize (status ok in the s2_1_1 summary) with their GSM's Sex / scsn."""
    summ = pd.read_csv(SUMMARY, sep="\t", dtype=str)
    if summ["sample"].duplicated().any():
        raise ValueError(f"duplicated samples in {SUMMARY}")
    meta = pd.read_csv(META, dtype=str)
    meta = meta[meta["DL_status"] == "Target"]
    conflict = meta.groupby("GSM")[["Sex", "scsn"]].nunique(dropna=False).gt(1).any(axis=1)
    if conflict.any():
        raise ValueError(f"conflicting metadata rows for GSMs: {list(conflict.index[conflict])}")
    meta = meta.drop_duplicates("GSM").set_index("GSM")
    ok = summ[summ["status"] == "ok"][["GSM", "sample"]]
    missing = sorted(set(ok["GSM"]) - set(meta.index))
    if missing:
        raise ValueError(f"samples whose GSM is not a Target in {META.name}: {missing[:10]} ...")
    ok = ok.join(meta[["Sex", "scsn"]], on="GSM")
    ok = apply_sample_sex(ok, summ)
    print(f"{len(ok)} ok samples ({ok['GSM'].nunique()} GSMs); {len(summ) - len(ok)} non-ok samples in "
          f"{SUMMARY.name} skipped", flush=True)
    return ok.set_index("sample")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--gsm", nargs="+", help="only these samples (output files get suffix _subset)")
    ap.add_argument("--p-male-only", action="store_true",
                    help="only recompute s2_2_1_p_male_scsn.csv from the existing summaries")
    args = ap.parse_args()
    if args.p_male_only:
        mnm = pd.read_csv(OUT / "s2_2_1_malat1_neat1_mt_summary.csv")
        curve = p_male_curve(pd.read_csv(OUT / "s2_2_1_sex_summary.csv"), mnm.set_index("GSM")["scsn"])
        write_csv(curve, OUT / "s2_2_1_p_male_scsn.csv")
        raise SystemExit(0)
    for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
        os.environ.setdefault(v, "1")

    targets = load_targets()
    if args.gsm:
        unknown = sorted(set(args.gsm) - set(targets.index))
        if unknown:
            raise SystemExit(f"not ok samples in {SUMMARY.name}: {unknown}")
        targets = targets.loc[args.gsm]
    sex_genes = load_sex_genes()
    print("sex reference genes: " + ", ".join(f"{c}={len(g)}" for c, g in sex_genes.items()), flush=True)

    sex, mnm, failed = {}, {}, []
    with ProcessPoolExecutor(args.workers) as ex, tqdm(total=len(targets), unit="sample") as bar:
        futs = [ex.submit(safe, s, sex_genes) for s in targets.index]
        for fut in as_completed(futs):
            sample, res, err = fut.result()
            if err:
                failed.append((sample, err))
            else:
                sex[sample], mnm[sample] = res
            bar.update()
            bar.set_postfix(done=len(sex), failed=len(failed))

    order = [s for s in targets.index if s in sex]  # summary order, independent of completion order
    suffix = "_subset" if args.gsm else ""
    OUT.mkdir(parents=True, exist_ok=True)
    if order:
        out = pd.concat([sex[s] for s in order], ignore_index=True)
        out["Sex"] = out["GSM"].map(targets["Sex"])
        write_csv(out, OUT / f"s2_2_1_sex_summary{suffix}.csv")
        out = pd.DataFrame([mnm[s] for s in order])
        out["scsn"] = out["GSM"].map(targets["scsn"])
        write_csv(out, OUT / f"s2_2_1_malat1_neat1_mt_summary{suffix}.csv")
        write_csv(p_male_curve(pd.concat([sex[s] for s in order]).assign(Sex=lambda d: d["GSM"].map(targets["Sex"])),
                               targets["scsn"]), OUT / f"s2_2_1_p_male_scsn{suffix}.csv")
    write_csv(pd.DataFrame(sorted(failed), columns=["GSM", "error"]), OUT / f"s2_2_1_failed{suffix}.csv")
    print(f"{len(order)} samples summarized; {len(failed)} failed")
