"""Distribution of total UMI count per cell (barcode) for GSMs with DL_status == "Target" (for plots elsewhere).

Only features that resolve to a mouse gene symbol are counted (CLAUDE.md rules):
  - features whose type (3rd column) is not "Gene Expression" (ATAC "Peaks", "Antibody Capture") are dropped
  - the symbol column (2nd, else 1st) is used when it holds a real symbol
  - when only an Ensembl ID is given (symbol missing / NULL / itself an Ensembl ID), it is converted with
    Ensembl BioMart (mmusculus_gene_ensembl, version suffix stripped); unmapped IDs are dropped
  - spike-ins (ERCC-*, *Spikein*, phiX) and features without any usable name (e.g. "896 NULL") are dropped
Summing duplicate symbols does not change a cell's total, so totals are summed over the kept features.

data/biomart/mmusculus_ensembl2symbol.csv      - BioMart cache, columns: ensembl_gene_id, symbol
data/figure/s1_7_1_total_counts_per_cell.csv   - histogram per GSM: number of barcodes having each total count
                                                  columns: GSM, total_counts, n_cells
data/figure/s1_7_1_feature_summary.csv         - feature bookkeeping per GSM
                                                  columns: GSM, n_barcodes, n_features, <feature type counts>,
                                                  n_symbol_given, n_biomart, n_dropped_unmapped,
                                                  n_dropped_spikein, n_dropped_noname, n_kept, n_unique_symbols
data/figure/s1_7_1_total_counts_failed.csv     - GSMs that could not be read, columns: GSM, error

Some GSMs are unfiltered (raw) matrices containing every whitelist barcode, so total_counts == 0 rows are kept.
"""

import gzip
import re
import urllib.parse
import urllib.request
from concurrent.futures import ProcessPoolExecutor
from io import StringIO
from pathlib import Path

import numpy as np
import pandas as pd
import scipy.io

REPO = Path(__file__).resolve().parents[1]
BFM = REPO / "data/original/bfm"
META = REPO / "data/original/6_metadata_261003.csv"
BIOMART_CACHE = REPO / "data/biomart/mmusculus_ensembl2symbol.csv"
OUT = REPO / "data/figure"
N_WORKERS = 32
BIOMART_URL = "https://useast.ensembl.org/biomart/martservice"
BIOMART_QUERY = ('<?xml version="1.0" encoding="UTF-8"?><!DOCTYPE Query>'
                 '<Query virtualSchemaName="default" formatter="TSV" header="0" uniqueRows="1">'
                 '<Dataset name="mmusculus_gene_ensembl" interface="default">'
                 '<Attribute name="ensembl_gene_id"/><Attribute name="external_gene_name"/></Dataset></Query>')
ENS = re.compile(r"^ENS[A-Z]*G\d+(\.\d+)?$")
SPIKEIN = re.compile(r"^ERCC-|spikein|phix", re.IGNORECASE)
NONAME = {"", "NULL", "NA", "nan", "None"}


def load_biomart():
    if not BIOMART_CACHE.exists():
        BIOMART_CACHE.parent.mkdir(parents=True, exist_ok=True)
        url = BIOMART_URL + "?" + urllib.parse.urlencode({"query": BIOMART_QUERY})
        text = urllib.request.urlopen(url, timeout=600).read().decode()
        if "[success]" in text or not text.startswith("ENSMUSG"):
            raise RuntimeError(f"unexpected BioMart response: {text[:200]}")
        df = pd.read_csv(StringIO(text), sep="\t", header=None, names=["ensembl_gene_id", "symbol"], dtype=str)
        df.dropna().to_csv(BIOMART_CACHE, index=False)
    df = pd.read_csv(BIOMART_CACHE, dtype=str)
    return dict(zip(df["ensembl_gene_id"], df["symbol"]))


def resolve_features(feat, ens2sym):
    """Per feature: symbol (str) or None if dropped (object array); plus bookkeeping counts."""
    ftype = feat[2] if feat.shape[1] > 2 else pd.Series("Gene Expression", index=feat.index)
    name = feat[1] if feat.shape[1] > 1 else feat[0]
    stats = {f"n_type_{t}": n for t, n in ftype.value_counts().items()}
    stats.update(n_symbol_given=0, n_biomart=0, n_dropped_unmapped=0, n_dropped_spikein=0, n_dropped_noname=0)
    symbols = []
    for fid, nm, t in zip(feat[0], name, ftype):
        if t != "Gene Expression":
            symbols.append(None)
        elif nm not in NONAME and not ENS.match(nm):
            if SPIKEIN.search(nm):
                stats["n_dropped_spikein"] += 1
                symbols.append(None)
            else:
                stats["n_symbol_given"] += 1
                symbols.append(nm)
        elif ENS.match(nm) or ENS.match(fid):
            sym = ens2sym.get((nm if ENS.match(nm) else fid).split(".")[0])
            stats["n_biomart" if sym else "n_dropped_unmapped"] += 1
            symbols.append(sym)
        elif SPIKEIN.search(fid):
            stats["n_dropped_spikein"] += 1
            symbols.append(None)
        else:
            stats["n_dropped_noname"] += 1
            symbols.append(None)
    kept = [s for s in symbols if s]
    stats.update(n_kept=len(kept), n_unique_symbols=len(set(kept)))
    return np.array(symbols, dtype=object), stats


def count_hist(gsm, ens2sym):
    d = BFM / gsm
    with gzip.open(d / "barcodes.tsv.gz", "rt") as f:
        n_bc = sum(1 for _ in f)
    feat = pd.read_csv(d / "features.tsv.gz", sep="\t", header=None, dtype=str, keep_default_na=False,
                       quoting=3)
    symbols, stats = resolve_features(feat, ens2sym)
    keep = symbols != None  # noqa: E711
    mat = scipy.io.mmread(d / "matrix.mtx.gz").tocoo()
    if mat.shape == (n_bc, len(feat)) and mat.shape != (len(feat), n_bc):
        mat = mat.T  # cells x genes -> genes x cells
    if mat.shape != (len(feat), n_bc):
        raise ValueError(f"shape {mat.shape} != features {len(feat)} x barcodes {n_bc}")
    sel = keep[mat.row]
    totals = np.bincount(mat.col[sel], weights=mat.data[sel], minlength=n_bc).round().astype(np.int64)
    values, n_cells = np.unique(totals, return_counts=True)
    hist = pd.DataFrame({"GSM": gsm, "total_counts": values, "n_cells": n_cells})
    return hist, {"GSM": gsm, "n_barcodes": n_bc, "n_features": len(feat), **stats}


def safe(args):
    gsm, ens2sym = args
    try:
        return gsm, *count_hist(gsm, ens2sym), None
    except Exception as e:
        return gsm, None, None, f"{type(e).__name__}: {e}"


if __name__ == "__main__":
    OUT.mkdir(parents=True, exist_ok=True)
    ens2sym = load_biomart()
    print(f"BioMart: {len(ens2sym)} Ensembl IDs with a symbol", flush=True)
    meta = pd.read_csv(META)
    gsms = meta.loc[meta["DL_status"] == "Target", "GSM"].tolist()
    out_path = OUT / "s1_7_1_total_counts_per_cell.csv"
    failed, summary, n_rows = [], [], 0
    with ProcessPoolExecutor(N_WORKERS) as ex, open(out_path, "w") as f:
        for i, (gsm, hist, stats, err) in enumerate(ex.map(safe, ((g, ens2sym) for g in gsms)), 1):
            if err:
                failed.append((gsm, err))
            else:
                hist.to_csv(f, index=False, header=(f.tell() == 0))
                summary.append(stats)
                n_rows += len(hist)
            print(f"[{i}/{len(gsms)}] {gsm} {'FAILED ' + err if err else stats['n_barcodes']}", flush=True)
    cols = ["GSM", "n_barcodes", "n_features"]
    summary = pd.DataFrame(summary)
    summary = summary[cols + sorted(c for c in summary if c.startswith("n_type_"))
                      + [c for c in summary if c not in cols and not c.startswith("n_type_")]]
    summary.fillna(0).to_csv(OUT / "s1_7_1_feature_summary.csv", index=False)
    pd.DataFrame(failed, columns=["GSM", "error"]).to_csv(OUT / "s1_7_1_total_counts_failed.csv", index=False)
    print(f"{n_rows} rows from {len(gsms) - len(failed)} GSMs; {len(failed)} failed")
