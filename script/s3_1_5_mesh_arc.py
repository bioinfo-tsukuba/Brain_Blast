"""s3_1_5: literature (MeSH) annotation of the gene clusters along the gene PCA ring (s3_1_4 Supple 5).

Port of test/s3_mesh_arc/m1_fetch.py (fetch) and m2_arc.py + m6_describe.py (tables); logic unchanged.
Labels are descriptive (user 2026-10-19, after the window tests found no function term with q < 0.05); a per-cell
permutation p (same scheme as test/s3_mesh_arc/m5_arcfit.py) is added to segments / labels (user 2026-10-20).

stages (tools/kanade-env):
  python script/s3_1_5_mesh_arc.py fetch [mesh|bg|meshof|gene|all]   # PubMed E-utilities -> REF_PUBMED (cached)
  python script/s3_1_5_mesh_arc.py tables [--overwrite]              # -> data/figure/s3_1_5_*.csv + manifest

fetch (each step cached in REF_PUBMED; a rerun skips finished steps)
  mesh    REF_MESH/desc2026.gz (MeSH 2026 descriptors, from MESH_URL; downloaded by hand) -> mesh_desc.tsv
  bg      PMIDs of BG_QUERY (all microglia papers) by publication year (esearch caps at 10,000) -> bg_pmid.txt
  meshof  efetch MeSH headings of every bg PMID -> pmid_mesh.tsv.gz (pmid, ui, major); PMIDs without MeSH absent
  gene    esearch GENE_QUERY for each gene of s3_1_4_cluster_genes.csv -> gene_pmid.tsv, gene_count.tsv
  The cache under data/processed/s3_kanade/ref/{mesh,pubmed} is a copy of test/s3_mesh_arc/{mesh_dl,cache}
  (fetched 2026-10-19, log logs/s3_1_5_fetch.log), not re-fetched; see PROVENANCE.md.

tables (fixed before looking at results, 2026-10-19; segments 2026-10-20)
  literature  microglia*[tiab] AND "{gene}"[tiab], pdat <= 2026/10/01; only papers with MeSH
  covered     genes with >= MIN_PAPERS such papers
  terms       function = any tree in G03 / G04 / G12; context (A08 / A11) kept in the tables, not drawn;
              "Microglia" itself excluded; a term must occur in the papers of >= MIN_GENES covered genes
  arc         theta = atan2(PC2, PC1) of the s3_1_4 gene PCA; start = end of the largest empty angular gap;
              s = rank / n along theta (K3-2 -> K3-3 -> K3-1)
  segments    K = 9 cut of the s3_1_4 Ward tree (s3_1_4_cluster_tree.csv), nested in K3 (K3-2: 2, K3-3: 4,
              K3-1: 3; user 2026-10-20, replaces 10 equal arc parts); named K3 + letter (2a, 2b, 3a..3d, 1a..1c),
              ordered by K3 along the arc, then by median s
  gene score  f = k / n (fraction of the gene's microglia papers with the descriptor), weight w = min(n, N_CAP)
  f_seg       weighted mean f of the covered genes in the segment; f_rest = same over the other segments
  ratio_mg    f_seg / p0 (p0 = fraction of all microglia papers with the descriptor)
  lift        f_seg / f_rest
  support     covered genes of the segment with k > 0 (at least one of their microglia papers has the term)
  label       support >= MIN_SUP and ratio_mg >= MIN_MG; top PER_SEG by lift (p not used for the labels)
  p           (added 2026-10-20) stat = f_seg - f_rest, one-sided (enrichment); null = N_PERM permutations of the
              segment labels over the covered genes ((f, w) of a gene move together; the same permutations for all
              cells), p = (1 + #null >= obs) / (N_PERM + 1); p_adj = BH within track over all segment x term cells.
              Assumption (user 2026-10-20): each paper is about one gene only, so genes are independent units;
              papers that mention several covered genes are not corrected for (their share is logged / in manifest)

Inputs (read only): data/figure/s3_1_4_cluster_genes.csv, s3_1_4_cluster_tree.csv, REF_MESH, REF_PUBMED.
Output dir data/figure/ (env S3_FIGURE_DIR overrides); cache root data/processed/s3_kanade (env S3_KANADE_DIR).
Preview of the figure: test/s3_mesh_arc/m3_preview.py.
"""
import argparse
import calendar
import gzip
import hashlib
import json
import os
import sys
import time
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[1]
BASE = Path(os.environ.get("S3_KANADE_DIR", REPO / "data/processed/s3_kanade"))
FIGDIR = Path(os.environ.get("S3_FIGURE_DIR", REPO / "data/figure"))
REF_MESH, REF_PUBMED = BASE / "ref/mesh", BASE / "ref/pubmed"
GENES_CSV = REPO / "data/figure/s3_1_4_cluster_genes.csv"
TREE_CSV = REPO / "data/figure/s3_1_4_cluster_tree.csv"
PREFIX = "s3_1_5_"
MANIFEST = FIGDIR / f"{PREFIX}manifest.json"

# fetch
MESH_URL = "https://nlmpubs.nlm.nih.gov/projects/mesh/MESH_FILES/xmlmesh/desc2026.gz"
EU = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
MINDATE, MAXDATE = "1800/01/01", "2026/10/01"  # publication date window, fixed
BG_QUERY = "microglia*[tiab]"
GENE_QUERY = 'microglia*[tiab] AND "{gene}"[tiab]'
PAUSE = 0.4  # no API key -> max 3 requests / s

# tables
MIN_PAPERS, MIN_GENES = 3, 10
TRACKS = {"function": ("G03", "G04", "G12"), "context": ("A08", "A11")}
EXCLUDE = {"D017628"}  # Microglia
N_CAP, K_SEG, MIN_SUP, MIN_MG, PER_SEG = 20, 9, 3, 1.5, 3
N_PERM, SEED = 10000, 0  # as m5_arcfit.py
K3_ORDER = (2, 3, 1)  # arc order


def log(*a):
    print(time.strftime("%H:%M:%S"), *a, flush=True)


def rel(p):
    p = Path(p)
    return str(p.relative_to(REPO) if p.is_relative_to(REPO) else p)


def sha256(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


# ------------------------------------------------------------------------------------------------ fetch
def eutil(name, params, tries=5):
    params = {**params, "tool": "cellio_s3_mesh_test"}
    data = urllib.parse.urlencode(params).encode()
    for k in range(tries):
        try:
            time.sleep(PAUSE)
            with urllib.request.urlopen(EU + name, data=data, timeout=120) as r:
                return r.read()
        except Exception as e:  # noqa: BLE001 - retry any network error
            log(f"  retry {k + 1} {name}: {e}")
            time.sleep(3 * (k + 1))
    raise RuntimeError(f"{name} failed: {params.get('term', '')[:80]}")


def esearch(term, mindate=MINDATE, maxdate=MAXDATE):
    p = {"db": "pubmed", "term": term, "datetype": "pdat", "mindate": mindate, "maxdate": maxdate,
         "retmax": 10000, "retmode": "json"}
    r = json.loads(eutil("esearch.fcgi", p))["esearchresult"]
    n = int(r["count"])
    if n > 10000:
        raise RuntimeError(f"{n} hits > 10000: {term} {mindate}-{maxdate}")
    return n, r["idlist"], r.get("querytranslation", "")


def step_mesh():
    out = REF_PUBMED / "mesh_desc.tsv"
    if out.exists():
        return False
    src = REF_MESH / "desc2026.gz"
    if not src.exists():
        sys.exit(f"{src} missing: download {MESH_URL}")
    rows = []
    with gzip.open(src) as f:
        for _, el in ET.iterparse(f):
            if el.tag != "DescriptorRecord":
                continue
            rows.append({"ui": el.findtext("DescriptorUI"), "name": el.findtext("DescriptorName/String"),
                         "trees": "|".join(t.text for t in el.findall("TreeNumberList/TreeNumber"))})
            el.clear()
    pd.DataFrame(rows).to_csv(out, sep="\t", index=False)
    log(f"mesh: {len(rows)} descriptors")
    return True


def step_bg():
    out = REF_PUBMED / "bg_pmid.txt"
    if out.exists():
        return False
    ids, tot = set(), 0
    ranges = [("1800/01/01", "1990/12/31")] + [(f"{y}/01/01", f"{y}/12/31") for y in range(1991, 2026)] \
        + [("2026/01/01", MAXDATE)]
    for lo, hi in ranges:
        try:
            n, idl, _ = esearch(BG_QUERY, lo, hi)
        except RuntimeError:  # split the year by month
            n, idl = 0, []
            y = lo[:4]
            for m in range(1, 13):
                last = MAXDATE if (y == MAXDATE[:4] and m == int(MAXDATE[5:7])) \
                    else f"{y}/{m:02d}/{calendar.monthrange(int(y), m)[1]:02d}"
                nn, ii, _ = esearch(BG_QUERY, f"{y}/{m:02d}/01", last)
                n, idl = n + nn, idl + ii
                if last == MAXDATE:
                    break
        tot += n
        ids |= set(idl)
        log(f"bg {lo}-{hi}: {n}")
    out.write_text("\n".join(sorted(ids, key=int)) + "\n")
    log(f"bg: {len(ids)} unique PMIDs (sum of ranges {tot})")
    return True


def step_meshof():
    out = REF_PUBMED / "pmid_mesh.tsv.gz"
    if out.exists():
        return False
    ids = (REF_PUBMED / "bg_pmid.txt").read_text().split()
    part = REF_PUBMED / "pmid_mesh_parts"
    part.mkdir(exist_ok=True)
    B = 400
    for i in range(0, len(ids), B):
        f = part / f"{i:06d}.tsv"
        if f.exists():
            continue
        x = eutil("efetch.fcgi", {"db": "pubmed", "id": ",".join(ids[i:i + B]), "retmode": "xml"})
        rows = []
        for art in ET.fromstring(x).iter("PubmedArticle"):
            pmid = art.findtext("MedlineCitation/PMID")
            for d in art.findall("MedlineCitation/MeshHeadingList/MeshHeading/DescriptorName"):
                rows.append(f"{pmid}\t{d.get('UI')}\t{d.get('MajorTopicYN')}")
        f.write_text("pmid\tui\tmajor\n" + "\n".join(rows) + ("\n" if rows else ""))
        if (i // B) % 20 == 0:
            log(f"meshof {i + B}/{len(ids)}")
    M = pd.concat([pd.read_csv(f, sep="\t", dtype=str) for f in sorted(part.glob("*.tsv"))])
    M.to_csv(out, sep="\t", index=False)
    log(f"meshof: {M.pmid.nunique()} PMIDs with MeSH / {len(ids)}")
    return True


def step_gene():
    out = REF_PUBMED / "gene_pmid.tsv"
    genes = pd.read_csv(GENES_CSV, usecols=["gene"]).gene.tolist()
    done = pd.read_csv(out, sep="\t", dtype=str) if out.exists() else pd.DataFrame(columns=["gene", "pmid"])
    cnt = REF_PUBMED / "gene_count.tsv"
    C = pd.read_csv(cnt, sep="\t") if cnt.exists() else pd.DataFrame(columns=["gene", "n_hits", "query"])
    todo = [g for g in genes if g not in set(C.gene)]
    rows, crow = [], []
    for k, g in enumerate(todo):
        n, idl, qt = esearch(GENE_QUERY.format(gene=g))
        rows += [(g, p) for p in idl]
        crow.append((g, n, qt))
        if (k + 1) % 50 == 0 or k + 1 == len(todo):
            done = pd.concat([done, pd.DataFrame(rows, columns=["gene", "pmid"])])
            C = pd.concat([C, pd.DataFrame(crow, columns=["gene", "n_hits", "query"])])
            done.to_csv(out, sep="\t", index=False)
            C.to_csv(cnt, sep="\t", index=False)
            rows, crow = [], []
            log(f"gene {k + 1}/{len(todo)}")
    return bool(todo)


def stage_fetch(a):
    REF_PUBMED.mkdir(parents=True, exist_ok=True)
    ran = False
    for s, fn in [("mesh", step_mesh), ("bg", step_bg), ("meshof", step_meshof), ("gene", step_gene)]:
        if a.step in (s, "all"):
            r = fn()
            log(f"{s}: {'fetched' if r else 'cached'}")
            ran |= r
    q = REF_PUBMED / "query.json"
    if ran or not q.exists():
        q.write_text(json.dumps({"bg_query": BG_QUERY, "gene_query": GENE_QUERY, "pdat": [MINDATE, MAXDATE],
                                 "mesh": "desc2026.gz", "run": time.strftime("%Y-%m-%d %H:%M")}, indent=1))


# ------------------------------------------------------------------------------------------------ tables
def arc(G):
    th = np.degrees(np.arctan2(G.pc_2, G.pc_1)) % 360
    o = np.sort(th.values)
    gaps = np.diff(np.r_[o, o[0] + 360])
    i = int(np.argmax(gaps))
    start = o[(i + 1) % len(o)]
    G = G.assign(theta=th, theta_rel=(th - start) % 360)
    G = G.sort_values("theta_rel").reset_index(drop=True)
    G["s"] = (np.arange(len(G)) + 0.5) / len(G)
    med = G.groupby("cluster_k3").s.median()
    assert med[2] < med[3] < med[1], med  # K3-2 -> K3-3 -> K3-1
    return G, float(start), float(gaps[i])


def k9_segments(G):
    """seg (0..K_SEG-1 along the arc) and seg_name from the K_SEG cut of the Ward tree (leaf i = row i of GENES_CSV)."""
    from scipy.cluster.hierarchy import fcluster
    Z = pd.read_csv(TREE_CSV)[["child_1", "child_2", "height", "n_leaves"]].to_numpy(float)
    genes = pd.read_csv(GENES_CSV, usecols=["gene", "cluster_k3"])
    assert (fcluster(Z, 3, criterion="maxclust") == genes.cluster_k3.to_numpy()).all(), "tree != cluster_genes"
    # K8 (s3_1_3 cluster) from the tree: no longer a cluster_genes column (user 2026-10-23)
    genes["cluster"] = fcluster(Z, 8, criterion="maxclust")
    genes["k9"] = fcluster(Z, K_SEG, criterion="maxclust")
    assert (genes.groupby("k9").cluster_k3.nunique() == 1).all(), "K9 not nested in K3"
    G = G.merge(genes[["gene", "cluster", "k9"]], on="gene", how="left", validate="1:1")
    o = G.groupby("k9").agg(k3=("cluster_k3", "first"), s_med=("s", "median")).reset_index()
    o["k3_rank"] = o.k3.map({k: i for i, k in enumerate(K3_ORDER)})
    o = o.sort_values(["k3_rank", "s_med"]).reset_index(drop=True)
    o["seg"] = np.arange(len(o))
    o["seg_name"] = o.k3.astype(str) + o.groupby("k3").cumcount().map(lambda i: "abcdefgh"[i])
    return G.merge(o[["k9", "seg", "seg_name"]], on="k9", how="left")


def build():
    """Arc coordinate, K9 segments, gene x term paper counts K of the covered genes."""
    G = pd.read_csv(GENES_CSV, usecols=["gene", "cluster_k3", "corr_pc_1", "corr_pc_2"])
    G, start, gap = arc(G.rename(columns={"corr_pc_1": "pc_1", "corr_pc_2": "pc_2"}))  # corrected gene PCA
    D = pd.read_csv(REF_PUBMED / "mesh_desc.tsv", sep="\t").fillna({"trees": ""})
    M = pd.read_csv(REF_PUBMED / "pmid_mesh.tsv.gz", sep="\t", dtype=str)
    GP = pd.read_csv(REF_PUBMED / "gene_pmid.tsv", sep="\t", dtype=str)
    n_bg = M.pmid.nunique()
    GP = GP[GP.pmid.isin(set(M.pmid))]  # papers with MeSH only
    npap = GP.groupby("gene").pmid.nunique()
    G["n_papers"] = G.gene.map(npap).fillna(0).astype(int)
    G["covered"] = G.n_papers >= MIN_PAPERS
    cov = G[G.covered].gene.tolist()

    track = {}
    for _, r in D.iterrows():
        tr = r.trees.split("|") if r.trees else []
        for t, pre in TRACKS.items():
            if r.ui not in EXCLUDE and any(x.startswith(pre) for x in tr):
                track.setdefault(r.ui, t)  # function wins if both
    M = M[M.ui.isin(track)]
    p0 = M.groupby("ui").pmid.nunique() / n_bg
    K = GP[GP.gene.isin(cov)].merge(M[["pmid", "ui"]], on="pmid").groupby(["gene", "ui"]).pmid.nunique()
    K = K.unstack(fill_value=0)
    K = K.loc[:, (K > 0).sum() >= MIN_GENES]
    info = {"n_bg_papers_with_mesh": int(n_bg), "n_covered_genes": len(cov), "n_genes": len(G),
            "n_terms": pd.Series(track).reindex(K.columns).value_counts().to_dict(),
            "arc_start_deg": round(start, 2), "arc_gap_deg": round(gap, 2)}
    gpc = GP[GP.gene.isin(cov)].groupby("pmid").gene.nunique()  # covered genes per paper (independence check)
    info["n_papers_covered_genes"] = int(len(gpc))
    info["frac_papers_multi_gene"] = round(float((gpc > 1).mean()), 4)
    log(info)
    return k9_segments(G), D, K, track, p0, info


def write(df, name, desc, outputs, overwrite):
    p = FIGDIR / f"{PREFIX}{name}.csv"
    if p.exists() and not overwrite:
        sys.exit(f"{p} exists (use --overwrite)")
    df.to_csv(p, index=False, float_format="%.6g")
    outputs[p.name] = {"rows": len(df), "description": desc, "columns": list(df.columns)}
    log(f"{rel(p)}: {len(df)} rows")


def perm_p(F, w, seg):
    """One-sided permutation p of f_seg - f_rest per segment x term (genes = units, labels permuted)."""
    WF, W = F * w[:, None], w.sum()

    def stat(sg):
        H = (sg[:, None] == np.arange(K_SEG)).astype(float)  # genes x seg
        a, wc = H.T @ WF, (H.T @ w)[:, None]
        return a / wc - (WF.sum(0) - a) / (W - wc)

    obs = stat(seg)
    rng = np.random.default_rng(SEED)
    ge = np.zeros_like(obs)
    for _ in range(N_PERM):
        ge += stat(rng.permutation(seg)) >= obs - 1e-12
    return (ge + 1) / (N_PERM + 1)


def stage_tables(a):
    FIGDIR.mkdir(parents=True, exist_ok=True)
    G, D, K, track, p0, info = build()
    Gc = G.set_index("gene").loc[K.index]
    n = Gc.n_papers.values.astype(float)
    F = pd.DataFrame(K.values / n[:, None], index=K.index, columns=K.columns)
    w = pd.Series(np.minimum(n, N_CAP), index=K.index)
    name = D.set_index("ui").name
    seg_name = G.groupby("seg").seg_name.first()
    rows = []
    for sg in range(K_SEG):
        i = (Gc.seg == sg).values
        fi = (F[i].mul(w[i], axis=0)).sum() / w[i].sum()
        fr = (F[~i].mul(w[~i], axis=0)).sum() / w[~i].sum()
        sup = (K[i] > 0).sum()
        for u in K.columns:
            g = F.loc[i, u]
            g = g[g > 0].sort_values(ascending=False)
            rows.append({"seg": sg, "seg_name": seg_name[sg], "ui": u, "name": name[u], "track": track[u],
                         "p0": p0[u], "f_seg": fi[u], "f_rest": fr[u], "support": int(sup[u]),
                         "genes": ";".join(g.index[:6])})
    S = pd.DataFrame(rows)
    S["ratio_mg"] = S.f_seg / S.p0
    S["lift"] = S.f_seg / S.f_rest.replace(0, np.nan)
    S["eligible"] = (S.support >= MIN_SUP) & (S.ratio_mg >= MIN_MG)
    from statsmodels.stats.multitest import multipletests
    P = perm_p(F.values, w.values, Gc.seg.values)  # seg x term, columns = K.columns
    S["p"] = P[S.seg.values, K.columns.get_indexer(S.ui)]
    S["p_adj"] = np.nan
    for t in TRACKS:
        m = S.track == t
        S.loc[m, "p_adj"] = multipletests(S.loc[m, "p"], method="fdr_bh")[1]
    L = (S[S.eligible].sort_values(["track", "seg", "lift"], ascending=[True, True, False])
         .groupby(["track", "seg"]).head(PER_SEG))
    I = G.groupby("seg").agg(seg_name=("seg_name", "first"), k9=("k9", "first"),
                             k3=("cluster_k3", "first"), n_genes=("gene", "size"), n_covered=("covered", "sum"),
                             s_lo=("s", "min"), s_hi=("s", "max"), theta_mid=("theta", "median"),
                             pc1_med=("pc_1", "median"), pc2_med=("pc_2", "median"),
                             k8_clusters=("cluster", lambda x: "+".join(f"C{c}" for c in sorted(set(x))))).reset_index()

    outputs = {}
    write(G, "arc_genes", "Ring panel: one row per gene of s3_1_4_cluster_genes (807), sorted along the arc. "
          "theta = atan2(pc_2, pc_1) in degrees, theta_rel = from the arc start, s = rank along the arc in (0, 1); "
          f"k9 = K = {K_SEG} cut of the Ward tree (scipy fcluster label), seg / seg_name = arc-ordered K9 cluster "
          f"(K3 + letter); n_papers = microglia papers with MeSH mentioning the gene; covered = n_papers >= "
          f"{MIN_PAPERS} (drawn opaque, others faint).", outputs, a.overwrite)
    write(I, "seg_info", "One row per K9 cluster (seg = column order of the heatmap / arc order): genes, covered "
          "genes, arc range, median theta and median PC1 / PC2 (label anchor), K8 clusters it contains.",
          outputs, a.overwrite)
    write(S, "segments", "Heatmap: K9 cluster x MeSH term (function = G03/G04/G12, context = A08/A11). f_seg / "
          f"f_rest = weighted (w = min(n_papers, {N_CAP})) mean fraction of a covered gene's microglia papers with "
          "the term, in / outside the cluster; p0 = fraction of all microglia papers; ratio_mg = f_seg / p0 "
          "(heatmap colour, log2); lift = f_seg / f_rest; support = covered genes with the term (heatmap number); "
          f"eligible = support >= {MIN_SUP} and ratio_mg >= {MIN_MG}; genes = top 6 by fraction; p = one-sided "
          f"permutation p of f_seg - f_rest ({N_PERM} permutations of the cluster labels over the covered genes, "
          "genes as independent units = each paper assumed to be about one gene), p_adj = BH within track over "
          "all cluster x term cells.", outputs,
          a.overwrite)
    write(L, "labels", f"Labels: eligible terms, top {PER_SEG} by lift per track x cluster. Ring labels and "
          "heatmap rows = track function (rows ordered by seg, then lift; first occurrence of a term).",
          outputs, a.overwrite)
    ins = [GENES_CSV, TREE_CSV, REF_MESH / "desc2026.gz"] + [REF_PUBMED / f for f in [
        "mesh_desc.tsv", "bg_pmid.txt", "pmid_mesh.tsv.gz", "gene_pmid.tsv", "gene_count.tsv", "query.json"]]
    m = {"script": rel(__file__), "script_sha256": sha256(__file__), "finished_at": time.strftime("%Y-%m-%dT%H:%M:%S"),
         "argv": sys.argv, "query": json.loads((REF_PUBMED / "query.json").read_text()), "mesh_url": MESH_URL,
         "params": {"min_papers": MIN_PAPERS, "min_genes": MIN_GENES, "tracks": TRACKS, "exclude": sorted(EXCLUDE),
                    "n_cap": N_CAP, "k_seg": K_SEG, "min_sup": MIN_SUP, "min_mg": MIN_MG, "per_seg": PER_SEG,
                    "n_perm": N_PERM, "seed": SEED},
         "info": info, "inputs": {rel(p): sha256(p) for p in ins}, "outputs": outputs}
    MANIFEST.write_text(json.dumps(m, indent=1, default=str))
    log(rel(MANIFEST))
    with pd.option_context("display.width", 250, "display.max_colwidth", 45, "display.max_rows", 200):
        log("\n" + I[["seg_name", "k8_clusters", "n_genes", "n_covered"]].to_string(index=False))


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sp = p.add_subparsers(dest="stage", required=True)
    f = sp.add_parser("fetch")
    f.add_argument("step", nargs="?", default="all", choices=["mesh", "bg", "meshof", "gene", "all"])
    t = sp.add_parser("tables")
    t.add_argument("--overwrite", action="store_true")
    a = p.parse_args()
    {"fetch": stage_fetch, "tables": stage_tables}[a.stage](a)


if __name__ == "__main__":
    main()
