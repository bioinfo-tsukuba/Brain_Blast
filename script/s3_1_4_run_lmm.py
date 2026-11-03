"""s3_1_4: gene x age/AD LMM on the 480 selected genes (origin of analysis/lmm/lmm_coef.csv read by s3_1_4_figure_csv.py upset).

Model  expr ~ log10(age) * Tissue * Model + sn + (1 | GSM)  (REML, per gene x layer raw / R2), GSE-robust (CR1) SE as sensitivity.
Everything lives under script/ and data/processed/s3_kanade/analysis/lmm/ (no dependence on test/). Stages, run in this order:
  suffstats           s3_1_4_lmm_suffstats.py          cell-level per sample x gene n / mean / SSW (reads the 3 seed result.h5ad, ~5 GB; slow)
  fit                 s3_1_4_lmm_fit.py                -> lmm_coef.csv
  clusters            s3_1_4_lmm_clusters.py           cluster x effect-pattern tables (needs data/figure/s3_1_4_cluster_genes.csv)
  fig_gse_robust      s3_1_4_lmm_fig_gse_robust.py     -> gse_robust.png
  fig_upset           s3_1_4_lmm_fig_upset.py          -> upset_{raw,R2}.png  (R version: s3_1_4_lmm_fig_upset.R, needs s3_1_4_figure_csv.py upset)
  go                  s3_1_4_lmm_go.py                 -> go_sig_genes.csv
  check_statsmodels   s3_1_4_lmm_check_statsmodels.py  fit vs statsmodels MixedLM (2 genes)
  validate_correction s3_1_4_lmm_validate_correction.py -> gene_validation.csv, logo_R2sig.csv (stdout = report; slow)
Usage (tools/kanade-env):  python script/s3_1_4_run_lmm.py [stage ...]    default stages: fit clusters fig_gse_robust fig_upset go
"""
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
STAGES = ["suffstats", "fit", "clusters", "fig_gse_robust", "fig_upset", "go", "check_statsmodels", "validate_correction"]
DEFAULT = ["fit", "clusters", "fig_gse_robust", "fig_upset", "go"]

todo = sys.argv[1:] or DEFAULT
bad = [s for s in todo if s not in STAGES]
if bad:
    sys.exit(f"unknown stage {bad}; choose from {STAGES}")
for s in todo:
    print(f"=== {s} ===", flush=True)
    subprocess.run([sys.executable, str(HERE / f"s3_1_4_lmm_{s}.py")], check=True, cwd=HERE.parent)
