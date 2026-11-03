"""s3_1_4: origin of data/processed/s3_kanade/analysis/lmm/lmm_coef.csv (read by s3_1_4_figure_csv.py upset).

The LMM  expr ~ log10(age) * Tissue * Model + (1 | GSM)  (REML, per gene x layer raw / R2) is fitted by
test/gene_age_lmm/s2_fit.py from the sufficient statistics of test/gene_age_lmm/s1_suffstats.py; it writes
test/gene_age_lmm/lmm_coef.csv. This script runs s2_fit.py and copies the result to data/processed. Without --run
it only copies the existing file. Usage (tools/kanade-env):
  python script/s3_1_4_run_lmm.py [--run] [--overwrite]
"""
import argparse
import shutil
import subprocess
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
SRC = REPO / "test/gene_age_lmm/lmm_coef.csv"
DST = REPO / "data/processed/s3_kanade/analysis/lmm/lmm_coef.csv"

p = argparse.ArgumentParser()
p.add_argument("--run", action="store_true", help="re-run test/gene_age_lmm/s2_fit.py first")
p.add_argument("--overwrite", action="store_true")
a = p.parse_args()
if a.run:
    subprocess.run([sys.executable, str(REPO / "test/gene_age_lmm/s2_fit.py")], check=True)
if DST.exists() and not a.overwrite:
    sys.exit(f"{DST} exists; use --overwrite")
DST.parent.mkdir(parents=True, exist_ok=True)
shutil.copy2(SRC, DST)
print(f"{SRC} -> {DST}")
