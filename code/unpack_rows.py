"""Unpack the stored per-data-set rows so that the analysis scripts can read them.

Each run folder results/<run>/ holds one or two files rows_<tag>.csv.gz: every row file the simulation wrote, stacked
in file-name order with one header. This script writes results/<run>/rows/<tag>.csv, which the analysis scripts
pick up with their usual patterns (rows/*.csv, rows/liu_*.csv, rows/K_*.csv, rows/paul_*.csv).

Usage (from the archive root):
    python code/unpack_rows.py            # every run
    python code/unpack_rows.py p8 p4      # some runs

Delete results/<run>/rows/ again before you re-run a simulation script: the simulation writes its own row files
there, and the analysis scripts read every CSV file in that folder.
"""
import glob
import gzip
import os
import shutil
import sys

ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
runs = sys.argv[1:] or sorted(os.path.basename(d) for d in glob.glob(os.path.join(ROOT, "results", "p*")) if os.path.isdir(d))
for run in runs:
    for gz in sorted(glob.glob(os.path.join(ROOT, "results", run, "rows_*.csv.gz"))):
        tag = os.path.basename(gz)[len("rows_"):-len(".csv.gz")]
        out_dir = os.path.join(ROOT, "results", run, "rows")
        os.makedirs(out_dir, exist_ok=True)
        out = os.path.join(out_dir, tag + ".csv")
        with gzip.open(gz, "rb") as src, open(out, "wb") as dst:
            shutil.copyfileobj(src, dst)
        print(f"{run}: {os.path.relpath(out, ROOT)}")
