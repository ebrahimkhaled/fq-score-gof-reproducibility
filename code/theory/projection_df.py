"""Effective degrees of freedom of the projection test (Methodology section, "FQ spends few degrees of freedom").

Reads results/theory/MAP_CELLS.csv (per-cell means over 100 design draws of the analytic local-power map written by
t1_liu_hosmer.R and aggregated by the first part of t1_analyze.R). The effective df of a quadratic form with whitened
kernel eigenvalues mu is (sum mu)^2 / sum mu^2 (t1_common.R). PROJ = raw covariates, PROJS = standardized covariates.

Usage (from the archive root): python code/theory/projection_df.py
"""
import os

import pandas as pd

ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
M = pd.read_csv(os.path.join(ROOT, "results", "theory", "MAP_CELLS.csv"))
M = M[M.bench.isin(["liu", "hosmer"])]
label = {"S1": "Liu S1: one continuous covariate", "S2": "Liu S2: three continuous covariates",
         "S3": "Liu S3: one continuous and one binary covariate", "S4": "Liu S4: two continuous covariates",
         "Q": "Hosmer quadratic: one covariate", "Ia": "Hosmer interaction a: one covariate",
         "L": "Hosmer link: one covariate", "Ib": "Hosmer interaction b: one continuous and one binary covariate"}
pd.set_option("display.width", 200)
T = M.groupby(["bench", "family", "n"])[["dfe_PROJ", "dfe_PROJS"]].mean().round(2)
print("Effective df of the projection test, mean over the cells of each design and n:\n")
print(T.to_string())
print("\nRange over cells and n:")
for fam, g in M.groupby("family"):
    print(f"  {label.get(fam, fam):65s} raw {g.dfe_PROJ.min():5.1f}-{g.dfe_PROJ.max():5.1f}   "
          f"standardized {g.dfe_PROJS.min():5.1f}-{g.dfe_PROJS.max():5.1f}")
