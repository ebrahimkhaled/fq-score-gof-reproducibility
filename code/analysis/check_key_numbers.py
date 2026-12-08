"""Recompute three headline numbers of the paper straight from the archived files.

  1. Confirmatory study, Liu design: FQ-R minus the standardized projection test, pooled power (paired SE).
  2. Confirmatory study, Kuss design: FQ-R minus the projection test, pooled power (paired SE).
  3. Burn study: FQ p-value of the main-effects model.

FQ-R is rebuilt row by row from the stored p-values: replicated branch (ra_on = 1) -> bootstrap minimum p-value
(p_RAFQ999 / p_rafq999); otherwise the chi-square p-value when n / df >= 5, else the 999-refit bootstrap p-value.
Pooled power = equal-weight mean over power units (scenario x n x strength on Liu; cell x M x m on Kuss).
Paired SE = sqrt(sum over units of var(d) / N_unit) / number of units. Reads the .csv.gz files directly.

Usage (from the archive root): python code/analysis/check_key_numbers.py
"""
import os

import numpy as np
import pandas as pd

ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
P8 = os.path.join(ROOT, "results", "p8")


def fqr(D, p_on, p_chi, p_boot):
    out = []
    for on, n, df, a, c, b in zip(D.ra_on, D.n, D.fqdf, D[p_on], D[p_chi], D[p_boot]):
        if on == 1:
            out.append(a)
        elif df > 0 and n / df >= 5 and not np.isnan(c):
            out.append(c)
        else:
            out.append(b)
    return np.array(out, dtype=float)


def rej(x):
    x = np.asarray(x, dtype=float)
    return np.where(np.isnan(x), 0.0, (x <= 0.05).astype(float))


def paired(D, units, a, b):
    m, v = [], []
    for _, g in D.groupby(units):
        d = rej(g[a]) - rej(g[b])
        m.append(d.mean()); v.append(d.var(ddof=1) / len(d))
    return np.mean(m), np.sqrt(np.sum(v)) / len(m), len(m)


L = pd.read_csv(os.path.join(P8, "rows_liu_all.csv.gz"), keep_default_na=False, na_values=["NA", ""])
L = L[L.fail == 0].copy()
L["p_FQR"] = fqr(L, "p_RAFQ999", "p_FQ_chi2", "p_FQ999")
La = L[L.kind != 0]
d, se, k = paired(La, ["cell", "n", "ci"], "p_FQR", "p_PROJs")
print(f"1. Liu, FQ-R minus standardized projection: {d:+.4f} (SE {se:.4f}) over {k} units, {len(La)} power data sets")
d50, se50, k50 = paired(La[La.n == 50], ["cell", "n", "ci"], "p_FQR", "p_PROJs")
print(f"   at n = 50: {d50:+.4f} (SE {se50:.4f}) over {k50} units")

K = pd.read_csv(os.path.join(P8, "rows_K_all.csv.gz"), keep_default_na=False, na_values=["NA", ""], dtype={"con": str})
K = K[K.fail == 0].copy()
K["p_FQR"] = fqr(K, "p_rafq999", "p_fqchi2", "p_fq999")
Ka = K[K.kind != 0]
d, se, k = paired(Ka, ["cell", "n", "con"], "p_FQR", "p_proj")
print(f"2. Kuss, FQ-R minus projection: {d:+.4f} (SE {se:.4f}) over {k} units, {len(Ka)} power data sets")
d100, se100, k100 = paired(Ka[Ka.n == 100], ["cell", "n", "con"], "p_FQR", "p_proj")
print(f"   at M = 100: {d100:+.4f} (SE {se100:.4f}) over {k100} units")

RD = pd.read_csv(os.path.join(ROOT, "results", "real_data", "real_data_results.csv"))
b = RD[RD.set == "burn1000"].iloc[0]
print(f"3. Burn study, FQ p-value: {b.p_FQ:.2e} (R = {b.fq_R:.2f} on {int(b.fq_df)} df, chi-square reference, n/df = {b.n_over_df:.1f})")
