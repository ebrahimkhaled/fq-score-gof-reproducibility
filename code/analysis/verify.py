# Independent recomputation of the P8 key numbers (does not use p8_analyze.py code).
# RA-FQ-n is rebuilt row by row with a plain loop, not with the vectorised rafqn() of p8_analyze.py.
import glob, math, os
import numpy as np
import pandas as pd

ROWS = os.path.join(os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..")), "results", "p8", "rows")


def load(pat, **kw):
    return pd.concat([pd.read_csv(f, **kw) for f in glob.glob(os.path.join(ROWS, pat))], ignore_index=True)


def rafqn_loop(D, p999, pchi, pboot):
    out, branch = [], []
    for on, n, df, a, c, b in zip(D.ra_on, D.n, D.fqdf, D[p999], D[pchi], D[pboot]):
        if on == 1:
            out.append(a); branch.append("ON")
        elif df > 0 and n / df >= 5 and not (isinstance(c, float) and math.isnan(c)):
            out.append(c); branch.append("chi2")
        else:
            out.append(b); branch.append("boot")
    print("  branches:", pd.Series(branch).value_counts().to_dict())
    return np.array(out, dtype=float)


def rej(x):
    return np.where(np.isnan(x), 0.0, (x <= 0.05).astype(float))


def unit_stats(df, keys, a, b=None):
    out = []
    for _, g in df.groupby(keys):
        x = rej(g[a].to_numpy(float)) - (rej(g[b].to_numpy(float)) if b else 0)
        out.append((x.mean(), x.var(ddof=1) / len(x) if b else 0, len(x)))
    m = np.array([o[0] for o in out]); v = np.array([o[1] for o in out])
    return m.mean(), np.sqrt(v.sum()) / len(m), len(m)


def level(Dn, keys, col):
    lv = Dn.groupby(keys)[col].apply(lambda s: (s <= .05).mean())
    return lv.mean(), lv.max(), len(lv)


print("PART L")
L = load("liu_*.csv")
print("  rows", len(L), "fail", int((L.fail != 0).sum()), "seed range", L.seed.min() if "seed" in L else "-", L.seed.max() if "seed" in L else "-")
L = L[L.fail == 0].copy()
L["p_RAFQN"] = rafqn_loop(L, "p_RAFQ999", "p_FQ_chi2", "p_FQ999")
Ln, La = L[L.kind == 0], L[L.kind != 0]
print("  nulls", len(Ln), "alts", len(La))
m, w, k = level(Ln, ["cell", "n"], "p_RAFQN")
print(f"  level RA-FQ-n pooled {m:.4f} worst {w:.4f} cells {k}")
print("  pooled power RA-FQ-n", round(unit_stats(La, ["cell", "n", "ci"], "p_RAFQN")[0], 4))
for b in ["p_PROJs", "p_PROJ"]:
    m, se, k = unit_stats(La, ["cell", "n", "ci"], "p_RAFQN", b)
    print(f"  RA-FQ-n - {b}: {m:+.4f} ({se:.4f}) units {k}")
m, se, k = unit_stats(La[La.n == 50], ["cell", "n", "ci"], "p_RAFQN", "p_PROJs")
print(f"  n=50 RA-FQ-n - PROJ-s: {m:+.4f} ({se:.4f}) units {k}")
for b in ["p_RAFQ999", "p_FQ999", "p_FQ", "p_LC"]:
    m, se, k = unit_stats(La, ["cell", "n", "ci"], b, "p_RAFQN")
    print(f"  {b} - RA-FQ-n: {m:+.4f} ({se:.4f})")

print("\nPART K")
K = load("K_*.csv", dtype={"con": str})
print("  rows", len(K), "fail", int((K.fail != 0).sum()))
K = K[K.fail == 0].copy()
K["p_rafqn"] = rafqn_loop(K, "p_rafq999", "p_fqchi2", "p_fq999")
Kn, Ka = K[K.kind == 0], K[K.kind != 0]
print("  nulls", len(Kn), "alts", len(Ka))
m, w, k = level(Kn, ["cell", "n", "con"], "p_rafqn")
print(f"  level RA-FQ-n pooled {m:.4f} worst {w:.4f} cells {k}")
print("  pooled power RA-FQ-n", round(unit_stats(Ka, ["cell", "n", "con"], "p_rafqn")[0], 4))
m, se, k = unit_stats(Ka, ["cell", "n", "con"], "p_rafqn", "p_proj")
print(f"  RA-FQ-n - PROJ: {m:+.4f} ({se:.4f}) units {k}")
m, se, k = unit_stats(Ka[Ka.n == 100], ["cell", "n", "con"], "p_rafqn", "p_proj")
print(f"  M=100 RA-FQ-n - PROJ: {m:+.4f} ({se:.4f}) units {k}")
for b in ["p_rafq999", "p_rafq", "p_rag", "p_xf", "p_mcc", "p_fqchi2"]:
    m, se, k = unit_stats(Ka, ["cell", "n", "con"], b, "p_rafqn")
    print(f"  {b} - RA-FQ-n: {m:+.4f} ({se:.4f})")
print("  switch ON share by m:", K.groupby("con").ra_on.mean().round(3).to_dict())
print("  m=1 rows: n/df min", round((K[K.con == "1"].n / K[K.con == "1"].fqdf).min(), 2) if "1" in set(K.con) else "-")
