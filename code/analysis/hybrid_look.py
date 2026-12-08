# POST HOC look (report only, informs a possible P8 plan): a reference rule "chi2 when n / df >= k, else bootstrap".
# Level on the stored P4 plasmode and Canary rows (FQ bootstrap B = 199 vs chi2), and power/level on P7 Liu (B = 999 vs chi2).
import glob, os
import numpy as np
import pandas as pd

R0 = os.path.join(os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..")), "results")
BB = os.path.join(R0, "p4")  # chi2_p4.csv, written by p4_fqchi2.R
out = []
for f in glob.glob(f"{R0}/p4/rows/*.csv"):
    d = pd.read_csv(f, keep_default_na=False, na_values=["NA", ""]); d["file"] = d["file"] if "file" in d else os.path.basename(f); out.append(d)
P4 = pd.concat(out, ignore_index=True).drop_duplicates(["bench", "cell", "n", "kind", "rep"])
c = pd.read_csv(f"{BB}/chi2_p4.csv").drop_duplicates(["file", "rep"])
P4 = P4.merge(c, on=["file", "rep"], how="left")
P4 = P4[(P4.n_fail != -1) & P4.p_fq.notna()].copy()
P4["ratio"] = P4.n / P4.df
print("P4 df by bench:", P4.groupby("bench").df.describe()[["min", "50%", "max"]].to_string())
print("P4 n/df quantiles by bench:", P4.groupby("bench").ratio.quantile([.1, .5, .9]).unstack().round(1).to_string())
for k in [0, 5, 10, 15, 20, 30, 1e9]:
    for bench in ["plasmode", "canary"]:
        D = P4[P4.bench == bench].copy()
        D["nc"] = (D.set.astype(str) + "|" + D.n.astype(str)) if bench == "plasmode" else (D.cell + "|" + D.n.astype(str))
        D["unit"] = D.cell + "|" + D.n.astype(str)
        use = D.ratio >= k
        p = np.where(use, D.p_fqchi2.fillna(1.0), D.p_fq)
        D["I"] = (p <= .05).astype(float)
        N = D[D.kind == 0]; A = D[D.kind == 1]
        lev = N.groupby("nc").I.mean(); pw = A.groupby("unit").I.mean().mean()
        print(f"k = {k:>5}: {bench:9s} level {lev.mean():.4f} worst {lev.max():.3f} ({lev.idxmax()}) cells>.085 {int((lev > .085).sum())} "
              f"| power {pw:.4f} | share chi2 {use.mean():.2f}")

L = pd.concat([pd.read_csv(f) for f in glob.glob(f"{R0}/p7/rows/liu_*.csv")], ignore_index=True)
L["ratio"] = L.n / L.fqdf
print("\nP7 Liu fqdf values:", L.fqdf.value_counts().to_dict(), "| n/df min", L.ratio.min())
