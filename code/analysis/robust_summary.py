# robust_summary.py -- post hoc (seen data; report only) robustness of RA-FQ-n on the P8 rows:
# (1) the ON-branch combination (min-p vs Cauchy vs Bonferroni vs Farrington alone), Kuss only (Liu is all OFF);
# (2) the n/df threshold k of the OFF branch, both parts; (3) the switch threshold r, both parts.
import glob, os
import numpy as np
import pandas as pd

HERE = os.path.join(os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..")), "results", "p8")


def load(pat, **kw):
    return pd.concat([pd.read_csv(f, **kw) for f in glob.glob(os.path.join(HERE, "rows", pat))], ignore_index=True)


def rej(x):
    return np.where(np.isnan(x), 0.0, (x <= 0.05).astype(float))


def unit_stats(df, keys, a, b=None):
    out = []
    for _, g in df.groupby(keys):
        x = rej(g[a].to_numpy(float)) - (rej(g[b].to_numpy(float)) if b else 0)
        out.append((x.mean(), x.var(ddof=1) / len(x) if b else 0))
    m = np.array([o[0] for o in out]); v = np.array([o[1] for o in out])
    return m.mean(), np.sqrt(v.sum()) / len(m)


def summary(D, keys, ukeys, col, ref, proj, small):
    nul, alt = D[D.kind == 0], D[D.kind != 0]
    lv = nul.groupby(keys)[col].apply(lambda s: (s <= .05).mean())
    pw = unit_stats(alt, ukeys, col)[0]
    d, se = unit_stats(alt, ukeys, col, ref)
    dp, sep = unit_stats(alt, ukeys, col, proj)
    ds, ses = unit_stats(alt[small(alt)], ukeys, col, proj)
    return (f"level {lv.mean():.4f} (worst {lv.max():.3f}) | power {pw:.4f} | minus RA-FQ-n {d:+.4f} ({se:.4f}) | "
            f"minus PROJ* {dp:+.4f} ({sep:.4f}) | smallest size {ds:+.4f} ({ses:.4f})")


L = load("liu_*.csv"); L = L[L.fail == 0].copy()
K = load("K_*.csv", dtype={"con": str}); K = K[K.fail == 0].copy()
RK = pd.read_csv(os.path.join(HERE, "posthoc", "robust_k.csv"), dtype={"con": str})
K = K.merge(RK[["cell", "n", "con", "kind", "rep", "p_cauchy", "p_bonf", "p_z999"]], on=["cell", "n", "con", "kind", "rep"], how="left")
assert K.p_cauchy.notna().all()


def rafq(D, pon, pchi, pboot, k=5.0, r0=0.5):
    on = D.r_share >= r0
    use_chi = (~on) & (D.fqdf > 0) & (D.n / D.fqdf.where(D.fqdf > 0) >= k) & D[pchi].notna()
    return np.where(on, D[pon], np.where(use_chi, D[pchi], D[pboot]))


L["ref"] = rafq(L, "p_RAFQ999", "p_FQ_chi2", "p_FQ999")
K["ref"] = rafq(K, "p_rafq999", "p_fqchi2", "p_fq999")
assert (L.ra_on == (L.r_share >= .5)).all() and (K.ra_on == (K.r_share >= .5)).all()
LK = dict(keys=["cell", "n"], ukeys=["cell", "n", "ci"], ref="ref", proj="p_PROJs", small=lambda a: a.n == 50)
KK = dict(keys=["cell", "n", "con"], ukeys=["cell", "n", "con"], ref="ref", proj="p_proj", small=lambda a: a.n == 100)

print("r_share by part: Liu max", round(L.r_share.max(), 3), "| Kuss by m:",
      K.groupby("con").r_share.agg(["min", "max"]).round(3).to_dict("index"))
print("\n(1) ON-branch combination, Kuss (OFF branch unchanged):")
for nm, col in [("min-p (RA-FQ-n)", "p_rafq999"), ("Cauchy", "p_cauchy"), ("Bonferroni", "p_bonf"), ("Farrington Z alone", "p_z999"), ("FQ alone", "p_fq999")]:
    K["v"] = rafq(K, col, "p_fqchi2", "p_fq999")
    print(f"  {nm:20s}", summary(K, col="v", **KK))
print("\n(2) n/df threshold k of the OFF branch:")
for k in [0, 5, 8, 10, 15, 20, 1e9]:
    L["v"] = rafq(L, "p_RAFQ999", "p_FQ_chi2", "p_FQ999", k=k)
    K["v"] = rafq(K, "p_rafq999", "p_fqchi2", "p_fq999", k=k)
    sh = ((L.n / L.fqdf) >= k).mean()
    print(f"  k = {k:g}: Liu chi2 share {sh:.2f} |", summary(L, col="v", **LK))
    print(f"  {'':8s} Kuss       |", summary(K, col="v", **KK))
print("\n(3) switch threshold r0:")
for r0 in [0.1, 0.25, 0.5, 0.75, 0.9]:
    L["v"] = rafq(L, "p_RAFQ999", "p_FQ_chi2", "p_FQ999", r0=r0)
    K["v"] = rafq(K, "p_rafq999", "p_fqchi2", "p_fq999", r0=r0)
    print(f"  r0 = {r0}: Liu power {unit_stats(L[L.kind != 0], LK['ukeys'], 'v')[0]:.4f} | Kuss power {unit_stats(K[K.kind != 0], KK['ukeys'], 'v')[0]:.4f}")
