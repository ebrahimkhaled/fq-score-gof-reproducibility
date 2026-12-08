"""p4_analyze.py -- P4 held-out benchmarks (Canary, plasmode) by the rule of 36_P4_PLAN.md sections 3-4.

Primary contender C = FQ (launch addendum). Units: Canary (power cell, n); plasmode (set, n, family). Pooled raw power =
equal-weight mean over units; paired SE = sqrt(sum_c w_c^2 var_c / N_c), var_c the variance of the paired
rejection-indicator difference in unit c. Level: pooled null rejection in [.035, .065] and no null cell above .085
(Canary) or .095 (plasmode, reduced option). An NA p-value of a published test counts as non-rejection; a data set that
could not be built is excluded for every arm and counted. Writes results/p4/P4_*.csv. Run: python p4_analyze.py
"""
import glob
import os
import numpy as np
import pandas as pd

HERE = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))  # archive root
P4 = os.path.join(HERE, "results", "p4")
A = 0.05
pd.set_option("display.width", 260); pd.set_option("display.max_columns", 40); pd.set_option("display.max_rows", 400)

R = pd.concat([pd.read_csv(f, keep_default_na=False, na_values=["NA", ""]) for f in glob.glob(os.path.join(P4, "rows", "*.csv"))],
              ignore_index=True)
dup = R.duplicated(["bench", "cell", "n", "kind", "rep"])
print("rows", len(R), "| duplicate rows dropped:", int(dup.sum()))
R = R[~dup].copy()
## excluded (36 Amendment D): n_fail = -1 = the generator could not produce the data set; NA p_fq = not built / not run
R["excl"] = np.where(R.n_fail == -1, "not generated (n_fail = -1)", np.where(R.p_fq.isna(), "family not applicable (spec skip)", ""))
EX = R[R.excl != ""].groupby(["bench", "cell", "n", "excl"]).size().rename("count").reset_index()
EX.to_csv(os.path.join(P4, "P4_EXCLUDED_BY_CELL.csv"), index=False)
print("excluded rows:", EX.groupby("excl")["count"].sum().to_dict()); print(EX.to_string(index=False))
R = R[R.excl == ""].copy()
ARMS = {"FQ": "p_fq", "ST": "p_st", "FQS": "p_fqs", "HB": "p_hb", "PROJ": "p_proj", "PROJ-s": "p_projs", "MK-h": "p_mkh",
        "MK-eq": "p_mkeq", "GP-bank": "p_gpbank", "MK-QP": "p_mkqp", "NET": "p_net", "MINP-NF": "p_minpnf",
        "HL": "p_hl", "Stukel": "p_stukel", "le Cessie": "p_lc", "Copas": "p_copas"}
PUB = {"HL", "Stukel", "le Cessie", "Copas"}
for k, c in ARMS.items():
    v = (R[c] <= A).astype(float)
    R["I_" + k] = v.where(R[c].notna(), 0.0 if k in PUB else np.nan)
names = list(ARMS)
R["unit"] = np.where(R.bench == "canary", R.cell + "|" + R.n.astype(str), R.cell + "|" + R.n.astype(str))
R["nullcell"] = np.where(R.bench == "canary", R.cell + "|" + R.n.astype(str), R.set.astype(str) + "|" + R.n.astype(str))
R["p_cols"] = np.nan


def pooled(alt, arm):
    g = alt.groupby("unit")["I_" + arm]
    return g.mean().mean()


def paired(alt, a, b):
    d = (alt["I_" + a] - alt["I_" + b])
    g = d.groupby(alt.unit)
    m = g.mean(); v = g.var(ddof=1).fillna(0); N = g.size(); w = 1.0 / len(m)
    return m.mean(), float(np.sqrt((w ** 2 * v / N).sum()))


def matched(nul, alt):
    nul = nul[~np.isnan(nul)]; alt = alt[~np.isnan(alt)]
    if len(nul) < 100 or not len(alt): return np.nan
    c = np.quantile(nul, A, method="lower"); below = np.mean(nul < c); at = np.mean(nul == c)
    gm = 0 if at == 0 else min(max((A - below) / at, 0), 1); return np.mean(alt < c) + gm * np.mean(alt == c)


verdict = {}
for bench in ["canary", "plasmode"]:
    B_ = R[R.bench == bench]; NUL = B_[B_.kind == 0]; ALT = B_[B_.kind == 1].copy()
    cellmax = .085 if bench == "canary" else .095
    print(f"\n######## {bench.upper()} ########  units {ALT.unit.nunique()}, alternatives {len(ALT)}, nulls {len(NUL)}")
    LEV = NUL.groupby("nullcell")[[f"I_{k}" for k in names]].mean(); LEV.columns = names
    pl = NUL[[f"I_{k}" for k in names]].mean(); pl.index = names
    holds = {k: bool(.035 <= pl[k] <= .065 and LEV[k].max() <= cellmax) for k in names}
    LV = pd.DataFrame({"pooled": pl, "max_cell": LEV.max(), "worst_cell": LEV.idxmax(), "holds": pd.Series(holds)})
    LV.to_csv(os.path.join(P4, f"P4_{bench}_LEVEL.csv")); print("level:"); print(LV.round(3).to_string())
    pw = pd.Series({k: pooled(ALT, k) for k in names})
    byn = pd.DataFrame({k: ALT.groupby("n").apply(lambda g: g.groupby("unit")["I_" + k].mean().mean()) for k in names}).T
    byf = pd.DataFrame({k: ALT.groupby("family").apply(lambda g: g.groupby("unit")["I_" + k].mean().mean()) for k in names}).T
    T = pd.concat([pw.rename("pooled"), byn, byf], axis=1)
    if bench == "canary":
        noc6 = ALT[~ALT.cell.str.startswith("C6_")]
        T["pooled without C6"] = [pooled(noc6, k) for k in names]
    else:
        for lab, sub in [("clinical", ALT[ALT.stratum == "clinical"]), ("ML", ALT[ALT.stratum == "ML"]),
                         ("dep rank 1-3", ALT[ALT.dep_rank <= 3]), ("dep rank > 3", ALT[ALT.dep_rank > 3])]:
            T[lab] = [pooled(sub, k) if len(sub) else np.nan for k in names]
        big = ALT.set.isin(["nhanes", "credit_approval_germany"]) & (ALT.n == 500)
        T["p <= 10 (drop nhanes, credit at n = 500)"] = [pooled(ALT[~big], k) for k in names]
    T.to_csv(os.path.join(P4, f"P4_{bench}_POWER.csv")); print("\nraw power (pooled over units, equal weight):"); print(T.round(3).to_string())
    projstar = "PROJ" if pw["PROJ"] >= pw["PROJ-s"] else "PROJ-s"
    print(f"PROJ* = {projstar} (PROJ {pw['PROJ']:.4f}, PROJ-s {pw['PROJ-s']:.4f})")
    rows = []
    for a in names:
        if a == projstar: continue
        for unit, g in [("pooled", ALT)] + [(f"n={n}", h) for n, h in ALT.groupby("n")] + [(f, h) for f, h in ALT.groupby("family")]:
            m, se = paired(g, a, projstar); rows.append(dict(arm=a, unit=unit, diff=m, se=se))
    PR = pd.DataFrame(rows); PR.to_csv(os.path.join(P4, f"P4_{bench}_PAIRED.csv"), index=False)
    sh = PR[PR.arm.isin(["FQ", "HB", "MK-h", "MK-QP", "GP-bank", "NET", "MINP-NF", "le Cessie", "Stukel", "PROJ" if projstar == "PROJ-s" else "PROJ-s"])]
    print(f"\narm minus {projstar} (paired SE):")
    print(sh.assign(t=sh["diff"].map("{:+.3f}".format) + " (" + sh.se.map("{:.3f}".format) + ")").pivot(index="unit", columns="arm", values="t").to_string())
    # size-adjusted
    key = "n" if bench == "canary" else "nullcell"
    ALT["nullcell_alt"] = ALT.set.astype(str) + "|" + ALT.n.astype(str) if bench == "plasmode" else ALT.n.astype(str)
    NUL2 = NUL.copy(); NUL2["nullcell_alt"] = NUL2.nullcell if bench == "plasmode" else NUL2.n.astype(str)
    MT = {}
    for k in names:
        vals = []
        for (u, nc), g in ALT.groupby(["unit", "nullcell_alt"]):
            vals.append(matched(NUL2[NUL2.nullcell_alt == nc][ARMS[k]].to_numpy(float), g[ARMS[k]].to_numpy(float)))
        MT[k] = np.nanmean(vals)
    MT = pd.Series(MT); MT.to_csv(os.path.join(P4, f"P4_{bench}_MATCHED.csv"))
    print("\nsize-adjusted pooled power:"); print(MT.round(3).to_string())
    # rule for FQ
    m, se = paired(ALT, "FQ", projstar); m50, se50 = paired(ALT[ALT.n == 50], "FQ", projstar)
    wins = holds["FQ"] and m > 2 * se and m50 >= -2 * se50
    above = [o for o in names if o != "FQ" and holds[o] and (lambda d: d[0] > 2 * d[1])(paired(ALT, o, "FQ"))]
    verdict[bench] = dict(wins=wins, first=not above)
    print(f"\nRULE {bench}: FQ holds={holds['FQ']} | pooled FQ - {projstar} {m:+.4f} (SE {se:.4f}) | n=50 {m50:+.4f} (SE {se50:.4f})"
          f" -> WINS={wins} | arms above FQ by > 2 SE among level-holders: {above} -> RANKS FIRST={not above}"
          f" | size-adjusted FQ {MT['FQ']:.3f} vs {projstar} {MT[projstar]:.3f}")
    W = []
    for u, g in ALT.groupby("unit"):
        p = g[[f"I_{k}" for k in names]].mean(); p.index = names
        hl = p[[k for k in names if holds[k]]]
        W.append(dict(unit=u, best_level_holding=hl.idxmax(), best=hl.max(), FQ=p["FQ"], PROJstar=p[projstar]))
    W = pd.DataFrame(W); W.to_csv(os.path.join(P4, f"P4_{bench}_WINNERS.csv"), index=False)
    print("envelope (best level-holding arm per unit, mean):", round(W.best.mean(), 3), "| FQ", round(W.FQ.mean(), 3),
          "| unit winners:", W.best_level_holding.value_counts().to_dict())
c, p = verdict["canary"], verdict["plasmode"]
if c["wins"] and c["first"] and p["wins"] and p["first"]: v = "CONFIRMED"
elif c["wins"] and c["first"]: v = "CONFIRMED ON CANARY"
elif (c["wins"] or p["wins"]) and (not (c["first"] or p["first"]) or (p["first"] and not c["first"])): v = "PARTIAL"
else: v = "FAIL"
print("\nP4 VERDICT:", v, verdict)
print("\nseconds per data set:"); print(R.groupby(["bench", "n"])[["t_total", "t_proj", "t_build"]].mean().round(1).to_string())
