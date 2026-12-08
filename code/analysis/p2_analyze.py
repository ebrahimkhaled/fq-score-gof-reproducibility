"""p2_analyze.py -- P2 by the rule of 22_P2_PLAN.md section 5, on Liu S1-S4 and Hosmer (1997).

Power = raw rejection at .05; paired SE = sd(I_a - I_b) / sqrt(N). PROJ* = the stronger of PROJ and PROJ-s per benchmark.
An arm HOLDS LEVEL on a benchmark if its pooled null rejection is in [.035, .065] and no null cell (cell x n) is above .085.
WINS: holds level, pooled power above PROJ* by > 2 paired SE, and at n = 50 not behind PROJ* by > 2 paired SE.
RANKS FIRST: no other level-holding arm has pooled power above it by > 2 paired SE.
Writes results/p2/P2_*.csv. Run: python p2_analyze.py
"""
import glob
import os
import numpy as np
import pandas as pd

HERE = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))  # archive root
PAP = os.path.join(HERE, "external")  # rows of an earlier study; not part of this archive
P2 = os.path.join(HERE, "results", "p2")
A = 0.05
pd.set_option("display.width", 260); pd.set_option("display.max_columns", 40); pd.set_option("display.max_rows", 300)


def rd(pattern):
    return pd.concat([pd.read_csv(f, keep_default_na=False, na_values=["NA", ""]) for f in glob.glob(pattern)], ignore_index=True)


R = rd(os.path.join(P2, "rows", "*.csv"))
print("rows", len(R), R.groupby(["bench", "kind"]).size().to_dict(), "| NA rows", int(R.p_fq.isna().sum()), "| refit failures", int(R.n_fail.sum()))
print("Liu FQ/FQS reproduce P1 on", int(R[R.bench == "liu"].liu_check.sum()), "of", int((R.bench == "liu").sum()))

# Liu: stored DG, pair score and GRP (as P1)
L = R[R.bench == "liu"].copy(); L["S"] = L.cell.str[1].astype(int); L["Cr"] = L.C.fillna(0).round(2)
key = ["S", "n", "kind", "Cr", "rep"]
AB = rd(os.path.join(PAP, "theory/tier3/rows_AB", "liu_*.csv")); AB["Cr"] = AB.C.round(2)
AB = AB.rename(columns={"p_dg": "r_dg_shipped", "p_score": "r_pair_score", "p_grp": "r_grp"})[key + ["r_dg_shipped", "r_pair_score", "r_grp"]]
AP = rd(os.path.join(PAP, "theory/shipped_level/rows_liu_ap", "*.csv")).rename(columns={"setting": "S", "p_allpairs": "r_dg_allpairs"})
AP["Cr"] = AP.C.fillna(0).round(2); AP = AP[key + ["r_dg_allpairs"]]
S1 = rd(os.path.join(PAP, "phd/rows_s1", "S1_*_s101000.csv")).rename(columns={"setting": "S", "v1": "r_dg_s1"}); S1["Cr"] = S1.C.round(2)
L = L.merge(AB, on=key, how="left").merge(AP, on=key, how="left").merge(S1[key + ["r_dg_s1"]], on=key, how="left")
L["r_dg_shipped"] = L.r_dg_shipped.fillna(L.r_dg_s1)
L.loc[L.S.isin([3, 4]) & L.r_dg_allpairs.isna(), "r_dg_allpairs"] = L.r_dg_shipped
H = R[R.bench == "hosmer"].copy()
ALL = pd.concat([L, H], ignore_index=True, sort=False)

CAND = {"FQ": "p_fq", "ST": "p_st", "FQS": "p_fqs", "HB": "p_hb", "MINP": "p_minp"}
OTHER = {"LRQ": "p_lrq", "PROJ": "p_proj", "PROJ-s": "p_projs", "HL": "p_hl", "Stukel": "p_stukel", "le Cessie": "p_lc",
         "Osius-Rojek": "p_or", "Copas": "p_copas", "DG shipped (stored)": "r_dg_shipped", "DG all-pairs (stored)": "r_dg_allpairs",
         "pair score (stored)": "r_pair_score", "GRP (stored)": "r_grp"}
ARMS = {**CAND, **OTHER}
for k, c in ARMS.items():
    ALL["I_" + k] = (ALL[c] <= A).astype(float).where(ALL[c].notna())
ALL["unit"] = ALL.cell
names = list(ARMS)


def paired(g, a, b):
    d = (g["I_" + a] - g["I_" + b]).dropna()
    return (d.mean(), d.std(ddof=1) / np.sqrt(len(d)), len(d)) if len(d) > 1 else (np.nan, np.nan, 0)


out_lines = []
verdict = {}
for bench in ["liu", "hosmer"]:
    B_ = ALL[ALL.bench == bench]; NUL = B_[B_.kind == 0]; ALT = B_[B_.kind != 0]
    avail = [k for k in names if ALT["I_" + k].notna().mean() > .95]
    print(f"\n######## {bench.upper()} ########  arms on >95% of alternatives: {avail}")
    LEV = NUL.groupby(["cell", "n"])[[f"I_{k}" for k in avail]].mean(); LEV.columns = avail
    pooled_lev = NUL[[f"I_{k}" for k in avail]].mean(); pooled_lev.index = avail
    holds = {k: (.035 <= pooled_lev[k] <= .065) and (LEV[k].max() <= .085) for k in avail}
    LEV.loc[("POOLED", 0), :] = pooled_lev.to_numpy(); LEV.to_csv(os.path.join(P2, f"P2_{bench}_LEVEL.csv"))
    print("level (pooled, max cell):"); print(pd.DataFrame({"pooled": pooled_lev, "max_cell": LEV.drop(("POOLED", 0))[avail].max(), "holds": pd.Series(holds)}).round(3).to_string())
    POW = ALT[[f"I_{k}" for k in avail]].mean(); POW.index = avail
    byN = ALT.groupby("n")[[f"I_{k}" for k in avail]].mean(); byN.columns = avail
    byF = ALT.groupby("family")[[f"I_{k}" for k in avail]].mean(); byF.columns = avail
    T = pd.concat([POW.rename("pooled"), byN.T, byF.T], axis=1)
    if bench == "hosmer":
        T["pooled without Ia"] = ALT[ALT.family != "interaction_a"][[f"I_{k}" for k in avail]].mean().to_numpy()
    T.to_csv(os.path.join(P2, f"P2_{bench}_POWER.csv")); print("\nraw power:"); print(T.round(3).to_string())
    cellp = ALT.groupby(["cell", "n"])[[f"I_{k}" for k in avail]].mean(); cellp.columns = avail
    cellp.to_csv(os.path.join(P2, f"P2_{bench}_POWER_BY_CELL.csv"))
    projstar = "PROJ" if POW["PROJ"] >= POW["PROJ-s"] else "PROJ-s"
    print(f"PROJ* = {projstar} (PROJ {POW['PROJ']:.4f}, PROJ-s {POW['PROJ-s']:.4f})")
    rows = []
    for a in avail:
        for ref in ["PROJ", "PROJ-s"]:
            if a == ref:
                continue
            for unit, g in [("pooled", ALT)] + [(f"n={n}", h) for n, h in ALT.groupby("n")] + [(f, h) for f, h in ALT.groupby("family")]:
                m, se, N = paired(g, a, ref); rows.append(dict(arm=a, ref=ref, unit=unit, diff=m, se=se, N=N))
    PR = pd.DataFrame(rows); PR.to_csv(os.path.join(P2, f"P2_{bench}_PAIRED.csv"), index=False)
    sh = PR[(PR.ref == projstar) & PR.arm.isin(list(CAND) + ["LRQ", "le Cessie", "Stukel", "PROJ" if projstar == "PROJ-s" else "PROJ-s"])]
    print(f"\narm minus {projstar} (paired SE):")
    print(sh.assign(t=sh["diff"].map("{:+.3f}".format) + " (" + sh.se.map("{:.3f}".format) + ")").pivot(index="unit", columns="arm", values="t").to_string())
    # size-adjusted, per n, nulls pooled over the benchmark's null cells at that n
    def matched(nul, alt):
        nul = nul[~np.isnan(nul)]; alt = alt[~np.isnan(alt)]
        if len(nul) < 100 or not len(alt): return np.nan
        c = np.quantile(nul, A, method="lower"); below = np.mean(nul < c); at = np.mean(nul == c)
        gm = 0 if at == 0 else min(max((A - below) / at, 0), 1); return np.mean(alt < c) + gm * np.mean(alt == c)
    MT = pd.DataFrame({k: {n: matched(NUL[NUL.n == n][ARMS[k]].to_numpy(float), ALT[ALT.n == n][ARMS[k]].to_numpy(float))
                          for n in sorted(ALT.n.unique())} for k in avail})
    MT.loc["mean over n"] = MT.mean()
    MT.to_csv(os.path.join(P2, f"P2_{bench}_MATCHED.csv")); print("\nsize-adjusted power (by n):"); print(MT.round(3).T.to_string())
    # winners and envelope
    W = []
    for (c, n), g in ALT.groupby(["cell", "n"]):
        pw = g[[f"I_{k}" for k in avail]].mean(); pw.index = avail
        W.append(dict(cell=c, n=n, best=pw.idxmax(), best_power=pw.max(), envelope=pw.max(), **{k: pw[k] for k in list(CAND) + [projstar]}))
    W = pd.DataFrame(W); W.to_csv(os.path.join(P2, f"P2_{bench}_WINNERS.csv"), index=False)
    print("\nenvelope (mean over cells of the best arm in each cell) vs arms:")
    print(W[["envelope"] + list(CAND) + [projstar]].mean().round(3).to_string())
    print("cell winners:", W.best.value_counts().to_dict())
    # rule
    res = {}
    for c in CAND:
        if c not in avail:
            continue
        p = PR[(PR.arm == c) & (PR.ref == projstar) & (PR.unit == "pooled")].iloc[0]
        p50 = PR[(PR.arm == c) & (PR.ref == projstar) & (PR.unit == "n=50")].iloc[0]
        wins = holds[c] and p["diff"] > 2 * p.se and p50["diff"] >= -2 * p50.se
        above = []
        for o in avail:
            if o == c or not holds.get(o, False):
                continue
            m, se, _ = paired(ALT, o, c)
            if m > 2 * se:
                above.append(o)
        res[c] = dict(holds=holds[c], diff=p["diff"], se=p.se, diff50=p50["diff"], se50=p50.se, wins=wins, ranks_first=not above,
                      beaten_by=",".join(above), power=POW[c])
    RS = pd.DataFrame(res).T; RS.to_csv(os.path.join(P2, f"P2_{bench}_RULE.csv"))
    print(f"\nRULE on {bench} (vs {projstar}):"); print(RS.to_string())
    verdict[bench] = RS

both = [c for c in CAND if c in verdict["liu"].index and c in verdict["hosmer"].index]
q = {c: [bool(verdict[b].loc[c, "wins"]) and bool(verdict[b].loc[c, "ranks_first"]) for b in ["liu", "hosmer"]] for c in both}
base = [c for c in both if all(q[c])]
one = [c for c in both if any(q[c])]
if base:
    best = max(base, key=lambda c: (verdict["liu"].loc[c, "power"] + verdict["hosmer"].loc[c, "power"]) / 2); v = f"BASE FOUND: {best}"
elif one:
    v = "PARTIAL: " + ", ".join(f"{c} on {'Liu' if q[c][0] else 'Hosmer'}" for c in one)
elif any(bool(verdict[b].loc[c, "wins"]) for b in ["liu", "hosmer"] for c in both):
    v = "PARTIAL (wins without ranking first): " + ", ".join(f"{c}/{b}" for b in ["liu", "hosmer"] for c in both if bool(verdict[b].loc[c, "wins"]))
else:
    v = "NONE"
print("\nVERDICT:", v, "| per candidate (Liu, Hosmer) win-and-rank-first:", q)
print("\nseconds per data set (all arms; projection part):")
print(ALL.groupby(["bench", "n"])[["t_total", "t_proj"]].mean().round(2).to_string())
