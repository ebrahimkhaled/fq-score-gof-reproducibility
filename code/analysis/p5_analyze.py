"""p5_analyze.py -- P5 confirmatory benchmarks (Paul 2013; Kuss 2002) by the rule of 45_CONFIRM_PLAN.md sec. 3,
Amendment A and Note B1.

Contenders: G-FIX3 (primary), MK-h and FQ (secondary lines; FQ's "NOT BEHIND FQ" is read as "not behind G-FIX3").
Units: Paul (model, n), 18; Kuss (alternative, M, m), 24. Null cells: Paul (null, n), 12; Kuss (null, M, m), 24.
Pooled raw power = equal-weight mean over units; paired SE = sqrt(sum_c w_c^2 var_c / N_c), var_c the variance of the
paired rejection-indicator difference in unit c (36 sec. 3). Level: pooled null rejection (equal weight over cells)
in [.035, .065] and no null cell above .085 (.090 for a cell cut to 300 nulls). An NA p-value of a published or
chi-square test counts as non-rejection; a row with fail = 1 is excluded for every arm and counted. An arm that does not
exist in a unit (HL at g > n / 5; HL at g != 10 on Kuss; McCullagh and Osius-Rojek on Paul) is compared on the units
where it exists (Note B1.3). Run: python p5_analyze.py <paul|kuss>; writes results/p5/P5_<bench>_*.csv.
"""
import glob
import os
import sys
import warnings

import numpy as np
import pandas as pd
from scipy.stats import binom

warnings.simplefilter("ignore", category=DeprecationWarning); warnings.simplefilter("ignore", category=RuntimeWarning)

HERE = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))  # archive root
P5 = os.path.join(HERE, "results", "p5")
A = 0.05
BENCH = sys.argv[1]
SMOKE = len(sys.argv) > 2                                  # smoke test on the time rows; outputs to the given folder
ROWS = os.path.join(P5, "rows_time" if SMOKE else "rows")
OUT = sys.argv[2] if SMOKE else P5
pd.set_option("display.width", 250); pd.set_option("display.max_columns", 40); pd.set_option("display.max_rows", 500)

R = pd.concat([pd.read_csv(f, keep_default_na=False, na_values=["NA", ""])
               for f in glob.glob(os.path.join(ROWS, f"{BENCH}_*.csv"))], ignore_index=True)
dup = R.duplicated(["bench", "cell", "n", "m", "rep"])
print(f"rows {len(R)} | duplicate rows dropped {int(dup.sum())}")
R = R[~dup].copy()
FAILED = R[R.fail == 1]
print(f"rows with fail = 1 (excluded for every arm): {len(FAILED)}")
if len(FAILED):
    print(FAILED.groupby(["cell", "n", "m"]).size().to_string()); print(FAILED.error.value_counts().head(10).to_string())
R = R[R.fail == 0].copy()
print(f"refit failures per data set (n_fail): mean {R.n_fail.mean():.3f}, max {R.n_fail.max()}, data sets with any {int((R.n_fail > 0).sum())}")

ARMS = {"G-FIX3": "p_gfix3", "MK-h": "p_mkh", "FQ": "p_fq", "PROJ": "p_proj", "PROJ-s": "p_projs", "GP-bank": "p_gpbank",
        "MINP-NF": "p_minpnf", "HB": "p_hb", "WMINP-65": "p_wminp65", "FQ-chi2": "p_fqchi2",
        "IM_FULL": "p_imfull", "IM_FULL-chi2": "p_imfull_chi2", "IM_DIAG": "p_imdiag", "IM_DIAG-chi2": "p_imdiag_chi2",
        "Stukel": "p_stukel", "HL": "p_hl10", "HL g=6": "p_hl6", "HL g=18": "p_hl18", "HL g=34": "p_hl34",
        "HL g=66": "p_hl66", "HL g=130": "p_hl130", "le Cessie": "p_lc", "Copas": "p_copas",
        "McCullagh": "p_mcc", "Osius-Rojek": "p_osius"}
BOOT = {"G-FIX3", "MK-h", "FQ", "PROJ", "PROJ-s", "GP-bank", "MINP-NF", "HB", "WMINP-65", "IM_FULL", "IM_DIAG"}
if BENCH == "paul":
    for k in ["McCullagh", "Osius-Rojek"]: ARMS.pop(k)
else:
    for k in ["HL g=6", "HL g=18", "HL g=34", "HL g=66", "HL g=130"]: ARMS.pop(k)
names = list(ARMS)


for k, c in ARMS.items():
    I = (R[c] <= A).astype(float)
    if k in BOOT:
        I = I.where(R[c].notna(), np.nan)
    else:
        I = I.where(R[c].notna(), 0.0)                     # NA of a published / chi-square test = no rejection
    if k.startswith("HL g="):                              # the arm exists only where g <= n / 5
        I = I.where(int(k.split("=")[1]) <= R.n / 5, np.nan)
    R["I_" + k] = I
nb = int(R[[f"I_{k}" for k in BOOT]].isna().any(axis=1).sum())
print(f"rows with an NA bootstrap p-value (should be 0): {nb}")

if BENCH == "paul":
    R["unit"] = R.cell + "|n" + R.n.astype(str)
    R["small"] = R.n == 100
    NULLOF = {"M1": "N1", "M2": "N2", "M3": "N3", "M4": "N3", "M5": "N3", "M6": "N4"}
    R["nullref"] = np.where(R.kind == 1, R.cell.map(NULLOF).fillna(""), R.cell) + "|n" + R.n.astype(str)
    SMALL = "n = 100"
else:
    R["unit"] = R.cell + "|M" + R.n.astype(str) + "|m" + R.m.astype(str)
    R["small"] = R.n == 100
    R["nullref"] = np.where(R.kind == 1, "KN_unif", R.cell) + "|M" + R.n.astype(str) + "|m" + R.m.astype(str)
    SMALL = "M = 100"
NUL = R[R.kind == 0].copy(); ALT = R[R.kind == 1].copy()
print(f"\n######## {BENCH.upper()} ########  units {ALT.unit.nunique()}, alternatives {len(ALT)}, null cells "
      f"{NUL.unit.nunique()}, nulls {len(NUL)}")


def pooled(d, k):
    u = d.groupby("unit")["I_" + k].mean().dropna()
    return u.mean() if len(u) else np.nan


def paired(d, a, b):
    d = d[d["I_" + a].notna() & d["I_" + b].notna()]
    if not len(d): return np.nan, np.nan, 0
    x = d["I_" + a] - d["I_" + b]; g = x.groupby(d.unit)
    m = g.mean(); v = g.var(ddof=1).fillna(0); N = g.size(); w = 1.0 / len(m)
    return m.mean(), float(np.sqrt((w ** 2 * v / N).sum())), len(m)


def fmt(m, se):
    return f"{m:+.3f} ({se:.3f})"


## ---- level
cnt = NUL.groupby("unit").size()
bound = pd.Series(np.where(cnt <= 300, .090, .085), index=cnt.index)
LEVc = NUL.groupby("unit")[[f"I_{k}" for k in names]].mean(); LEVc.columns = names
LEVx = NUL.groupby("unit")[[f"I_{k}" for k in names]].sum(); LEVx.columns = names
holds, LV, FAILS = {}, [], []
for k in names:
    v = LEVc[k].dropna()
    pl = v.mean(); worst = v.idxmax(); over = v[v > bound[v.index]]
    holds[k] = bool(.035 <= pl <= .065 and len(over) == 0)
    LV.append(dict(arm=k, pooled=pl, max_cell=v.max(), worst_cell=worst, cells_over_bound=len(over), holds=holds[k]))
    for cell in over.index:
        x = int(LEVx.loc[cell, k]); N = int(cnt[cell])
        FAILS.append(dict(arm=k, cell=cell, rate=x / N, rejections=x, N=N, bound=bound[cell],
                          exact_binom_p=float(binom.sf(x - 1, N, A))))
LV = pd.DataFrame(LV).set_index("arm"); LV.to_csv(os.path.join(OUT, f"P5_{BENCH}_LEVEL.csv"))
print("\nLEVEL (pooled over null cells, equal weight; worst cell):"); print(LV.round(3).to_string())
FAILS = pd.DataFrame(FAILS); FAILS.to_csv(os.path.join(OUT, f"P5_{BENCH}_LEVEL_FAILS.csv"), index=False)
print("\nsingle-cell level failures (exact binomial P(X >= x | N, .05)):")
print(FAILS.round(4).to_string(index=False) if len(FAILS) else "none")
LEVc.to_csv(os.path.join(OUT, f"P5_{BENCH}_LEVEL_BY_CELL.csv"))
print("\nnull rejection by cell:"); print(LEVc.round(3).to_string())

## ---- power
pw = pd.Series({k: pooled(ALT, k) for k in names})
bysmall = pd.Series({k: pooled(ALT[ALT.small], k) for k in names})
byn = pd.DataFrame({k: ALT.groupby("n").apply(lambda g: pooled(g, k)) for k in names}).T
byn.columns = [("n = " if BENCH == "paul" else "M = ") + str(c) for c in byn.columns]
bycell = pd.DataFrame({k: ALT.groupby("cell").apply(lambda g: pooled(g, k)) for k in names}).T
T = pd.concat([pw.rename("pooled"), byn, bycell], axis=1)
if BENCH == "paul":
    T["pooled without M2-M3"] = [pooled(ALT[~ALT.cell.isin(["M2", "M3"])], k) for k in names]
else:
    bym = pd.DataFrame({k: ALT.groupby("m").apply(lambda g: pooled(g, k)) for k in names}).T
    bym.columns = [f"m = {c}" for c in bym.columns]; T = pd.concat([T, bym], axis=1)
T.to_csv(os.path.join(OUT, f"P5_{BENCH}_POWER.csv"))
print("\nRAW POWER (pooled over units, equal weight):"); print(T.sort_values("pooled", ascending=False).round(3).to_string())
UNIT = ALT.groupby("unit")[[f"I_{k}" for k in names]].mean(); UNIT.columns = names
UNIT.to_csv(os.path.join(OUT, f"P5_{BENCH}_POWER_BY_UNIT.csv"))
print("\npower by unit:"); print(UNIT.round(3).to_string())

projstar = "PROJ" if pw["PROJ"] >= pw["PROJ-s"] else "PROJ-s"
print(f"\nPROJ* = {projstar} (PROJ {pw['PROJ']:.4f}, PROJ-s {pw['PROJ-s']:.4f})")

rows = []
for ref in [projstar, "FQ", "G-FIX3"]:
    for a in names:
        if a == ref: continue
        for lab, g in [("pooled", ALT)] + [(f"{'n' if BENCH == 'paul' else 'M'} = {n}", h) for n, h in ALT.groupby("n")] \
                + [(c, h) for c, h in ALT.groupby("cell")] + ([(f"m = {m}", h) for m, h in ALT.groupby("m")] if BENCH == "kuss" else []):
            m, se, nu = paired(g, a, ref); rows.append(dict(ref=ref, arm=a, unit=lab, diff=m, se=se, units=nu))
PR = pd.DataFrame(rows); PR.to_csv(os.path.join(OUT, f"P5_{BENCH}_PAIRED.csv"), index=False)
for ref in [projstar, "FQ", "G-FIX3"]:
    sh = PR[(PR.ref == ref) & PR.unit.isin(["pooled", SMALL])]
    print(f"\narm minus {ref} (paired SE):")
    print(sh.assign(t=[fmt(a, b) for a, b in zip(sh["diff"], sh.se)]).pivot(index="arm", columns="unit", values="t")
          .loc[[a for a in names if a != ref]].to_string())


## ---- size-adjusted (reported): each arm's own null quantile from the matched null cell
def matched(nul, alt):
    nul = nul[~np.isnan(nul)]; alt = alt[~np.isnan(alt)]
    if len(nul) < 100 or not len(alt): return np.nan
    c = np.quantile(nul, A, method="lower"); below = np.mean(nul < c); at = np.mean(nul == c)
    gm = 0 if at == 0 else min(max((A - below) / at, 0), 1); return np.mean(alt < c) + gm * np.mean(alt == c)


MT = {}
for k in names:
    vals = []
    for (u, nr), g in ALT.groupby(["unit", "nullref"]):
        if not g["I_" + k].notna().any(): continue
        vals.append(matched(NUL[NUL.unit == nr][ARMS[k]].to_numpy(float), g[ARMS[k]].to_numpy(float)))
    MT[k] = np.nanmean(vals) if len(vals) else np.nan
MT = pd.Series(MT); MT.to_csv(os.path.join(OUT, f"P5_{BENCH}_MATCHED.csv"))
print("\nsize-adjusted pooled power (null reference:", "N1/N2/N3/N4 by model" if BENCH == "paul" else "KN_unif at the same M, m", "):")
print(MT.sort_values(ascending=False).round(3).to_string())

## ---- rule, three verdict lines
VER = []
for C in ["G-FIX3", "MK-h", "FQ"]:
    m, se, _ = paired(ALT, C, projstar); ms, ses, _ = paired(ALT[ALT.small], C, projstar)
    wins = holds[C] and m > 2 * se and ms >= -2 * ses
    nbref = "G-FIX3" if C == "FQ" else "FQ"
    mb, seb, _ = paired(ALT, C, nbref); notbehind = mb >= -2 * seb
    above = []
    for o in names:
        if o == C or not holds[o]: continue
        d, s, nu = paired(ALT, o, C)
        if d > 2 * s: above.append(f"{o} {fmt(d, s)}" + (f" on {nu} units" if nu < ALT.unit.nunique() else ""))
    first = not above
    v = "CONFIRMED" if wins and notbehind and first else ("PARTIAL" if wins else "FAIL")
    VER.append(dict(contender=C, holds=holds[C], level=f"{LV.loc[C, 'pooled']:.3f} (worst {LV.loc[C, 'max_cell']:.3f})",
                    minus_projstar=fmt(m, se), small_n=fmt(ms, ses), WINS=wins, not_behind_ref=nbref,
                    not_behind=f"{fmt(mb, seb)} -> {notbehind}", above=above, RANKS_FIRST=first, verdict=v,
                    size_adj=f"{MT[C]:.3f} vs {projstar} {MT[projstar]:.3f}"))
VER = pd.DataFrame(VER); VER.to_csv(os.path.join(OUT, f"P5_{BENCH}_VERDICT.csv"), index=False)
print(f"\nRULE ({BENCH}; PROJ* = {projstar}; small-n clause at {SMALL}):")
for r in VER.itertuples():
    print(f"  {r.contender}: holds={r.holds} {r.level} | - {projstar} {r.minus_projstar} | {SMALL} {r.small_n} | WINS={r.WINS}"
          f" | vs {r.not_behind_ref} {r.not_behind} | level-holding arms above by > 2 SE: {r.above} | RANKS FIRST={r.RANKS_FIRST}"
          f" | VERDICT {r.verdict} | size-adjusted {r.size_adj}")

## ---- winners and envelope
W = []
for u, g in ALT.groupby("unit"):
    p = pd.Series({k: g["I_" + k].mean() for k in names})
    hl = p[[k for k in names if holds[k]]].dropna()
    W.append(dict(unit=u, best_level_holding=hl.idxmax() if len(hl) else "", best=hl.max() if len(hl) else np.nan,
                  **{k: p[k] for k in ["G-FIX3", "MK-h", "FQ", projstar]}))
W = pd.DataFrame(W); W.to_csv(os.path.join(OUT, f"P5_{BENCH}_WINNERS.csv"), index=False)
print("\nenvelope (best level-holding arm per unit):", round(W.best.mean(), 3), "| G-FIX3", round(W["G-FIX3"].mean(), 3),
      "| FQ", round(W.FQ.mean(), 3), "| unit winners:", W.best_level_holding.value_counts().to_dict())

## ---- cost and df
print("\nseconds per data set (t_total, t_build) by", "n" if BENCH == "paul" else "M and fitted p", ":")
key = ["n"] if BENCH == "paul" else ["n", R.cell.eq("KN_3cov").map({True: "p=3", False: "p=1"})]
print(R.groupby(key)[["t_total", "t_build"]].mean().round(1).to_string())
print("\ndf at the observed fit (FQ, IM_FULL, IM_DIAG):", R.groupby(["fqdf", "df_imfull", "df_imdiag"]).size().to_dict())
