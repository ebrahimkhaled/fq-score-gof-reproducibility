"""p8_analyze.py -- P8 (51_P8_PLAN.md sec. 5; copy of p7_analyze.py with RA-FQ-n as the primary arm): RA-FQ-n on Part L (Liu, fresh seeds) and Part K (Kuss constant
constellations, fresh seeds).

Per part, for RA-FQ-n:
  HOLDS        pooled null rejection (equal weight over null cells) in [.035, .065] and no null cell above .085; a null cell
               is scenario x n (L) and cell x M x m (K);
  WINS         above PROJ* (the better of PROJ and PROJ-s by pooled raw power) by more than 2 paired SE pooled, and not behind
               PROJ* by more than 2 paired SE at the smallest size (n = 50 in L, M = 100 in K);
  RANKS FIRST  no level-holding arm above RA-FQ-999 by more than 2 paired SE (pooled raw power).
Pooled raw power = equal-weight mean over units (scenario x n x ci in L; cell x M x m in K); paired SE = sqrt(sum_c var_c / N_c) / K
over the K units. Verdict: CONFIRMED = HOLDS, WINS and RANKS FIRST in both parts; PARTIAL = HOLDS and WINS in both and RANKS
FIRST in exactly one; FAIL otherwise. Size-adjusted power is reported only (cutoff from the matching null cell: the same
scenario x n in L; KN_unif at the same M and m in K, as in p6_analyze.py).
Every arm that was run counts in RANKS FIRST. NA p-value: bootstrap arms none expected (counted and reported); published or
asymptotic tests = no rejection. Rows with fail = 1 are excluded for every arm and counted.
Run: python p7_analyze.py [rows folder] [out folder]  -> results/p7/P7_*.csv and printed tables.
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
ROWS = sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, "results", "p8", "rows")
OUT = sys.argv[2] if len(sys.argv) > 2 else os.path.join(HERE, "results", "p8")
A = 0.05
pd.set_option("display.width", 260); pd.set_option("display.max_columns", 45); pd.set_option("display.max_rows", 500)
C = "RA-FQ-n"

ARMS_L = {"RA-FQ-n": "p_RAFQN", "RA-FQ-999": "p_RAFQ999", "FQ-999": "p_FQ999", "FQ": "p_FQ", "FQ-chi2": "p_FQ_chi2", "Q": "p_Q", "G-FIX3": "p_GFIX3",
          "DG2.1-G": "p_DG21G", "DG2.1-G s4101": "p_DG21G_s4101", "DG2.1-G s4102": "p_DG21G_s4102", "DG2.1-G s4103": "p_DG21G_s4103",
          "BIC-MIX": "p_BICMIX", "WMINP-65": "p_WMINP65", "MK-h": "p_MKH", "GP-bank": "p_GPBANK", "PROJ": "p_PROJ", "PROJ-s": "p_PROJs",
          "HB": "p_HB", "ST": "p_ST", "MINP-NF": "p_MINPNF", "DG2-ENS": "p_DG2ENS", "IM_FULL": "p_IMFULL", "IM_FULL-chi2": "p_IMFULL_chi2",
          "IM_DIAG": "p_IMDIAG", "IM_DIAG-chi2": "p_IMDIAG_chi2", "Stukel": "p_Stukel", "HL": "p_HL", "le Cessie": "p_LC",
          "Copas": "p_Copas", "Osius-Rojek": "p_Osius"}
ASYM_L = {"FQ-chi2", "IM_FULL-chi2", "IM_DIAG-chi2", "Stukel", "HL", "le Cessie", "Copas", "Osius-Rojek"}
ARMS_K = {"RA-FQ-n": "p_rafqn", "RA-FQ-999": "p_rafq999", "FQ-999": "p_fq999", "FQ": "p_fq", "FQ-chi2": "p_fqchi2", "RA-FQ": "p_rafq", "RA-G": "p_rag",
          "RA-G-McC": "p_ragmcc", "X_F": "p_xf", "G-FIX3": "p_gfix3", "MK-h": "p_mkh", "GP-bank": "p_gpbank", "PROJ": "p_proj",
          "PROJ-s": "p_projs", "HB": "p_hb", "MINP-NF": "p_minpnf", "WMINP-65": "p_wminp65", "IM_FULL": "p_imfull",
          "IM_FULL-chi2": "p_imfull_chi2", "IM_DIAG": "p_imdiag", "IM_DIAG-chi2": "p_imdiag_chi2", "Stukel": "p_stukel", "HL": "p_hl10",
          "le Cessie": "p_lc", "Copas": "p_copas", "McCullagh": "p_mcc", "Osius-Rojek": "p_osius"}
ASYM_K = {"FQ-chi2", "X_F", "IM_FULL-chi2", "IM_DIAG-chi2", "Stukel", "HL", "le Cessie", "Copas", "McCullagh", "Osius-Rojek"}


def rafqn(D, p999, pchi, pboot):
    """RA-FQ-n (51 sec. 2): ON -> RA-FQ-999; OFF and n / df >= 5 with a defined chi2 p-value -> FQ-chi2; otherwise FQ-999."""
    use_chi = (D.ra_on == 0) & (D.fqdf > 0) & (D.n / D.fqdf.where(D.fqdf > 0) >= 5) & D[pchi].notna()
    br = np.where(D.ra_on == 1, "ON", np.where(use_chi, "OFF-chi2", "OFF-boot"))
    print(f"RA-FQ-n branches: {pd.Series(br).value_counts().to_dict()}")
    return np.where(D.ra_on == 1, D[p999], np.where(use_chi, D[pchi], D[pboot]))


def load(pattern, dtype=None):
    fs = glob.glob(os.path.join(ROWS, pattern))
    if not fs: return None
    return pd.concat([pd.read_csv(f, keep_default_na=False, na_values=["NA", ""], dtype=dtype) for f in fs], ignore_index=True)


def pooled(d, k):
    u = d.groupby("unit")["I_" + k].mean().dropna()
    return u.mean() if len(u) else np.nan


def paired(d, a, b):
    d = d[d["I_" + a].notna() & d["I_" + b].notna()]
    if not len(d): return np.nan, np.nan, 0
    x = d["I_" + a] - d["I_" + b]; g = x.groupby(d.unit)
    m = g.mean(); v = g.var(ddof=1).fillna(0); N = g.size()
    return m.mean(), float(np.sqrt((v / N).sum()) / len(m)), len(m)


def fmt(m, se):
    return f"{m:+.4f} ({se:.4f})"


def matched(nul, alt):
    nul = nul[~np.isnan(nul)]; alt = alt[~np.isnan(alt)]
    if len(nul) < 100 or not len(alt): return np.nan
    c = np.quantile(nul, A, method="lower"); below = np.mean(nul < c); at = np.mean(nul == c)
    gm = 0 if at == 0 else min(max((A - below) / at, 0), 1); return np.mean(alt < c) + gm * np.mean(alt == c)


def analyze(part, R, ARMS, ASYM, small_lab, size_col, size_small):
    tag = part
    print(f"\n################ PART {part} ################")
    dup = R.duplicated(["cell", "n", "kind", "ci", "rep"] if part == "L" else ["cell", "n", "con", "rep"])
    print(f"rows {len(R)} | duplicates dropped {int(dup.sum())} | fail = 1: {int((R.fail == 1).sum())}")
    R = R[~dup & (R.fail == 0)].copy()
    nf = "n_fail999"
    print(f"refit failures among 999: mean {R[nf].mean():.4f}, max {R[nf].max()}, data sets with any {int((R[nf] > 0).sum())}")
    print(f"switch ON in {int(R.ra_on.sum())} of {len(R)} data sets; OFF rows with RA-FQ-999 != FQ-999: "
          f"{int(((R.ra_on == 0) & (R[ARMS['RA-FQ-999']] != R[ARMS['FQ-999']])).sum())}")
    names = list(ARMS)
    for k, c in ARMS.items():
        I = (R[c] <= A).astype(float)
        R["I_" + k] = I.where(R[c].notna(), 0.0 if k in ASYM else np.nan)
    print(f"rows with an NA bootstrap p-value: {int(R[[f'I_{k}' for k in names if k not in ASYM]].isna().any(axis=1).sum())}")
    NUL = R[R.kind == 0].copy(); ALT = R[R.kind != 0].copy()
    print(f"units {ALT.unit.nunique()}, alternatives {len(ALT)}, null cells {NUL.unit.nunique()}, nulls {len(NUL)}")
    cnt = NUL.groupby("unit").size()
    LEVc = NUL.groupby("unit")[[f"I_{k}" for k in names]].mean(); LEVc.columns = names
    LEVx = NUL.groupby("unit")[[f"I_{k}" for k in names]].sum(); LEVx.columns = names
    holds, LV, FAILS = {}, [], []
    for k in names:
        v = LEVc[k].dropna(); pl = v.mean(); over = v[v > .085]
        holds[k] = bool(.035 <= pl <= .065 and len(over) == 0)
        LV.append(dict(arm=k, pooled=pl, max_cell=v.max(), worst_cell=v.idxmax(), cells_over_085=len(over), holds=holds[k]))
        for cell in over.index:
            x = int(LEVx.loc[cell, k]); N = int(cnt[cell])
            FAILS.append(dict(arm=k, cell=cell, rate=x / N, rejections=x, N=N, exact_binom_p=float(binom.sf(x - 1, N, A))))
    LV = pd.DataFrame(LV).set_index("arm"); LV.to_csv(os.path.join(OUT, f"P8_{tag}_LEVEL.csv"))
    LEVc.to_csv(os.path.join(OUT, f"P8_{tag}_LEVEL_BY_CELL.csv")); pd.DataFrame(FAILS).to_csv(os.path.join(OUT, f"P8_{tag}_LEVEL_FAILS.csv"), index=False)
    print("\nLEVEL (pooled over null cells, equal weight; worst cell):"); print(LV.round(4).to_string())
    print("\nsingle-cell level failures (exact binomial P(X >= x | N, .05)):"); print(pd.DataFrame(FAILS).to_string(index=False) if FAILS else "none")
    pw = pd.Series({k: pooled(ALT, k) for k in names})
    cols = {"pooled": pw}
    for s, g in ALT.groupby(size_col): cols[f"{size_col} = {s}"] = pd.Series({k: pooled(g, k) for k in names})
    for c_, g in ALT.groupby("cell"): cols[c_] = pd.Series({k: pooled(g, k) for k in names})
    if part == "K":
        for m_, g in ALT.groupby("con"): cols["m = " + m_] = pd.Series({k: pooled(g, k) for k in names})
    else:
        for ci_, g in ALT.groupby("ci"): cols[f"ci = {ci_}"] = pd.Series({k: pooled(g, k) for k in names})
    T = pd.DataFrame(cols); T.to_csv(os.path.join(OUT, f"P8_{tag}_POWER.csv"))
    print("\nRAW POWER (equal-weight mean over units):"); print(T.sort_values("pooled", ascending=False).round(4).to_string())
    projstar = "PROJ" if pw["PROJ"] >= pw["PROJ-s"] else "PROJ-s"
    print(f"\nPROJ* = {projstar} (PROJ {pw['PROJ']:.4f}, PROJ-s {pw['PROJ-s']:.4f})")
    rows = []
    for ref in [projstar, C]:
        for a in names:
            if a == ref: continue
            for lab, g in [("pooled", ALT)] + [(f"{size_col} = {s}", h) for s, h in ALT.groupby(size_col)]:
                m, se, nu = paired(g, a, ref); rows.append(dict(ref=ref, arm=a, unit=lab, diff=m, se=se, units=nu))
    PR = pd.DataFrame(rows); PR.to_csv(os.path.join(OUT, f"P8_{tag}_PAIRED.csv"), index=False)
    for ref in [projstar, C]:
        sh = PR[PR.ref == ref]
        print(f"\narm minus {ref} (paired SE), pooled and by {size_col}:")
        print(sh.assign(t=[fmt(a, b) for a, b in zip(sh["diff"], sh.se)]).pivot(index="arm", columns="unit", values="t")
              .loc[[a for a in names if a != ref]].to_string())
    MT = {}
    for k in names:
        vals = [matched(NUL[NUL.unit == nr][ARMS[k]].to_numpy(float), g[ARMS[k]].to_numpy(float)) for (u, nr), g in ALT.groupby(["unit", "nullref"])]
        MT[k] = np.nanmean(vals) if vals else np.nan
    MT = pd.Series(MT); MT.to_csv(os.path.join(OUT, f"P8_{tag}_MATCHED.csv"))
    print("\nsize-adjusted pooled power (reported only):"); print(MT.sort_values(ascending=False).round(4).to_string())
    m, se, _ = paired(ALT, C, projstar); ms, ses, _ = paired(ALT[ALT[size_col] == size_small], C, projstar)
    wins = m > 2 * se and ms >= -2 * ses
    above = []
    for o in names:
        if o == C or not holds[o]: continue
        d, s, nu = paired(ALT, o, C)
        if d > 2 * s: above.append(f"{o} {fmt(d, s)}")
    first = not above
    res = dict(part=part, holds=holds[C], level=f"{LV.loc[C, 'pooled']:.4f} (worst {LV.loc[C, 'max_cell']:.3f}, {LV.loc[C, 'worst_cell']})",
               projstar=projstar, minus_projstar=fmt(m, se), z=m / se, small=f"{small_lab}: {fmt(ms, ses)}", z_small=ms / ses, WINS=wins,
               above="; ".join(above), RANKS_FIRST=first, pooled_power=pw[C], size_adj=MT[C], size_adj_projstar=MT[projstar])
    print(f"\nRULE part {part}: HOLDS={holds[C]} {res['level']} | - {projstar} {fmt(m, se)} z={m / se:+.2f} | {small_lab} {fmt(ms, ses)} "
          f"z={ms / ses:+.2f} | WINS={wins} | level-holding arms above by > 2 SE: {above} | RANKS FIRST={first}")
    W = []
    for u, g in ALT.groupby("unit"):
        p = pd.Series({k: g["I_" + k].mean() for k in names}); hl = p[[k for k in names if holds[k]]].dropna()
        W.append(dict(unit=u, best_level_holding=hl.idxmax() if len(hl) else "", best=hl.max() if len(hl) else np.nan, RAFQN=p[C]))
    W = pd.DataFrame(W); W.to_csv(os.path.join(OUT, f"P8_{tag}_WINNERS.csv"), index=False)
    print(f"envelope (best level-holding arm per unit): {W.best.mean():.4f} | {C} {W.RAFQN.mean():.4f} | unit winners: "
          f"{W.best_level_holding.value_counts().to_dict()}")
    print(f"\nseconds per data set by {size_col}:"); print(R.groupby(size_col)["t_total"].mean().round(1).to_string())
    return res


out = []
L = load("liu_*.csv")
if L is not None:
    L["p_RAFQN"] = rafqn(L, "p_RAFQ999", "p_FQ_chi2", "p_FQ999")
    L["unit"] = L.cell + "|n" + L.n.astype(str) + "|ci" + L.ci.astype(str)
    L.loc[L.kind == 0, "unit"] = L.cell + "|n" + L.n.astype(str)
    L["nullref"] = L.cell + "|n" + L.n.astype(str)
    out.append(analyze("L", L, ARMS_L, ASYM_L, "n = 50", "n", 50))
K = load("K_*.csv", dtype={"con": str})
if K is not None:
    K["ci"] = 0
    K["p_rafqn"] = rafqn(K, "p_rafq999", "p_fqchi2", "p_fq999")
    K["unit"] = K.cell + "|M" + K.n.astype(str) + "|m" + K.con
    K["nullref"] = np.where(K.kind == 1, "KN_unif", K.cell) + "|M" + K.n.astype(str) + "|m" + K.con
    out.append(analyze("K", K, ARMS_K, ASYM_K, "M = 100", "n", 100))
V = pd.DataFrame(out); V.to_csv(os.path.join(OUT, "P8_RULE.csv"), index=False)
print("\nRULE TABLE (RA-FQ-n):"); print(V[["part", "holds", "level", "minus_projstar", "small", "WINS", "RANKS_FIRST", "above"]].to_string(index=False))
if len(V) == 2:
    hw = all(V.holds) and all(V.WINS); nf = int(V.RANKS_FIRST.sum())
    verdict = "CONFIRMED" if hw and nf == 2 else ("PARTIAL" if hw and nf == 1 else "FAIL")
    print(f"\nP8 VERDICT (51 sec. 5): {verdict}")
else:
    print("\nP8 VERDICT: needs both parts")
