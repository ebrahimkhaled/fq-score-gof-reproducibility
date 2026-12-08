"""p6_analyze.py -- P6 (47_RA_PLAN.md): RA-G, RA-G-McC and RA-FQ on Kuss Part H (mixed constellations 1-2, 1-10),
Part C (constant m = 1, 2, 5, 10, fresh seeds) and H + C pooled, by the rule of 45 sec. 3 / 47 sec. 6.

Units: (alternative, M, constellation); null cells: (null, M, constellation). Pooled raw power = equal-weight mean over
units; paired SE = sqrt(sum_c w_c^2 var_c / N_c) (36 sec. 3). Level: pooled null rejection (equal weight over cells)
in [.035, .065], no null cell above .085. NA of a published or asymptotic test = no rejection; a row with fail = 1 is
excluded for every arm and counted. PROJ* = the stronger of PROJ and PROJ-s (equal here: one fitted covariate in every
alternative). Contender lines: the primary (argv[1], default RA-G-McC per 47 sec. 10) and the two others; NOT BEHIND FQ
is "line - FQ >= -2 SE" for every line (47 sec. 9 item 9). Run: python p6_analyze.py [primary] [rows folder] [out folder]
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
P6 = os.path.join(HERE, "results", "p6")
PRIMARY = sys.argv[1] if len(sys.argv) > 1 else "RA-G-McC"
ROWS = sys.argv[2] if len(sys.argv) > 2 else os.path.join(P6, "rows")
OUT = sys.argv[3] if len(sys.argv) > 3 else P6
A = 0.05
pd.set_option("display.width", 260); pd.set_option("display.max_columns", 40); pd.set_option("display.max_rows", 500)

R = pd.concat([pd.read_csv(f, keep_default_na=False, na_values=["NA", ""], dtype={"con": str})
               for f in glob.glob(os.path.join(ROWS, "*.csv"))], ignore_index=True)
dup = R.duplicated(["cell", "n", "con", "rep"])
print(f"rows {len(R)} | duplicate rows dropped {int(dup.sum())} | by part {R.part.value_counts().to_dict()}")
R = R[~dup].copy()
FAILED = R[R.fail == 1]
print(f"rows with fail = 1 (excluded for every arm): {len(FAILED)}")
if len(FAILED): print(FAILED.groupby(["part", "cell", "n", "con"]).size().to_string()); print(FAILED.error.value_counts().head(10).to_string())
R = R[R.fail == 0].copy()
print(f"refit failures per data set: mean {R.n_fail.mean():.4f}, max {R.n_fail.max()}, data sets with any {int((R.n_fail > 0).sum())}")
print(f"switch: ON in {int(R.ra_on.sum())} of {len(R)} data sets; ON by constellation {R.groupby('con').ra_on.mean().round(3).to_dict()}")
off = R[R.ra_on == 0]
print(f"OFF data sets where RA-G != G-FIX3: {int((off.p_rag != off.p_gfix3).sum())}; RA-G-McC != G-FIX3: {int((off.p_ragmcc != off.p_gfix3).sum())};"
      f" RA-FQ != FQ: {int((off.p_rafq != off.p_fq).sum())}")

ARMS = {"RA-G-McC": "p_ragmcc", "RA-G": "p_rag", "RA-FQ": "p_rafq", "X_F": "p_xf", "G-FIX3": "p_gfix3", "MK-h": "p_mkh", "FQ": "p_fq",
        "PROJ": "p_proj", "PROJ-s": "p_projs", "GP-bank": "p_gpbank", "MINP-NF": "p_minpnf", "HB": "p_hb", "WMINP-65": "p_wminp65",
        "FQ-chi2": "p_fqchi2", "IM_FULL": "p_imfull", "IM_FULL-chi2": "p_imfull_chi2", "IM_DIAG": "p_imdiag", "IM_DIAG-chi2": "p_imdiag_chi2",
        "Stukel": "p_stukel", "HL": "p_hl10", "le Cessie": "p_lc", "Copas": "p_copas", "McCullagh": "p_mcc", "Osius-Rojek": "p_osius"}
BOOT = {"RA-G-McC", "RA-G", "RA-FQ", "G-FIX3", "MK-h", "FQ", "PROJ", "PROJ-s", "GP-bank", "MINP-NF", "HB", "WMINP-65", "IM_FULL", "IM_DIAG"}
names = list(ARMS)
for k, c in ARMS.items():
    I = (R[c] <= A).astype(float)
    R["I_" + k] = I.where(R[c].notna(), np.nan if k in BOOT else 0.0)
print(f"rows with an NA bootstrap p-value (should be 0): {int(R[[f'I_{k}' for k in BOOT]].isna().any(axis=1).sum())}")
R["unit"] = R.cell + "|M" + R.n.astype(str) + "|" + R.con
R["small"] = R.n == 100
R["nullref"] = np.where(R.kind == 1, "KN_unif", R.cell) + "|M" + R.n.astype(str) + "|" + R.con
CONTENDERS = [PRIMARY] + [c for c in ["RA-G-McC", "RA-G", "RA-FQ"] if c != PRIMARY]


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


def matched(nul, alt):
    nul = nul[~np.isnan(nul)]; alt = alt[~np.isnan(alt)]
    if len(nul) < 100 or not len(alt): return np.nan
    c = np.quantile(nul, A, method="lower"); below = np.mean(nul < c); at = np.mean(nul == c)
    gm = 0 if at == 0 else min(max((A - below) / at, 0), 1); return np.mean(alt < c) + gm * np.mean(alt == c)


VERDICTS = []
for part, sel in [("H", R.part == "H"), ("C", R.part == "C"), ("H+C", R.part.isin(["H", "C"]))]:
    B_ = R[sel]; NUL = B_[B_.kind == 0]; ALT = B_[B_.kind == 1]
    print(f"\n################ PART {part} ################  units {ALT.unit.nunique()}, alternatives {len(ALT)}, "
          f"null cells {NUL.unit.nunique()}, nulls {len(NUL)}")
    cnt = NUL.groupby("unit").size(); bound = pd.Series(np.where(cnt <= 300, .090, .085), index=cnt.index)
    LEVc = NUL.groupby("unit")[[f"I_{k}" for k in names]].mean(); LEVc.columns = names
    LEVx = NUL.groupby("unit")[[f"I_{k}" for k in names]].sum(); LEVx.columns = names
    holds, LV, FAILS = {}, [], []
    for k in names:
        v = LEVc[k].dropna(); pl = v.mean(); over = v[v > bound[v.index]]
        holds[k] = bool(.035 <= pl <= .065 and len(over) == 0)
        LV.append(dict(arm=k, pooled=pl, max_cell=v.max(), worst_cell=v.idxmax(), cells_over_bound=len(over), holds=holds[k]))
        for cell in over.index:
            x = int(LEVx.loc[cell, k]); N = int(cnt[cell])
            FAILS.append(dict(arm=k, cell=cell, rate=x / N, rejections=x, N=N, bound=bound[cell], exact_binom_p=float(binom.sf(x - 1, N, A))))
    LV = pd.DataFrame(LV).set_index("arm"); tag = part.replace("+", "")
    LV.to_csv(os.path.join(OUT, f"P6_{tag}_LEVEL.csv")); LEVc.to_csv(os.path.join(OUT, f"P6_{tag}_LEVEL_BY_CELL.csv"))
    FAILS = pd.DataFrame(FAILS); FAILS.to_csv(os.path.join(OUT, f"P6_{tag}_LEVEL_FAILS.csv"), index=False)
    print("\nLEVEL (pooled over null cells, equal weight; worst cell):"); print(LV.round(3).to_string())
    print("\nsingle-cell level failures (exact binomial P(X >= x | N, .05)):"); print(FAILS.to_string(index=False) if len(FAILS) else "none")
    print("\nnull rejection by cell:"); print(LEVc.round(3).to_string())
    pw = pd.Series({k: pooled(ALT, k) for k in names})
    cols = {"pooled": pw, "M = 100": pd.Series({k: pooled(ALT[ALT.n == 100], k) for k in names}),
            "M = 500": pd.Series({k: pooled(ALT[ALT.n == 500], k) for k in names})}
    for cl_, g in ALT.groupby("cell"): cols[cl_] = pd.Series({k: pooled(g, k) for k in names})
    for cn, g in ALT.groupby("con"): cols["con " + cn] = pd.Series({k: pooled(g, k) for k in names})
    T = pd.DataFrame(cols); T.to_csv(os.path.join(OUT, f"P6_{tag}_POWER.csv"))
    print("\nRAW POWER (pooled over units, equal weight):"); print(T.sort_values("pooled", ascending=False).round(3).to_string())
    UNIT = ALT.groupby("unit")[[f"I_{k}" for k in names]].mean(); UNIT.columns = names
    UNIT.to_csv(os.path.join(OUT, f"P6_{tag}_POWER_BY_UNIT.csv")); print("\npower by unit:"); print(UNIT.round(3).to_string())
    projstar = "PROJ" if pw["PROJ"] >= pw["PROJ-s"] else "PROJ-s"
    print(f"\nPROJ* = {projstar} (PROJ {pw['PROJ']:.4f}, PROJ-s {pw['PROJ-s']:.4f})")
    rows = []
    for ref in [projstar, "FQ", PRIMARY]:
        for a in names:
            if a == ref: continue
            groups = [("pooled", ALT), ("M = 100", ALT[ALT.small]), ("M = 500", ALT[~ALT.small])] + [(c, h) for c, h in ALT.groupby("cell")] + \
                     [("con " + c, h) for c, h in ALT.groupby("con")]
            for lab, g in groups:
                m, se, nu = paired(g, a, ref); rows.append(dict(ref=ref, arm=a, unit=lab, diff=m, se=se, units=nu))
    PR = pd.DataFrame(rows); PR.to_csv(os.path.join(OUT, f"P6_{tag}_PAIRED.csv"), index=False)
    for ref in [projstar, "FQ", PRIMARY]:
        sh = PR[(PR.ref == ref) & PR.unit.isin(["pooled", "M = 100"])]
        print(f"\narm minus {ref} (paired SE):")
        print(sh.assign(t=[fmt(a, b) for a, b in zip(sh["diff"], sh.se)]).pivot(index="arm", columns="unit", values="t")
              .loc[[a for a in names if a != ref]].to_string())
    MT = {}
    for k in names:
        vals = [matched(NUL[NUL.unit == nr][ARMS[k]].to_numpy(float), g[ARMS[k]].to_numpy(float)) for (u, nr), g in ALT.groupby(["unit", "nullref"])]
        MT[k] = np.nanmean(vals) if len(vals) else np.nan
    MT = pd.Series(MT); MT.to_csv(os.path.join(OUT, f"P6_{tag}_MATCHED.csv"))
    print("\nsize-adjusted pooled power (null reference: KN_unif at the same M and constellation; reported only):")
    print(MT.sort_values(ascending=False).round(3).to_string())
    print(f"\nRULE (part {part}; PROJ* = {projstar}; small-size clause at M = 100):")
    for C in CONTENDERS:
        m, se, _ = paired(ALT, C, projstar); ms, ses, _ = paired(ALT[ALT.small], C, projstar)
        wins = holds[C] and m > 2 * se and ms >= -2 * ses
        mb, seb, _ = paired(ALT, C, "FQ"); notbehind = mb >= -2 * seb
        above = []
        for o in names:
            if o == C or not holds[o]: continue
            d, s, nu = paired(ALT, o, C)
            if d > 2 * s: above.append(f"{o} {fmt(d, s)}")
        first = not above
        v = "CONFIRMED" if wins and notbehind and first else ("PARTIAL" if wins else "FAIL")
        VERDICTS.append(dict(part=part, contender=C, role="primary" if C == PRIMARY else "secondary", holds=holds[C],
                             level=f"{LV.loc[C, 'pooled']:.3f} (worst {LV.loc[C, 'max_cell']:.3f})", minus_projstar=fmt(m, se), z=m / se,
                             small=fmt(ms, ses), z_small=ms / ses, WINS=wins, minus_FQ=fmt(mb, seb), z_FQ=mb / seb, NOT_BEHIND_FQ=notbehind,
                             above="; ".join(above), RANKS_FIRST=first, verdict=v, size_adj=f"{MT[C]:.3f} vs {projstar} {MT[projstar]:.3f}"))
        print(f"  {C} [{'primary' if C == PRIMARY else 'secondary'}]: holds={holds[C]} {LV.loc[C, 'pooled']:.3f} (worst {LV.loc[C, 'max_cell']:.3f})"
              f" | - {projstar} {fmt(m, se)} z={m / se:+.2f} | M=100 {fmt(ms, ses)} z={ms / ses:+.2f} | WINS={wins}"
              f" | - FQ {fmt(mb, seb)} -> {notbehind} | above by > 2 SE: {above} | RANKS FIRST={first} | VERDICT {v}")
    W = []
    for u, g in ALT.groupby("unit"):
        p = pd.Series({k: g["I_" + k].mean() for k in names}); hl = p[[k for k in names if holds[k]]].dropna()
        W.append(dict(unit=u, best_level_holding=hl.idxmax() if len(hl) else "", best=hl.max() if len(hl) else np.nan,
                      **{k: p[k] for k in CONTENDERS + ["McCullagh", "X_F", "G-FIX3"]}))
    W = pd.DataFrame(W); W.to_csv(os.path.join(OUT, f"P6_{tag}_WINNERS.csv"), index=False)
    print(f"\nenvelope (best level-holding arm per unit): {W.best.mean():.3f} | " + " | ".join(f"{k} {W[k].mean():.3f}" for k in CONTENDERS)
          + " | unit winners: " + str(W.best_level_holding.value_counts().to_dict()))
V = pd.DataFrame(VERDICTS); V.to_csv(os.path.join(OUT, "P6_VERDICTS.csv"), index=False)
print("\nVERDICT LINES:"); print(V[["part", "contender", "role", "verdict", "holds", "minus_projstar", "small", "minus_FQ", "RANKS_FIRST", "above"]].to_string(index=False))
print("\nseconds per data set (t_total, t_build) by part, M and fitted p:")
print(R.groupby(["part", "n", R.cell.eq("KN_3cov").map({True: "p=3", False: "p=1"})])[["t_total", "t_build"]].mean().round(1).to_string())
