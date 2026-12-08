"""p5_posthoc_paul.py -- POST HOC look at Paul (made after the verdicts were computed; it changes
no verdict). Is Stukel's lead over FQ a size effect?

1. Null rejection at .05 of Stukel, FQ and the other leading arms in each null cell.
2. Size-adjusted power: each arm's cutoff from the matching null cell (M1 -> N1, M2 -> N2, M3/M4/M5 -> N3, M6 -> N4,
   same n; 500 nulls per cell), under two conventions:
     A  (p5_analyze.py) c = the lower 5% empirical quantile of the null p-values (order statistic 25 of 500); reject
        p < c, and p = c with the probability that brings the null rate to exactly .05;
     B  c = order statistic 26 of 500; reject p < c, ties at c randomised the same way.
   Both reject exactly 25 of the 500 nulls in the sample. They differ only for continuous p-values (chi-square arms):
   B also rejects alternatives that fall between the 25th and 26th null order statistics.
3. Bootstrap SE (400 resamples of the null and the alternative rows within each cell) of the size-adjusted
   differences against FQ, so that no "no difference" reading is drawn without its SE.
Writes results/p5/P5_paul_POSTHOC.txt. Run: python p5_posthoc_paul.py
"""
import glob
import os

import numpy as np
import pandas as pd

HERE = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))  # archive root
P5 = os.path.join(HERE, "results", "p5")
R = pd.concat([pd.read_csv(f) for f in glob.glob(os.path.join(P5, "rows", "paul_*.csv"))], ignore_index=True)
R = R[R.fail == 0]
ARMS = {"FQ": "p_fq", "FQ-chi2": "p_fqchi2", "Stukel": "p_stukel", "WMINP-65": "p_wminp65", "G-FIX3": "p_gfix3",
        "HB": "p_hb", "MINP-NF": "p_minpnf", "MK-h": "p_mkh", "PROJ": "p_proj"}
MATCH = {"M1": "N1", "M2": "N2", "M3": "N3", "M4": "N3", "M5": "N3", "M6": "N4"}
NUL = R[R.kind == 0]; ALT = R[R.kind == 1]
out = []


def say(s=""):
    out.append(s); print(s)


def sa_power(p0, p1, conv):
    p0 = np.sort(p0[~np.isnan(p0)]); p1 = p1[~np.isnan(p1)]
    k = int(np.floor(0.05 * (len(p0) - 1))) if conv == "A" else int(np.floor(0.05 * len(p0)))
    c = p0[k]; below = np.mean(p0 < c); at = np.mean(p0 == c)
    g = 0.0 if at == 0 else min(max((0.05 - below) / at, 0.0), 1.0)
    return np.mean(p1 < c) + g * np.mean(p1 == c)


say("POST HOC (not part of the pre-declared rule; the verdicts in 46 stay as computed)")
say("\n1. Null rejection at .05 by null cell:")
T = NUL.groupby(["cell", "n"])[[ARMS[k] for k in ARMS]].apply(lambda g: (g <= 0.05).mean()); T.columns = list(ARMS)
say(T.round(3).to_string())
cells = [(c, n) for c in sorted(ALT.cell.unique()) for n in (100, 500, 1000)]
cache = {}
for (c, n) in cells:
    cache[(c, n)] = (NUL[(NUL.cell == MATCH[c]) & (NUL.n == n)], ALT[(ALT.cell == c) & (ALT.n == n)])


def pooled_sa(conv, idx=None, sub=None):
    res = {}
    for k, col in ARMS.items():
        v = []
        for (c, n) in cells:
            if sub is not None and c not in sub: continue
            nu, al = cache[(c, n)]
            if idx is not None:
                nu = nu.iloc[idx[(c, n)][0]]; al = al.iloc[idx[(c, n)][1]]
            v.append(sa_power(nu[col].to_numpy(float), al[col].to_numpy(float), conv))
        res[k] = np.mean(v)
    return pd.Series(res)


for conv in ["A", "B"]:
    base = pooled_sa(conv); b45 = pooled_sa(conv, sub={"M4", "M5"})
    rng = np.random.default_rng(20261203)
    boots = []
    for _ in range(400):
        idx = {(c, n): (rng.integers(0, len(cache[(c, n)][0]), len(cache[(c, n)][0])),
                        rng.integers(0, len(cache[(c, n)][1]), len(cache[(c, n)][1]))) for (c, n) in cells}
        boots.append(pooled_sa(conv, idx))
    Bt = pd.DataFrame(boots)
    D = Bt.sub(Bt["FQ"], axis=0)
    tab = pd.DataFrame({"size-adjusted pooled": base, "minus FQ": base - base["FQ"], "bootstrap SE of minus FQ": D.std(ddof=1),
                        "M4+M5 only": b45})
    say(f"\n2. Size-adjusted pooled power, convention {conv} (18 units, equal weight; bootstrap SE from 400 resamples):")
    say(tab.sort_values("size-adjusted pooled", ascending=False).round(3).to_string())

say("\n3. Raw power minus size-adjusted power (convention A), Stukel and FQ, by unit:")
rows = []
for (c, n) in cells:
    nu, al = cache[(c, n)]
    rows.append({"unit": f"{c}|n{n}", **{f"{k} raw": np.mean(al[ARMS[k]] <= 0.05) for k in ["Stukel", "FQ"]},
                 **{f"{k} size-adj": sa_power(nu[ARMS[k]].to_numpy(float), al[ARMS[k]].to_numpy(float), "A") for k in ["Stukel", "FQ"]},
                 "null Stukel": np.mean(nu[ARMS["Stukel"]] <= 0.05), "null FQ": np.mean(nu[ARMS["FQ"]] <= 0.05)})
say(pd.DataFrame(rows).set_index("unit").round(3).to_string())
open(os.path.join(P5, "P5_paul_POSTHOC.txt"), "w").write("\n".join(out) + "\n")
