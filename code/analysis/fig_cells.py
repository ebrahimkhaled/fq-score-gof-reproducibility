"""Figure 3 of the paper, from the per-data-set p-values of the confirmatory study
(results/p8/rows_liu_all.csv.gz, rows_K_all.csv.gz).

Figure 3 (fig_cells.pdf): power of FQ-R against power of the projection test in every alternative cell
(48 Liu cells: scenario x n x strength; 24 Kuss cells: departure x M x m).

A test rejects when p <= 0.05; FQ-R is formed as in p8_analyze.py (replicated branch when the switch is on,
chi-squared reference when n / df >= 5, otherwise the bootstrap). The projection test is PROJ-s on the Liu
designs and PROJ on the Kuss designs, the better of the two versions on each, as in the paper. Vector PDF."""
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

HERE = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))  # archive root
P8 = os.path.join(HERE, "results", "p8")
FIG = os.path.join(HERE, "results", "figures")
A = 0.05


def read(name):
    d = pd.read_csv(os.path.join(P8, name), low_memory=False, keep_default_na=False, na_values=["NA", ""])
    return d[d.fail == 0].copy()


def fq_r(d, p999, pchi, pboot):
    use_chi = (d.ra_on == 0) & (d.fqdf > 0) & (d.n / d.fqdf.where(d.fqdf > 0) >= 5) & d[pchi].notna()
    return np.where(d.ra_on == 1, d[p999], np.where(use_chi, d[pchi], d[pboot]))


L = read("rows_liu_all.csv.gz")
L["FQ-R"] = fq_r(L, "p_RAFQ999", "p_FQ_chi2", "p_FQ999")
L = L[L.kind == 2]
K = read("rows_K_all.csv.gz")
K["FQ-R"] = fq_r(K, "p_rafq999", "p_fqchi2", "p_fq999")
K = K[K.kind == 1]

plt.rcParams.update({"font.size": 9, "font.family": "serif", "axes.spines.top": False, "axes.spines.right": False})

# ---- Figure 3: FQ-R against the projection test, cell by cell ----
def cells(d, keys, proj):
    g = d.groupby(keys)
    out = pd.DataFrame({"fqr": g["FQ-R"].apply(lambda p: (p <= A).mean()),
                        "proj": g[proj].apply(lambda p: (p <= A).mean()), "N": g.size()}).reset_index()
    out["se"] = np.sqrt(g.apply(lambda x: ((x["FQ-R"] <= A).astype(float) - (x[proj] <= A).astype(float)).var(ddof=1),
                                include_groups=False).values / out.N)
    return out


cl = cells(L, ["family", "n", "C"], "p_PROJs")
ck = cells(K, ["family", "n", "con"], "p_proj")
for nm, c in [("Liu", cl), ("Kuss", ck)]:
    d = c.fqr - c.proj
    print(f"{nm}: {len(c)} cells; FQ-R higher in {(d > 0).sum()}, equal in {(d == 0).sum()}, lower in {(d < 0).sum()}; "
          f"largest shortfall {d.min():+.3f} (SE {c.se[d.idxmin()]:.3f}); cells below by > 2 SE: {(d < -2 * c.se).sum()}; "
          f"largest gain {d.max():+.3f}")

cols4 = ["#0072B2", "#E69F00", "#009E73", "#CC79A7"]
fig, ax = plt.subplots(1, 2, figsize=(6.6, 3.35))
for a in ax:
    a.plot([0, 1], [0, 1], color="#7F7F7F", lw=0.9, ls="--", zorder=1)
    a.set_xlim(-0.02, 1.02); a.set_ylim(-0.02, 1.02); a.set_aspect("equal")
    a.set_xlabel("power of the projection test")
ax[0].set_ylabel("power of FQ-R")
mk_n = {50: "s", 100: "o", 500: "^"}
lab_l = {"S1": "$x_1^2$, one covariate", "S2": "$x_1^2$, three covariates", "S3": "$x_1x_2$, $x_2$ binary",
         "S4": "$x_1x_2$, both continuous"}
for (s, lab), col in zip(lab_l.items(), cols4):
    for n, m in mk_n.items():
        d = cl[(cl.family == s) & (cl.n == n)]
        ax[0].scatter(d.proj, d.fqr, marker=m, s=26, facecolor=col, edgecolor="white", linewidth=0.6, zorder=3)
lab_k = {"KA_miss": "omitted covariate", "KA_od": "overdispersion", "KA_clog": "complementary log-log"}
mk_m = {"1": "s", "2": "o", "5": "^", "10": "D"}
for (s, lab), col in zip(lab_k.items(), cols4):
    for m_, m in mk_m.items():
        d = ck[(ck.family == s) & (ck.con.astype(str) == m_)]
        ax[1].scatter(d.proj, d.fqr, marker=m, s=[26 if n == 500 else 18 for n in d.n], facecolor=col,
                      edgecolor="white", linewidth=0.6, zorder=3)
ax[0].set_title("(a) Liu et al. designs, 48 cells", loc="left", fontsize=8.5, pad=4)
ax[1].set_title("(b) Kuss designs, 24 cells", loc="left", fontsize=8.5, pad=4)
ax[0].legend([Line2D([], [], ls="", marker="o", color=c, ms=5) for c in cols4] +
             [Line2D([], [], ls="", marker=m, color="#555555", ms=4.5) for m in mk_n.values()],
             list(lab_l.values()) + [f"$n={n}$" for n in mk_n], loc="lower right", fontsize=6.8, frameon=False,
             handletextpad=0.2, labelspacing=0.25, borderaxespad=0.1)
ax[1].legend([Line2D([], [], ls="", marker="o", color=c, ms=5) for c in cols4[:3]] +
             [Line2D([], [], ls="", marker=m, color="#555555", ms=4.5) for m in mk_m.values()],
             list(lab_k.values()) + [f"$m={m}$" for m in mk_m], loc="lower right", fontsize=6.8, frameon=False,
             handletextpad=0.2, labelspacing=0.25, borderaxespad=0.1)
fig.tight_layout(w_pad=2.0)
fig.savefig(os.path.join(FIG, "fig_cells.pdf"))
print("saved fig_cells.pdf")
