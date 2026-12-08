"""Figure 1 of the paper: power on the Liu et al. (2024) designs by n, and on the Kuss (2002) designs by
replication m, from the stored P8 tables (results/p8/P8_L_POWER.csv, P8_K_POWER.csv). Vector PDF."""
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

import os
HERE = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))  # archive root
P8 = os.path.join(HERE, "results", "p8")
OUT = os.path.join(HERE, "results", "figures", "fig_power.pdf")
L = pd.read_csv(f"{P8}/P8_L_POWER.csv", index_col=0)
K = pd.read_csv(f"{P8}/P8_K_POWER.csv", index_col=0)

# Okabe-Ito colours; FQ-R is the only solid heavy line
style = {
    "FQ-R":      dict(color="#000000", lw=2.4, marker="o", ls="-"),
    "FQ":        dict(color="#0072B2", lw=1.6, marker="s", ls="--"),
    "Projection": dict(color="#E69F00", lw=1.4, marker="^", ls="-"),
    "le Cessie": dict(color="#009E73", lw=1.4, marker="v", ls="-"),
    "Stukel":    dict(color="#CC79A7", lw=1.4, marker="D", ls="-"),
    "McCullagh": dict(color="#56B4E9", lw=1.4, marker="P", ls="-"),
    "Hosmer-Lemeshow": dict(color="#D55E00", lw=1.4, marker="X", ls="-"),
}
liu_arms = {"FQ-R": "RA-FQ-n", "Projection": "PROJ-s", "le Cessie": "le Cessie", "Stukel": "Stukel", "Hosmer-Lemeshow": "HL"}
kuss_arms = {"FQ-R": "RA-FQ-n", "FQ": "FQ-chi2", "McCullagh": "McCullagh", "Projection": "PROJ", "Stukel": "Stukel",
             "Hosmer-Lemeshow": "HL"}

plt.rcParams.update({"font.size": 9, "font.family": "serif", "axes.spines.top": False, "axes.spines.right": False})
fig, ax = plt.subplots(1, 2, figsize=(6.6, 2.9))

ns = [50, 100, 500]
for lab, arm in liu_arms.items():
    ax[0].plot(range(3), [L.loc[arm, f"n = {n}"] for n in ns], label=lab, ms=4, **style[lab])
ax[0].set_xticks(range(3), [str(n) for n in ns])
ax[0].set_xlabel("sample size $n$")
ax[0].set_ylabel("power at $\\alpha = 0.05$")
ax[0].set_ylim(0.2, 1.0)
ax[0].text(0.02, 0.97, "(a) Liu et al. designs", transform=ax[0].transAxes, va="top", fontsize=8.5)

ms_ = [1, 2, 5, 10]
for lab, arm in kuss_arms.items():
    ax[1].plot(range(4), [K.loc[arm, f"m = {m}"] for m in ms_], label=lab, ms=4, **style[lab])
ax[1].set_xticks(range(4), [str(m) for m in ms_])
ax[1].set_xlabel("observations per covariate pattern $m$")
ax[1].set_ylim(0.0, 0.5)
ax[1].text(0.02, 0.97, "(b) Kuss designs", transform=ax[1].transAxes, va="top", fontsize=8.5)

h, l = [], []
for a in ax:
    for hh, ll in zip(*a.get_legend_handles_labels()):
        if ll not in l:
            h.append(hh); l.append(ll)
fig.legend(h, l, loc="lower center", ncol=7, frameon=False, fontsize=7.5, handlelength=2.2, columnspacing=1.0)
fig.tight_layout(rect=(0, 0.1, 1, 1))
import os
os.makedirs(os.path.dirname(OUT), exist_ok=True)
fig.savefig(OUT)
print("saved", OUT)
