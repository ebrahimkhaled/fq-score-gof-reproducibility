"""Figure 1 of the paper: standardized FQ components t_k for the burn study (all 17) and the NHANES
study (the 12 largest of 132), from results/real_data/components_all.csv (code/real_data/components_all.R).
Vector PDF."""
import os
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))  # archive root
D = pd.read_csv(os.path.join(HERE, "results", "real_data", "components_all.csv"))
OUT = os.path.join(HERE, "results", "figures", "fig_components.pdf")

names = {"age": "age", "tbsa": "burn area", "inh_inj": "inhalation", "flame": "flame", "race": "race",
         "gender": "sex", "sysbp": "systolic BP", "dbp": "diastolic BP", "tchol": "cholesterol",
         "sedmin": "sedentary time", "hdl": "HDL", "modrecexr": "moderate exercise",
         "vigrecexr": "vigorous exercise", "modwrk": "moderate work",
         "marstat_Never.Married": "never married", "marstat_Divorced": "divorced",
         "marstat_Widowed": "widowed"}


def label(term):
    if term.endswith("^2"):
        return names.get(term[:-2], term[:-2]) + "$^2$"
    return r" $\times$ ".join(names.get(p, p) for p in term.split(" x "))


plt.rcParams.update({"font.size": 9, "font.family": "serif", "axes.spines.top": False,
                     "axes.spines.right": False, "axes.spines.left": False})
fig, ax = plt.subplots(1, 2, figsize=(6.6, 3.5))
panels = [("burn1000", 17, "(a) Burn study, all 17", (-4.6, 3.2)),
          ("nhanes", 12, "(b) NHANES, largest 12 of 132", (-8.3, 3.6))]
for a, (s, k, tag, lim) in zip(ax, panels):
    d = D[D.set == s].copy()
    d = d.reindex(d.z.abs().sort_values(ascending=False).index).head(k).iloc[::-1]
    y = range(len(d))
    lead = d.z.abs() >= d.z.abs().nlargest(3 if s == "nhanes" else 2).min()
    a.axvspan(-1.96, 1.96, color="#EDEDED", zorder=0, lw=0)
    a.axvline(0, color="#7F7F7F", lw=0.8, zorder=1)
    a.hlines(list(y), 0, d.z, color=["#000000" if l else "#9A9A9A" for l in lead], lw=1.4, zorder=2)
    a.scatter(d.z, list(y), s=[34 if l else 18 for l in lead], zorder=3,
              c=["#000000" if l else "#FFFFFF" for l in lead], edgecolors=["#000000" if l else "#7F7F7F" for l in lead],
              linewidths=1.0)
    for yy, z, l in zip(y, d.z, lead):
        if l:
            a.text(0.2 if z < 0 else -0.2, yy, f"{z:.2f}".replace("-", "−"), va="center",
                   ha="left" if z < 0 else "right", fontsize=7.5)
    a.set_yticks(list(y), [label(t) for t in d.term], fontsize=7.5)
    a.tick_params(axis="y", length=0)
    a.set_xlim(*lim)
    a.set_xlabel("standardized component $t_k$")
    a.set_title(tag, loc="right", fontsize=8.5, pad=4)
fig.tight_layout(w_pad=1.5)
os.makedirs(os.path.dirname(OUT), exist_ok=True)
fig.savefig(OUT)
print("saved", OUT)
