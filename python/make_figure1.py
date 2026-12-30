"""Figure 1, from output/table_S5_annual.csv. Run after run_all.R."""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
from matplotlib.gridspec import GridSpec

root = Path(__file__).resolve().parent.parent
d = pd.read_csv(root / "output" / "table_S5_annual.csv")

plt.rcParams.update({"font.family": ["Times New Roman", "Liberation Serif", "Times"], "axes.linewidth": 0.5, "xtick.major.width": 0.5, "ytick.major.width": 0.5, "pdf.fonttype": 42, "font.size": 10, "axes.spines.top": False,
                     "axes.spines.right": False, "axes.titlesize": 11, "axes.titleweight": "bold",
                     "axes.titlelocation": "left"})
C = {"cold": "#1b6ca8", "bronch": "#c8500a"}
M = {"cold": "o", "bronch": "s"}
L = {"cold": "Cold or URI (J00, J06)", "bronch": "Bronchitis (J20, J40)"}
yrs = list(range(2018, 2025))
fig = plt.figure(figsize=(7.09, 7.4))
gs = GridSpec(2, 2, height_ratios=[1.25, 1], hspace=0.42, wspace=0.32, left=0.1, right=0.985, top=0.96, bottom=0.09)

ax = fig.add_subplot(gs[0, :])
ax.axvspan(2019.5, 2020.5, color="#eeeeee", zorder=0)
ax.text(2020, 2, "2020 excluded from\nperiod comparison", ha="center", va="bottom", fontsize=9, color="#555555")
a = d[d.row == "Acquired a linked antibiotic"]
for g, off in (("bronch", 0.05), ("cold", -0.05)):
    x = a[a.group == g].sort_values("year")
    xs = [int(p) + off for p in x.year]
    e = x.estimate * 100
    ax.errorbar(xs, e, yerr=[e - x.lower * 100, x.upper * 100 - e], color=C[g], marker=M[g], ms=5, lw=1.6,
                capsize=2.5, elinewidth=1, label=L[g])
    for xi, lo, hi, ei in zip(xs, x.lower * 100, x.upper * 100, e):
        if g == "bronch":
            ax.annotate(f"{ei:.0f}", (xi, hi), xytext=(0, 4), textcoords="offset points", ha="center",
                        fontsize=9, color=C[g])
        else:
            ax.annotate(f"{ei:.0f}", (xi, lo), xytext=(0, -11), textcoords="offset points", ha="center",
                        fontsize=9, color=C[g])
ax.set_ylim(0, 90)
ax.set_xticks(yrs)
ax.set_ylabel("Adults acquiring a linked\nsystemic antibiotic, weighted %")
ax.set_title("(a) Antibiotic acquisition among adults with an encounter-linked condition")
ax.legend(frameon=False, loc="upper left", fontsize=9.5, ncol=2)
ax.grid(axis="y", color="#e6e6e6", lw=0.6)
ax.set_axisbelow(True)

ax = fig.add_subplot(gs[1, 0])
v = d[d.row == "Weighted adults (millions)"]
for g in ("cold", "bronch"):
    x = v[v.group == g].sort_values("year")
    e = x.estimate
    ax.errorbar([int(p) for p in x.year], e, yerr=[e - x.lower, x.upper - e], color=C[g], marker=M[g], ms=4,
                lw=1.4, capsize=2, elinewidth=0.9)
ax.set_ylim(0, 7.5)
ax.set_xticks(yrs)
ax.tick_params(axis="x", labelrotation=45)
ax.set_xlabel("Year")
ax.set_ylabel("Weighted adults, millions")
ax.set_title("(b) Adults with an\nencounter-linked condition")
ax.grid(axis="y", color="#e6e6e6", lw=0.6)
ax.set_axisbelow(True)
ax.text(2019.25, 6.3, "Cold or URI", color=C["cold"], fontsize=9)
ax.text(2017.9, 2.3, "Bronchitis", color=C["bronch"], fontsize=9)

ax = fig.add_subplot(gs[1, 1])
m = d[d.row == "Bronchitis person-years coded J20 only"].sort_values("year")
e = m.estimate * 100
ax.errorbar([int(p) for p in m.year], e, yerr=[e - m.lower * 100, m.upper * 100 - e], color="#444444",
            marker="^", ms=5, lw=1.4, capsize=2, elinewidth=0.9)
ax.axvline(2019.75, color="#888888", ls="--", lw=1)
ax.text(2019.85, 69, "Condition pick-list\nintroduced in 2020; some\n2019-file interviews\nalso used it",
        fontsize=8.5, color="#555555", va="top")
ax.set_ylim(0, 70)
ax.set_xticks(yrs)
ax.tick_params(axis="x", labelrotation=45)
ax.set_xlabel("Year")
ax.set_ylabel("Weighted % of bronchitis\nperson-years")
ax.set_title("(c) Bronchitis person-years\ncoded J20 only")
ax.grid(axis="y", color="#e6e6e6", lw=0.6)
ax.set_axisbelow(True)

fig.savefig(root / "output" / "figure1.png", dpi=600, metadata={"Software": None})
fig.savefig(root / "output" / "figure1.pdf")

print("Figure written to output/figure1.png and output/figure1.pdf")
