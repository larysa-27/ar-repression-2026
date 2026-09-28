#!/usr/bin/env python3
"""Hallmark enrichment scatter for the 207 CS Enz-specific genes."""
import csv, math
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

SRC = Path("${PROJECT_ROOT}/9DK3P7_results/MSigDB_Hallmark_2020_table_207genes_Enz_specific.txt")
OUT = Path("${PROJECT_ROOT}/plots_ARD"); OUT.mkdir(exist_ok=True)
N_LABEL = 10
SURFACE="#ffffff"; INK="#000000"; INK2="#52514e"; GRID="#e4e3df"; SIG="#2a78d6"; NS="#9b9a94"

rows=[]
for r in csv.DictReader(open(SRC), delimiter="\t"):
    a,b=r["Overlap"].split("/")
    rows.append(dict(term={"Pperoxisome":"Peroxisome"}.get(r["Term"].strip(), r["Term"].strip()), k=int(a), n=int(b), p=float(r["P-value"]),
                     q=float(r["Adjusted P-value"]), orr=float(r["Odds Ratio"])))
rows.sort(key=lambda d: d["p"])
for d in rows: d["y"]=-math.log10(d["p"])

fig, ax = plt.subplots(figsize=(9.4, 5.6), facecolor=SURFACE)
ax.set_facecolor(SURFACE)
for s in ("top","right"): ax.spines[s].set_visible(False)
for s in ("left","bottom"): ax.spines[s].set_color(GRID)
ax.grid(True, color=GRID, lw=0.8); ax.set_axisbelow(True)

for d in rows:
    sig=d["q"]<0.05
    ax.scatter(d["orr"], d["y"], s=26+13*d["k"], color=SIG if sig else NS,
               alpha=0.95 if sig else 0.7, edgecolor=SURFACE, linewidth=1.6, zorder=3)

XMAX=37; ax.set_xlim(0, XMAX); ax.set_ylim(-0.4, 15)
ax.set_xticks([0,5,10,15,20,25])
# label only the FDR-significant terms
LEFT={"Pperoxisome","Peroxisome","Cholesterol Homeostasis"}
for d in [r for r in rows if r["q"]<0.05]:
    left = d["term"] in LEFT
    ax.annotate(d["term"], (d["orr"], d["y"]),
                xytext=(d["orr"]-0.9 if left else d["orr"]+0.9, d["y"]),
                fontsize=17, fontweight="bold", color=INK, va="center", ha="right" if left else "left", zorder=5)
ax.set_xlabel("Odds ratio", fontsize=16, fontweight="bold", color=INK)
ax.set_ylabel("$-\\log_{10}$(p-value)", fontsize=16, fontweight="bold", color=INK)
ax.set_title("Hallmark enrichment 207 Enz-specific genes",
             fontsize=14, color=INK, fontweight="bold", loc="left", pad=12)
ax.tick_params(colors=INK, labelsize=14)
for t in ax.get_xticklabels()+ax.get_yticklabels(): t.set_fontweight("bold")
handles=[Line2D([],[],marker="o",ls="",markersize=9,markerfacecolor=SIG,markeredgecolor=SURFACE,label="q < 0.05"),
         Line2D([],[],marker="o",ls="",markersize=9,markerfacecolor=NS,markeredgecolor=SURFACE,label="q ≥ 0.05"),
         Line2D([],[],marker="o",ls="",markersize=6,markerfacecolor=INK2,markeredgecolor=SURFACE,label="point size = genes in overlap")]
leg=ax.legend(handles=handles, frameon=False, fontsize=16, labelcolor="#000000",
          loc="lower right", bbox_to_anchor=(1.0, -0.01), handletextpad=0.6, labelspacing=0.55)
for t in leg.get_texts():
    t.set_color("#000000"); t.set_fontweight("bold")
fig.tight_layout()
fig.savefig(OUT/"Hallmark_207_Enz_specific_scatter.png", dpi=300, facecolor=SURFACE)
fig.savefig(OUT/"Hallmark_207_Enz_specific_scatter.pdf", facecolor=SURFACE)
print("saved")
