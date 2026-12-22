#!/usr/bin/env python3
"""Figure 5B - log2(fold change) of upstream regulators of the drug/hormone
biotransformation pathway, after DHT for 4 h (RI) and 24 h (RII).

RELA removed at LP's request; ELF3, HNF1A and HNF4G retained.

Values come from the same DESeq2 results used for Figure 5D/E:
  4 h  : VCaP-D_Enza_vs_VCaP-D_DHT.deseq.csv
  24 h : VCaPD_vs_VCaPD_E.deseq.csv
In both, a positive log2FoldChange means the gene rises with androgen.

The original panel's plotting code is not in the project, so this reproduces
its appearance rather than its exact call: blue-white-red diverging scale with
the colour limits fixed at -2 to +2 as in the published panel, row dendrogram
on the left, RI and RII as columns. Fixing the limits keeps the panel
comparable with 5D and 5E; without that, dropping RELA (the only positive
value) would rescale the colour map.
"""
import csv, os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, Normalize
from scipy.cluster.hierarchy import linkage, dendrogram

DATA = "${PROJECT_ROOT}/AR_direct_vs_AR_indirect_Repression/data"
SRC = {"RI": f"{DATA}/VCaP-D_Enza_vs_VCaP-D_DHT.deseq.csv",
       "RII": f"{DATA}/VCaPD_vs_VCaPD_E.deseq.csv"}
GENES = ["ELF3", "HNF1A", "HNF4G"]
VLIM = 2.0

vals = {}
for col, path in SRC.items():
    vals[col] = {r["id"]: float(r["log2FoldChange"])
                 for r in csv.DictReader(open(path))
                 if r["id"] in GENES and r["log2FoldChange"] not in ("", "NA")}
M = np.array([[vals["RI"][g], vals["RII"][g]] for g in GENES])
for g, row in zip(GENES, M):
    print(f"  {g:7} RI {row[0]:+.3f}   RII {row[1]:+.3f}")

cmap = LinearSegmentedColormap.from_list(
    "bwr_fig5", ["#0000CC", "#4040DD", "#8080EE", "#C0C0F5", "#FFFFFF",
                 "#F7C8C8", "#EE9090", "#DD5858", "#CC0000"])
norm = Normalize(-VLIM, VLIM)

Z = linkage(M, method="average", metric="euclidean")
order = dendrogram(Z, no_plot=True)["leaves"]

plt.rcParams["font.family"] = "DejaVu Sans"

fig = plt.figure(figsize=(4.6, 3.4), facecolor="white")

# panel title, as set above the heatmap in the published figure
fig.text(0.52, 0.985, "Upstream regulators of drug and\nhormone biotransformation\npathway",
         ha="center", va="top", fontsize=13, fontweight="bold", color="black",
         linespacing=1.25)

# colour key: label above a horizontal bar, left of centre
fig.text(0.30, 0.645, "Log2(Fold Change)", ha="center", va="bottom",
         fontsize=10, fontweight="bold", color="black")
axc = fig.add_axes([0.17, 0.585, 0.26, 0.045])
axc.imshow(np.linspace(-VLIM, VLIM, 256)[None, :], cmap=cmap, norm=norm, aspect="auto")
axc.set_xticks(np.linspace(0, 255, 5))
axc.set_xticklabels([f"{v:g}" for v in np.linspace(-VLIM, VLIM, 5)], fontsize=9)
axc.set_yticks([]); axc.tick_params(length=2, pad=1)
for sp in axc.spines.values(): sp.set_linewidth(0.6)

axd = fig.add_axes([0.06, 0.14, 0.16, 0.40])
dendrogram(Z, orientation="left", ax=axd, color_threshold=0,
           link_color_func=lambda k: "#444444", no_labels=True)
axd.invert_yaxis(); axd.axis("off")

axh = fig.add_axes([0.24, 0.14, 0.34, 0.40])
axh.imshow(M[order], cmap=cmap, norm=norm, aspect="auto")
axh.set_xticks([0, 1]); axh.set_xticklabels(["RI", "RII"], fontsize=12)
axh.set_yticks(range(len(order)))
axh.set_yticklabels([GENES[i] for i in order], fontsize=12)
axh.yaxis.tick_right()
axh.tick_params(length=0, pad=4)
for sp in axh.spines.values(): sp.set_visible(False)

for ext in ("pdf", "png"):
    fig.savefig(f"Fig5B_upstream_regulators_noRELA.{ext}", dpi=300, facecolor="white")
print("wrote Fig5B_upstream_regulators_noRELA.pdf / .png")
