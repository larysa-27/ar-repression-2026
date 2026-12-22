#!/usr/bin/env python3
"""Figure 5 panels B, D and E - log2(fold change) heatmaps after DHT for
4 hours (RI) and 24 hours (RII).

  B  upstream regulators of the drug/hormone biotransformation pathway
     (RELA removed at LP's request)
  D  Phase I genes of the pathway
  E  Phase II genes of the pathway

Gene lists for D and E were read off the published panels, which are embedded
as images in AR_repression_figures_09.18.2026.pptx (slide 17, image161/162).

Values come from the DESeq2 results also used for Fig. 5A:
  RI  (4 h)  VCaP-D_Enza_vs_VCaP-D_DHT.deseq.csv
  RII (24 h) VCaPD_vs_VCaPD_E.deseq.csv
Positive log2FoldChange means the gene rises with androgen in both.

COLUMN ORDER - please read. Pixel sampling of the published D and E panels
shows their RI column carrying the 24-hour values and RII the 4-hour values,
i.e. reversed relative to the labels (clearest at UGT2B4, positive only at 24 h,
yet pink in the published RI column; and UGT2B17, -5.59 at 24 h, saturated in
the published RI column). Panel B is not affected - its RI really is 4 h.
These are plotted with RI = 4 h throughout, matching the data and panel B, so
D and E will NOT match the published panels until that is resolved.

Palette: the marine/bone/terracotta diverging ramp already used by
code_release/figures/plot_log2fc_heatmaps.py, in place of raw blue-white-red.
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

# marine/terracotta ends as in plot_log2fc_heatmaps.py, but with a NEUTRAL
# midpoint. That script's cream centre (#F4F1EC) tints near-zero cells warm,
# which reads as a change of direction when it is not.
CMAP = LinearSegmentedColormap.from_list("marine_terracotta",
    ["#0B3D54", "#14688A", "#4E9BB8", "#9CC6D8", "#DCE8EE",
     "#FAFAFA",
     "#F7DFCC", "#E7AE83", "#CE7F4D", "#A9542A", "#75300F"])
INK = "#1f2328"

PANELS = [
    ("B", "Upstream regulators of drug and\nhormone biotransformation\npathway", 2.0,
     ["ELF3", "HNF1A", "HNF4G"]),
    ("D", "Phase I genes of drug and\nhormone biotransformation\npathway", 4.0,
     ["CYP2U1","ALDH1A1","ALDH1A3","CYP1A1","ALDH3A2","ALDH9A1","EPHX1","AKR1C3","ALDH1B1"]),
    ("E", "Phase II genes of drug and\nhormone biotransformation\npathway", 4.0,
     ["NAT1","UGT2B17","UGT2B15","UGT2B7","UGT2B4","SULT6B1","NAT9","NAT14","UGT3A2",
      "NAT6","NAT16","NAT8L","UGT2B10","NAT10","SULT1A1","SULT4A1","UGT8"]),
]

vals = {}
for col, path in SRC.items():
    vals[col] = {r["id"]: float(r["log2FoldChange"])
                 for r in csv.DictReader(open(path))
                 if r["log2FoldChange"] not in ("", "NA")}

for key, title, vlim, genes in PANELS:
    M = np.array([[vals["RI"][g], vals["RII"][g]] for g in genes])
    Z = linkage(M, method="complete", metric="euclidean")  # pheatmap default
    order = dendrogram(Z, no_plot=True)["leaves"]
    n = len(genes)

    # layout in inches, measured from the bottom, then converted to fractions
    BOT, CELL, KEY_GAP, KEY_H, TITLE_GAP = 0.42, 0.26, 0.34, 0.13, 0.30
    hm_in = CELL * n
    key_in = BOT + hm_in + KEY_GAP
    title_in = key_in + KEY_H + TITLE_GAP
    h = title_in + 0.82
    W = 4.5
    fig = plt.figure(figsize=(W, h), facecolor="white")
    f = lambda inch: inch / h

    fig.text(0.54, f(title_in + 0.74), title, ha="center", va="top", fontsize=13,
             fontweight="bold", color=INK, linespacing=1.3)

    fig.text(0.305, f(key_in + KEY_H + 0.045), "Log2(Fold Change)", ha="center",
             va="bottom", fontsize=9.5, fontweight="bold", color=INK)
    axc = fig.add_axes([0.17, f(key_in), 0.27, f(KEY_H)])
    axc.imshow(np.linspace(-vlim, vlim, 256)[None, :], cmap=CMAP,
               norm=Normalize(-vlim, vlim), aspect="auto")
    axc.set_xticks(np.linspace(0, 255, 5))
    axc.set_xticklabels([f"{v:g}" for v in np.linspace(-vlim, vlim, 5)],
                        fontsize=8.5, color=INK)
    axc.set_yticks([]); axc.tick_params(length=2, pad=1.5)
    for sp in axc.spines.values(): sp.set_linewidth(.5); sp.set_color("#999")

    axd = fig.add_axes([0.06, f(BOT), 0.15, f(hm_in)])
    dendrogram(Z, orientation="left", ax=axd, color_threshold=0,
               link_color_func=lambda k: "#9aa0a6", no_labels=True)
    axd.invert_yaxis(); axd.axis("off")

    axh = fig.add_axes([0.23, f(BOT), 0.32, f(hm_in)])
    axh.imshow(M[order], cmap=CMAP, norm=Normalize(-vlim, vlim), aspect="auto")
    axh.set_xticks([0, 1]); axh.set_xticklabels(["RI", "RII"], fontsize=11.5,
                                                fontweight="bold", color=INK)
    axh.set_yticks(range(n))
    axh.set_yticklabels([genes[i] for i in order], fontsize=10.5,
                        fontweight="bold", color=INK)
    axh.yaxis.tick_right(); axh.tick_params(length=0, pad=5)
    axh.set_xticks(np.arange(-.5, 2, 1), minor=True)
    axh.set_yticks(np.arange(-.5, n, 1), minor=True)
    axh.grid(which="minor", color="white", lw=1.1)
    for sp in axh.spines.values(): sp.set_visible(False)

    out = f"Fig5{key}_heatmap.pdf"
    for ext in ("pdf", "png"):
        fig.savefig(f"Fig5{key}_heatmap.{ext}", dpi=300, facecolor="white")
    plt.close(fig)
    print(f"  panel {key}: {n} genes -> Fig5{key}_heatmap.pdf")
