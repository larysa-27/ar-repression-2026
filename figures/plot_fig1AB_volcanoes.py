#!/usr/bin/env python3
"""Figure 1A and 1B - whole-transcriptome volcano plots of DHT-induced
expression change in VCaP.

  A  DHT 4 h   (Enz 72 h + DHT 4 h vs Enz 72 h + Enz 4 h)
  B  DHT 24 h  (Enz 24 h + DHT 24 h vs Enz 24 h + Enz 24 h)

Source files, the same DESeq2 results used elsewhere in the paper:
  4 h   VCaP-D_Enza_vs_VCaP-D_DHT.deseq.csv   16,439 genes
  24 h  VCaPD_vs_VCaPD_E.deseq.csv            16,954 genes
Positive log2FoldChange means the gene rises with androgen.

Cutoffs from the EnhancedVolcano call in
~/Documents/Enrichment_AR_H3K27Ac/AR_repressed_08012025.Rmd:
pCutoff = 0.05, FCcutoff = 0.584. Those reproduce the Figure 1C/D counts
exactly - UP 555 / 528 / 1,276 and DOWN 616 / 508 / 1,641 - which is the check
that the files and thresholds are right. (log2(1.5) = 0.58496 misses a few.)

Colours are drawn from the same marine/terracotta family as the Figure 5
heatmaps, rather than EnhancedVolcano's default grey/green/blue/red. The
significant points are additionally split by direction - marine for down,
terracotta for up - which the default key does not do. That makes the legend
five entries instead of four; set SPLIT_BY_DIRECTION = False to go back to the
published four-category key in these colours.

EnhancedVolcano places labels with ggrepel; matplotlib has no equivalent and
adjustText is not installed, so repel() is a small force-based placement -
labels start offset from their point, repel each other until they stop
overlapping, and a thin connector is drawn back to the point.
"""
import csv, math
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

DATA = "${PROJECT_ROOT}/AR_direct_vs_AR_indirect_Repression/data"
LFC, ALPHA = 0.584, 0.05
SPLIT_BY_DIRECTION = True
C_NS   = "#CBD0D4"    # cool grey
C_FC   = "#E3C07C"    # soft amber - fold change only
C_P    = "#9CC6D8"    # pale marine - p-value only
C_DOWN = "#14688A"    # marine      - significant, down
C_UP   = "#B5552B"    # terracotta  - significant, up
C_BOTH = "#B5552B"

PANELS = [
    ("A", "RNA-seq VCaP DHT 4h", "Enz 72h + DHT 4h vs\nEnz 72h + Enz 4h",
     f"{DATA}/VCaP-D_Enza_vs_VCaP-D_DHT.deseq.csv",
     ["FKBP5", "AR", "KLK3", "UGT2B15", "DEPTOR"]),
    ("B", "RNA-seq VCaP DHT 24h", "Enz 24h + DHT 24h vs\nEnz 24h + Enz 24h",
     f"{DATA}/VCaPD_vs_VCaPD_E.deseq.csv",
     ["FKBP5", "AR", "KLK3", "UGT2B15", "DEPTOR"]),
]

def load(path):
    g, x, y, tot = [], [], [], 0
    for r in csv.DictReader(open(path)):
        tot += 1
        try:
            l = float(r["log2FoldChange"]); q = float(r["padj"])
        except (ValueError, TypeError):
            continue
        g.append(r["id"]); x.append(l); y.append(-math.log10(max(q, 1e-300)))
    return g, np.array(x), np.array(y), tot

def repel(ax, fig, texts, pts, n_iter=400):
    fig.canvas.draw(); rend = fig.canvas.get_renderer()
    inv = ax.transData.inverted()
    def box(t):
        b = t.get_window_extent(rend)
        (x0, y0), (x1, y1) = inv.transform([[b.x0, b.y0], [b.x1, b.y1]])
        return np.array([x0, y0, x1, y1])
    xr = np.diff(ax.get_xlim())[0]; yr = np.diff(ax.get_ylim())[0]
    for _ in range(n_iter):
        boxes = [box(t) for t in texts]; moved = False
        for i in range(len(texts)):
            dx = dy = 0.0
            for j in range(len(texts)):
                if i == j: continue
                a, b = boxes[i], boxes[j]
                ox = min(a[2], b[2]) - max(a[0], b[0])
                oy = min(a[3], b[3]) - max(a[1], b[1])
                if ox > 0 and oy > 0:
                    moved = True
                    cx = (a[0]+a[2])/2 - (b[0]+b[2])/2
                    cy = (a[1]+a[3])/2 - (b[1]+b[3])/2
                    dx += math.copysign(ox*.70, cx if cx else 1)
                    dy += math.copysign(oy*.70, cy if cy else 1)
            px, py = pts[i]; a = boxes[i]
            if a[0] < px < a[2] and a[1] < py < a[3]:
                dy += (a[3]-a[1])*.6; moved = True
            if dx or dy:
                xx, yy = texts[i].get_position()
                texts[i].set_position((xx + dx*.9, yy + dy*.9))
        if not moved: break
        fig.canvas.draw()
    x0, x1 = ax.get_xlim(); y0, y1 = ax.get_ylim()
    for t, (px, py) in zip(texts, pts):
        tx, ty = t.get_position()
        tx = min(max(tx, x0 + xr*.03), x1 - xr*.03)
        ty = min(max(ty, y0 + yr*.03), y1 - yr*.03)
        t.set_position((tx, ty))
        ax.annotate("", xy=(px, py), xytext=(tx, ty), zorder=6,
                    arrowprops=dict(arrowstyle="-", color="black", lw=.8,
                                    shrinkA=2, shrinkB=2))

fig, axes = plt.subplots(1, 2, figsize=(11.2, 5.6), facecolor="white")
for ax, (key, head, sub, path, labels) in zip(axes, PANELS):
    genes, x, y, tot = load(path)
    p_ok = y > -math.log10(ALPHA); f_ok = np.abs(x) > LFC
    base = [(~p_ok & ~f_ok, C_NS, "NS"), (~p_ok & f_ok, C_FC, "Log$_2$ FC"),
            (p_ok & ~f_ok, C_P, "p-value")]
    if SPLIT_BY_DIRECTION:
        groups = base + [(p_ok & f_ok & (x < 0), C_DOWN, "p-value and Log$_2$ FC, down"),
                         (p_ok & f_ok & (x > 0), C_UP,   "p-value and Log$_2$ FC, up")]
    else:
        groups = base + [(p_ok & f_ok, C_BOTH, "p-value and Log$_2$ FC")]
    for m, c, _ in groups:
        ax.scatter(x[m], y[m], s=9, color=c, alpha=.8, linewidths=0, zorder=1)
    for v in (-LFC, LFC):
        ax.axvline(v, color="black", lw=.8, ls=(0, (4, 4)), zorder=3)
    ax.axhline(-math.log10(ALPHA), color="black", lw=.8, ls=(0, (4, 4)), zorder=3)

    yl = y.max()*1.30
    xm = max(abs(x))*1.08
    ax.set_xlim(-xm, xm); ax.set_ylim(-yl*.04, yl)
    up = int(np.sum(p_ok & (x > LFC))); dn = int(np.sum(p_ok & (x < -LFC)))

    idx = {g: i for i, g in enumerate(genes)}
    texts, pts = [], []
    for name in labels:
        if name not in idx:
            print(f"  !! {key}: {name} not found"); continue
        i = idx[name]
        texts.append(ax.text(x[i], y[i] + yl*.06, name, fontsize=13,
                             fontweight="bold", color="black", ha="center",
                             va="bottom", zorder=7))
        pts.append((x[i], y[i]))
    repel(ax, fig, texts, pts)

    ax.set_title(f"{head}\n{sub}", fontsize=15, fontweight="bold", color="black", pad=14)
    ax.text(.02, 1.008, "EnhancedVolcano", transform=ax.transAxes,
            fontsize=11, style="italic", color="black")
    ax.set_xlabel("Log$_2$ fold change", fontsize=16, fontweight="bold")
    ax.set_ylabel("$-$Log$_{10}$ $P$", fontsize=16, fontweight="bold")
    ax.tick_params(labelsize=14)
    for tl in ax.get_xticklabels() + ax.get_yticklabels(): tl.set_fontweight("bold")
    ax.text(1.0, -.275, f"total = {tot:,} variables", transform=ax.transAxes,
            ha="right", fontsize=11, fontweight="bold", color="black")
    for s in ("top", "right"): ax.spines[s].set_visible(False)
    print(f"  {key}: total={tot:6}  up={up:5}  down={dn:5}  labels={len(texts)}")

handles = [Line2D([], [], marker="o", ls="", ms=7, color=c, label=l)
           for _, c, l in groups]
fig.legend(handles=handles, loc="lower center", ncol=len(handles), frameon=False,
           bbox_to_anchor=(.5, .004), prop={"weight": "bold", "size": 12})
fig.tight_layout(rect=(0, .105, 1, 1), w_pad=3.2)
for ext in ("pdf", "png"):
    fig.savefig(f"Fig1AB_volcanoes.{ext}", dpi=300, facecolor="white")
print("wrote Fig1AB_volcanoes.pdf / .png")
