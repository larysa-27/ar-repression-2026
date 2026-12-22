#!/usr/bin/env python3
"""Figure 5A - volcano plots of DHT-induced expression change for genes with a
TSS within +/-50 kb of A(I)/R(I) sites (DHT 4 h) or A(II)/R(II) sites (DHT 24 h).

Source: ../ARD_correlations/AR_{activated,repressed}_{6h,24h}_genes_50kb.csv.
Thresholds from the published panel and from the EnhancedVolcano call in
~/Documents/Enrichment_AR_H3K27Ac/AR_repressed_08012025.Rmd:
pCutoff = 0.05, FCcutoff = 0.584 (1.5-fold). These reproduce the published
counts exactly - A(I) 27/252, A(II) 128/447, R(I) 40/14, R(II) 108/54.

Labels and axis ranges were read off the published panels, which are embedded
as images in AR_repression_figures_09.18.2026.pptx (slide 17, image164-167).

EnhancedVolcano places labels with ggrepel and draws connectors. matplotlib has
no equivalent and adjustText is not installed, so repel() below is a small
force-based placement: labels start offset from their point, then repel each
other and the data until they stop overlapping, and a thin connector is drawn
back to the point.
"""
import csv, math
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

SRC = "${PROJECT_ROOT}/ARD_correlations"
LFC, ALPHA, NS = 0.584, 0.05, "#BDBDBD"

PANELS = [
    ("A(I)",  "AR_activated_6h_genes_50kb.csv",  "#CB7BCB", (-5.8, 6.2),  [-4, 0, 4],
     ["TPD52","TMPRSS2","NDRG1","ATP1A1","SOX9","FKBP5","FGD4","ERG"]),
    ("A(II)", "AR_activated_24h_genes_50kb.csv", "#CB7BCB", (-5.5, 8.5),  [-4, 0, 4, 8],
     ["NDRG1","FKBP5","ERG","TMPRSS2","KLK3","ATP1A1","FGD4","TPD52"]),
    ("R(I)",  "AR_repressed_6h_genes_50kb.csv",  "#1A1AE6", (-8.0, 3.0),  [-7.5,-5,-2.5,0,2.5],
     ["TRIB1","NEDD9","ELF3","DAPK1","ZNF385B","UGT2B15","CDH7","POLR2M"]),
    ("R(II)", "AR_repressed_24h_genes_50kb.csv", "#1A1AE6", (-6.5, 6.5),  [-6,-3,0,3,6],
     ["TRIB1","E2F3","ZNF385B","CDH26","POLR2M","DAPK1","ELF3","NEDD9","UGT2B15","UGT2B10"]),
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
    """Push label boxes apart and away from their anchors, then connect."""
    fig.canvas.draw()
    rend = fig.canvas.get_renderer()
    inv = ax.transData.inverted()
    def box(t):
        b = t.get_window_extent(rend)
        (x0, y0), (x1, y1) = inv.transform([[b.x0, b.y0], [b.x1, b.y1]])
        return np.array([x0, y0, x1, y1])
    xr = np.diff(ax.get_xlim())[0]; yr = np.diff(ax.get_ylim())[0]
    for _ in range(n_iter):
        boxes = [box(t) for t in texts]
        moved = False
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
                    dx += math.copysign(ox*0.70, cx if cx else 1)
                    dy += math.copysign(oy*0.70, cy if cy else 1)
            # keep labels above their anchor and off the point itself
            px, py = pts[i]
            a = boxes[i]
            if a[0] < px < a[2] and a[1] < py < a[3]:
                dy += (a[3]-a[1])*0.6; moved = True
            if dx or dy:
                x, y = texts[i].get_position()
                texts[i].set_position((x + dx*0.9, y + dy*0.9))
        if not moved:
            break
        fig.canvas.draw()
    # clamp inside the axes and draw connectors
    x0, x1 = ax.get_xlim(); y0, y1 = ax.get_ylim()
    for t, (px, py) in zip(texts, pts):
        tx, ty = t.get_position()
        tx = min(max(tx, x0 + xr*0.02), x1 - xr*0.02)
        ty = min(max(ty, y0 + yr*0.02), y1 - yr*0.02)
        t.set_position((tx, ty))
        ax.annotate("", xy=(px, py), xytext=(tx, ty), zorder=5,
                    arrowprops=dict(arrowstyle="-", color="black", lw=.8,
                                    shrinkA=2, shrinkB=2))

fig, axes = plt.subplots(2, 2, figsize=(10.0, 9.4), facecolor="white")
for ax, (lab, fn, col, xlim, xticks, labels) in zip(axes.ravel(), PANELS):
    genes, x, y, tot = load(f"{SRC}/{fn}")
    sig = (y > -math.log10(ALPHA)) & (np.abs(x) >= LFC)
    ax.scatter(x[~sig], y[~sig], s=14, color=NS, alpha=.8, linewidths=0, zorder=1)
    ax.scatter(x[sig], y[sig], s=16, color=col, alpha=.8, linewidths=0, zorder=2)
    for v in (-LFC, LFC):
        ax.axvline(v, color="black", lw=.8, ls=(0, (4, 4)), zorder=3)
    ax.axhline(-math.log10(ALPHA), color="black", lw=.8, ls=(0, (4, 4)), zorder=3)

    yl = y.max() * 1.34
    ax.set_xlim(*xlim); ax.set_ylim(-yl*.04, yl)
    ax.set_xticks(xticks)
    down = int(np.sum(sig & (x < 0))); up = int(np.sum(sig & (x > 0)))
    ax.text(xlim[0] + (xlim[1]-xlim[0])*.10, yl*.34, f"N={down}",
            fontsize=16, fontweight="bold", color="black")
    ax.text(xlim[0] + (xlim[1]-xlim[0])*.72, yl*.34, f"N={up}",
            fontsize=16, fontweight="bold", color="black")

    idx = {g: i for i, g in enumerate(genes)}
    texts, pts = [], []
    for name in labels:
        if name not in idx:
            print(f"  !! {lab}: {name} not found"); continue
        i = idx[name]
        texts.append(ax.text(x[i], y[i] + yl*.075, name, fontsize=9.5,
                             fontweight="bold", color="black", ha="center",
                             va="bottom", zorder=6))
        pts.append((x[i], y[i]))
    repel(ax, fig, texts, pts)

    ax.set_title(lab, fontsize=16, fontweight="bold", loc="left", pad=16)
    ax.text(.03, 1.015, "EnhancedVolcano", transform=ax.transAxes,
            fontsize=9.5, style="italic", color="black")
    ax.set_xlabel("Log$_2$ fold change", fontsize=13, fontweight="bold")
    ax.set_ylabel("$-$Log$_{10}$ $P$", fontsize=13, fontweight="bold")
    ax.tick_params(labelsize=12)
    for tl in ax.get_xticklabels() + ax.get_yticklabels():
        tl.set_fontweight("bold")
    ax.text(1.0, -.225, f"total = {tot} variables", transform=ax.transAxes,
            ha="right", fontsize=9.5, color="black", fontweight="bold")
    for s in ("top", "right"): ax.spines[s].set_visible(False)
    print(f"  {lab:6} total={tot:5}  down={down:4}  up={up:4}  labels={len(texts)}")

fig.tight_layout(h_pad=3.4, w_pad=3.4)
for ext in ("pdf", "png"):
    fig.savefig(f"Fig5A_volcanoes.{ext}", dpi=300, facecolor="white")
print("wrote Fig5A_volcanoes.pdf / .png")
