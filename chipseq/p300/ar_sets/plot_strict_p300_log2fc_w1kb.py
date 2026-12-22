#!/usr/bin/env python3
"""Per-region p300 change with DHT at AR-bound vs non-AR regions (strict sets)."""
import csv
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy import stats

ROOT = Path(__file__).resolve().parents[2]
MAT = ROOT / "BAM_liquidator_matrices"
OUT = ROOT / "stats" / "region_distribution_plots"
CONDS = ["DMSO", "Enz", "DHT"]; EPS = 1e-4
INK = "#000000"; BOLD = "bold"; SURFACE = "#ffffff"
AR_POS = "#4FA3A0"; AR_NEG = "#B0B0B0"
rng = np.random.default_rng(0)

def load(s):
    rows = list(csv.DictReader(open(MAT / f"{s}_normalized_counts.tsv"), delimiter="\t"))
    return {c: np.array([np.mean([float(r[k]) for k in rows[0] if f"_p300_{c}_" in k]) for r in rows])
            for c in CONDS}
def star(p): return "****" if p<1e-4 else "***" if p<1e-3 else "**" if p<1e-2 else "*" if p<0.05 else "ns"

PAIRS = [("Rstrict_withAR_6h_w1kb","Rstrict_noAR_6h_w1kb","AR-repressed, 6 h"),
         ("Rstrict_withAR_24h_w1kb","Rstrict_noAR_24h_w1kb","AR-repressed, 24 h"),
         ("Astrict_withAR_6h_w1kb","Astrict_noAR_6h_w1kb","AR-activated, 6 h"),
         ("Astrict_withAR_24h_w1kb","Astrict_noAR_24h_w1kb","AR-activated, 24 h")]

fig, axes = plt.subplots(1, 4, figsize=(13.5, 4.9), facecolor=SURFACE)
for ax, (a, b, title) in zip(axes, PAIRS):
    vals, labels, cols = [], [], []
    for name, col in ((a, AR_POS), (b, AR_NEG)):
        d = load(name)
        keep = (d["DMSO"] > EPS) & (d["DHT"] > EPS)
        vals.append(np.log2((d["DHT"][keep] + EPS) / (d["DMSO"][keep] + EPS)))
        labels.append(f"AR+\nn={keep.sum():,}" if name == a else f"AR−\nn={keep.sum():,}")
        cols.append(col)
    for i, (v, col) in enumerate(zip(vals, cols)):
        sub = rng.choice(v, size=min(600, len(v)), replace=False)
        ax.scatter(rng.normal(i, 0.07, len(sub)), sub, s=3, color=col, alpha=0.25, linewidths=0, zorder=1)
        bp = ax.boxplot([v], positions=[i], widths=0.5, showfliers=False, patch_artist=True, zorder=3,
                        medianprops=dict(color=INK, linewidth=2),
                        whiskerprops=dict(color="#555"), capprops=dict(color="#555"))
        bp["boxes"][0].set_facecolor(col); bp["boxes"][0].set_alpha(0.8); bp["boxes"][0].set_edgecolor("#333")
    ax.axhline(0, color="#888", lw=1, ls="--", zorder=2)
    p = stats.mannwhitneyu(vals[0], vals[1], alternative="two-sided").pvalue
    ymax = max(np.percentile(v, 97) for v in vals); ymin = min(np.percentile(v, 3) for v in vals)
    pad = (ymax - ymin) * 0.18
    ax.plot([0, 0, 1, 1], [ymax+pad*0.5, ymax+pad, ymax+pad, ymax+pad*0.5], color=INK, lw=1.2)
    ax.text(0.5, ymax+pad*1.1, star(p), ha="center", va="bottom", fontsize=13, fontweight=BOLD, color=INK)
    ax.set_ylim(ymin-pad, ymax+pad*2.4)
    ax.set_xticks([0, 1]); ax.set_xticklabels(labels, fontsize=11, fontweight=BOLD, color=INK)
    ax.set_title(title, fontsize=12.5, fontweight=BOLD, color=INK)
    for t in ax.get_yticklabels(): t.set_fontweight(BOLD)
    for sp in ("top","right"): ax.spines[sp].set_visible(False)
    for i, v in enumerate(vals):
        ax.text(i, ymin-pad*0.75, f"{2**np.median(v):.2f}x", ha="center", fontsize=10.5,
                fontweight=BOLD, color=INK)
axes[0].set_ylabel("p300 log$_2$(DHT / DMSO)", fontsize=12.5, fontweight=BOLD, color=INK)
fig.tight_layout()
fig.savefig(OUT/"p300_strict_log2FC_w1kb.png", dpi=300, facecolor=SURFACE)
fig.savefig(OUT/"p300_strict_log2FC_w1kb.pdf", facecolor=SURFACE)
print("wrote", OUT/"p300_strict_log2FC_w1kb.png")
