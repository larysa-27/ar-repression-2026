#!/usr/bin/env python3
"""p300 density at H3K27Ac regions with (AR+) vs without (AR-) AR binding.

One panel per comparison; boxes grouped by treatment, AR+ filled / AR- hatched.
Brackets: AR+ vs AR- within each treatment (Mann-Whitney).
"""
import csv
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy import stats
from matplotlib.patches import Patch

ROOT = Path(__file__).resolve().parents[2]
MAT = ROOT / "BAM_liquidator_matrices"
OUT = ROOT / "stats" / "region_distribution_plots"; OUT.mkdir(parents=True, exist_ok=True)
CONDS = ["DMSO", "Enz", "DHT"]
COL = {"DMSO": "#595959", "Enz": "#FF6699", "DHT": "#4FA3A0"}
INK = "#000000"; BOLD = "bold"; SURFACE = "#ffffff"
rng = np.random.default_rng(0)

def load(s):
    rows = list(csv.DictReader(open(MAT / f"{s}_normalized_counts.tsv"), delimiter="\t"))
    return {c: np.array([np.mean([float(r[k]) for k in rows[0] if f"_p300_{c}_" in k]) for r in rows])
            for c in CONDS}

def star(p): return "****" if p<1e-4 else "***" if p<1e-3 else "**" if p<1e-2 else "*" if p<0.05 else "ns"

PAIRS = [("Rstrict_withAR_6h_w1kb","Rstrict_noAR_6h_w1kb","AR-repressed regions, 6 h"),
         ("Rstrict_withAR_24h_w1kb","Rstrict_noAR_24h_w1kb","AR-repressed regions, 24 h"),
         ("Astrict_withAR_6h_w1kb","Astrict_noAR_6h_w1kb","AR-activated regions, 6 h"),
         ("Astrict_withAR_24h_w1kb","Astrict_noAR_24h_w1kb","AR-activated regions, 24 h")]

fig, axes = plt.subplots(2, 2, figsize=(11.5, 8.6), facecolor=SURFACE)
for ax, (a, b, title) in zip(axes.ravel(), PAIRS):
    da, db = load(a), load(b)
    xs, data, colors, hatches = [], [], [], []
    for i, c in enumerate(CONDS):
        for j, d in enumerate((da, db)):
            xs.append(i * 2.6 + j * 0.95); data.append(np.maximum(d[c], 1e-4))
            colors.append(COL[c]); hatches.append("" if j == 0 else "///")
    for x, vals, col, hat in zip(xs, data, colors, hatches):
        sub = rng.choice(vals, size=min(800, len(vals)), replace=False)
        ax.scatter(rng.normal(x, 0.11, len(sub)), sub, s=2.2, color=col, alpha=0.18,
                   linewidths=0, zorder=1)
        bp = ax.boxplot([vals], positions=[x], widths=0.62, showfliers=False, patch_artist=True,
                        medianprops=dict(color=INK, linewidth=1.6), zorder=3,
                        whiskerprops=dict(color="#555", linewidth=1), capprops=dict(color="#555", linewidth=1))
        for patch in bp["boxes"]:
            patch.set_facecolor(col); patch.set_alpha(0.75); patch.set_edgecolor("#333"); patch.set_hatch(hat)
    ax.set_yscale("log")
    top = max(np.percentile(v, 99.5) for v in data)
    ax.set_ylim(1e-3, top * 4.5)
    for i, c in enumerate(CONDS):      # AR+ vs AR- bracket per condition
        p = stats.mannwhitneyu(da[c], db[c], alternative="two-sided").pvalue
        x1, x2 = i * 2.6, i * 2.6 + 0.95
        y = top * 1.45
        ax.plot([x1, x1, x2, x2], [y, y*1.25, y*1.25, y], color=INK, lw=1.1, zorder=5)
        ax.text((x1+x2)/2, y*1.35, star(p), ha="center", va="bottom", fontsize=12,
                fontweight=BOLD, color=INK, zorder=5)
    ax.set_xticks([i*2.6 + 0.47 for i in range(3)])
    ax.set_xticklabels(CONDS, fontsize=13, fontweight=BOLD, color=INK)
    ax.tick_params(axis="y", labelsize=10)
    for t in ax.get_yticklabels(): t.set_fontweight(BOLD)
    ax.set_ylabel("p300 signal (log$_{10}$)", fontsize=12, fontweight=BOLD, color=INK)
    na, nb = len(da["DMSO"]), len(db["DMSO"])
    ax.set_title(f"{title}\nAR+ n = {na:,}   AR− n = {nb:,}", fontsize=12.5, fontweight=BOLD, color=INK)
    for sp in ("top","right"): ax.spines[sp].set_visible(False)

handles = [Patch(facecolor="#9a9a9a", edgecolor="#333", label="AR-bound (AR+)"),
           Patch(facecolor="#9a9a9a", edgecolor="#333", hatch="///", label="no AR (AR−)")]
fig.legend(handles=handles, loc="lower center", ncol=2, frameon=False, fontsize=12,
           bbox_to_anchor=(0.5, -0.01), prop={"weight":"bold","size":12})
fig.tight_layout(rect=(0,0.045,1,1))
fig.savefig(OUT/"p300_strict_levels_boxplots_w1kb.png", dpi=300, facecolor=SURFACE)
fig.savefig(OUT/"p300_strict_levels_boxplots_w1kb.pdf", facecolor=SURFACE)
print("wrote", OUT/"p300_strict_levels_boxplots_w1kb.png")
