#!/usr/bin/env python3
"""Fig. S24C: p300 density at AR-repressed H3K27Ac regions (24 h) with (AR+)
versus without (AR-) an AR binding site. Single panel, paper formatting."""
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

da, db = load("Rstrict_withAR_24h"), load("Rstrict_noAR_24h")
fig, ax = plt.subplots(figsize=(5.6, 5.0), facecolor=SURFACE)
xs, data, colors, hatches = [], [], [], []
for i, c in enumerate(CONDS):
    for j, d in enumerate((da, db)):
        xs.append(i * 2.6 + j * 0.95); data.append(np.maximum(d[c], 1e-4))
        colors.append(COL[c]); hatches.append("" if j == 0 else "///")
for x, vals, col, hat in zip(xs, data, colors, hatches):
    sub = rng.choice(vals, size=min(800, len(vals)), replace=False)
    ax.scatter(rng.normal(x, 0.11, len(sub)), sub, s=2.4, color=col, alpha=0.18,
               linewidths=0, zorder=1)
    bp = ax.boxplot([vals], positions=[x], widths=0.62, showfliers=False, patch_artist=True,
                    medianprops=dict(color=INK, linewidth=1.8), zorder=3,
                    whiskerprops=dict(color="#555", linewidth=1), capprops=dict(color="#555", linewidth=1))
    for patch in bp["boxes"]:
        patch.set_facecolor(col); patch.set_alpha(0.75); patch.set_edgecolor("#333"); patch.set_hatch(hat)
ax.set_yscale("log")
top = max(np.percentile(v, 99.5) for v in data)
ax.set_ylim(1e-3, top * 4.5)
for i, c in enumerate(CONDS):
    p = stats.mannwhitneyu(da[c], db[c], alternative="two-sided").pvalue
    x1, x2 = i * 2.6, i * 2.6 + 0.95
    y = top * 1.45
    ax.plot([x1, x1, x2, x2], [y, y*1.25, y*1.25, y], color=INK, lw=1.2, zorder=5)
    ax.text((x1+x2)/2, y*1.35, star(p), ha="center", va="bottom", fontsize=15,
            fontweight=BOLD, color=INK, zorder=5)
    print(f"{c}: AR+ median {np.median(da[c]):.4f}  AR- median {np.median(db[c]):.4f} "
          f"ratio {np.median(da[c])/np.median(db[c]):.2f}  p={p:.2e} {star(p)}")
ax.set_xticks([i*2.6 + 0.47 for i in range(3)])
ax.set_xticklabels(CONDS, fontsize=15, fontweight=BOLD, color=INK)
ax.tick_params(axis="y", labelsize=12)
for t in ax.get_yticklabels(): t.set_fontweight(BOLD)
ax.set_ylabel("p300 signal (log$_{10}$)", fontsize=15, fontweight=BOLD, color=INK)
for sp in ("top","right"): ax.spines[sp].set_visible(False)
handles = [Patch(facecolor="#9a9a9a", edgecolor="#333", label=f"AR+ (n = {len(da['DMSO']):,})"),
           Patch(facecolor="#9a9a9a", edgecolor="#333", hatch="///", label=f"no AR (n = {len(db['DMSO']):,})")]
ax.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.5, 1.14), ncol=2,
          frameon=False, prop={"weight":"bold","size":12.5})
fig.tight_layout()
fig.savefig(OUT/"FigS24C_p300_ARvsnoAR_repressed24h.png", dpi=300, facecolor=SURFACE, bbox_inches="tight")
fig.savefig(OUT/"FigS24C_p300_ARvsnoAR_repressed24h.pdf", facecolor=SURFACE, bbox_inches="tight")
print("wrote", OUT/"FigS24C_p300_ARvsnoAR_repressed24h.png")
