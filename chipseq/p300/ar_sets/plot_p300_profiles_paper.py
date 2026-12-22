#!/usr/bin/env python3
"""Paper-formatted p300 metaprofiles at DA / NDA / DR / NDR regions.

Reads the plotProfile --outFileNameData tables produced on O2 and redraws them
with the Prism palette and publication type sizes.
  <results>/plots_DA_DR_NDA_NDR/plots/Profile_p300_sets_{6h,24h}_perGroup.tab
Writes, for each timepoint, a four-panel figure and a two-panel DR/NDR figure.
"""
import csv
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
TAB = ROOT / "results" / "plots_DA_DR_NDA_NDR" / "plots"
OUT = ROOT / "results" / "plots_DA_DR_NDA_NDR" / "paper"; OUT.mkdir(parents=True, exist_ok=True)

CONDS = ["DMSO", "Enz", "DHT"]
COL = {"DMSO": "#595959", "Enz": "#FF6699", "DHT": "#3B0F9E"}
INK = "#000000"; BOLD = "bold"; SURFACE = "#ffffff"
N = {"6h":  {"DA": 7140, "NDA": 2678, "DR": 7275,  "NDR": 10814},
     "24h": {"DA": 5116, "NDA": 2059, "DR": 3777,  "NDR": 5703}}
# panel titles matching the AR+/AR- box plots
LAB = {"DA":  ("DHT-activated", "AR+"),
       "NDA": ("DHT-activated", "no AR"),
       "DR":  ("DHT-repressed", "AR+"),
       "NDR": ("DHT-repressed", "no AR")}

def read(tp):
    """-> {group: {cond: np.array(bins)}}"""
    out = {}
    with open(TAB / f"Profile_p300_sets_{tp}_perGroup.tab") as fh:
        for row in csv.reader(fh, delimiter="\t"):
            if not row or row[0] in ("bin labels", "bins"): continue
            cond, grp = row[0], row[1]
            vals = np.array([float(v) for v in row[2:] if v != ""])
            out.setdefault(grp, {})[cond] = vals
    return out

def draw(tp, groups, stem, figsize, ncol):
    d = read(tp)
    nb = len(next(iter(d[groups[0]].values())))
    x = np.linspace(-2.0, 2.0, nb)
    ymax = max(v.max() for g in groups for v in d[g].values())
    fig, axes = plt.subplots(1, ncol, figsize=figsize, facecolor=SURFACE, sharey=True)
    axes = np.atleast_1d(axes)
    for ax, g in zip(axes, groups):
        for c in CONDS:
            ax.plot(x, d[g][c], color=COL[c], lw=2.6, label=c, solid_capstyle="round")
        ax.set_xlim(-2.0, 2.0); ax.set_ylim(0, ymax * 1.12)
        ax.set_xticks([-2, 0, 2]); ax.set_xticklabels(["$-$2.0", "0", "2.0 kb"])
        ax.tick_params(labelsize=13)
        for t in ax.get_xticklabels() + ax.get_yticklabels(): t.set_fontweight(BOLD)
        top, arm = LAB[g]
        ax.set_title(f"{top}, {arm}\nn = {N[tp][g]:,}", fontsize=15, fontweight=BOLD, color=INK)
        for sp in ("top", "right"): ax.spines[sp].set_visible(False)
    axes[0].set_ylabel("p300 (normalized coverage)", fontsize=15, fontweight=BOLD, color=INK)
    axes[-1].legend(frameon=False, prop={"weight": "bold", "size": 13}, loc="upper right")
    fig.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(OUT / f"{stem}.{ext}", dpi=300, facecolor=SURFACE, bbox_inches="tight")
    print("wrote", OUT / f"{stem}.png", "| ymax %.3f" % ymax)
    plt.close(fig)

for tp in ("6h", "24h"):
    draw(tp, ["DA", "NDA", "DR", "NDR"], f"Profile_p300_{tp}_all4_paper", (15.0, 4.4), 4)
    draw(tp, ["DR", "NDR"],             f"Profile_p300_{tp}_DR_NDR_paper", (8.0, 4.4), 2)
