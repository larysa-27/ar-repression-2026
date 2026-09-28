#!/usr/bin/env python3
"""PC1/PC2 of the variance-stabilised counts, FBS and CS modelled separately.

Coordinates come from run_pca.R (top 500 variable genes per medium).
"""

import csv
from collections import defaultdict
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

RESULTS_DIR = Path(__file__).resolve().parent
SCORES = RESULTS_DIR / "deseq2" / "pca_scores.csv"
OUT_DIR = RESULTS_DIR / "plots"

TREATMENTS = ["DMSO", "Enz", "ARD", "DHT"]
# DMSO is the control, so it takes the neutral slot; the three treatments carry
# the validated jade / violet / amber trio
COLOR = {"DMSO": "#3F3F46", "Enz": "#0E9086", "ARD": "#9147C4", "DHT": "#D06A22"}
INK = "#000000"
BOLD = "bold"
SURFACE = "#ffffff"


def main() -> None:
    OUT_DIR.mkdir(exist_ok=True)
    rows = list(csv.DictReader(open(SCORES)))
    by_medium = defaultdict(list)
    for r in rows:
        by_medium[r["medium"]].append(r)

    fig, axes = plt.subplots(1, 2, figsize=(9.6, 4.6))
    fig.patch.set_facecolor(SURFACE)

    for ax, medium in zip(axes, ["FBS", "CS"]):
        rs = by_medium[medium]
        pc1 = np.array([float(r["PC1"]) for r in rs])
        pc2 = np.array([float(r["PC2"]) for r in rs])
        trt = np.array([r["treatment"] for r in rs])
        v1, v2 = float(rs[0]["pc1_var"]), float(rs[0]["pc2_var"])

        ax.set_facecolor(SURFACE)
        ax.axhline(0, color="#e5e7eb", linewidth=0.9, zorder=1)
        ax.axvline(0, color="#e5e7eb", linewidth=0.9, zorder=1)

        span_x = pc1.max() - pc1.min()
        span_y = pc2.max() - pc2.min()

        placed = []
        for t in TREATMENTS:
            m = trt == t
            if not m.any():
                continue
            ax.scatter(pc1[m], pc2[m], s=95, color=COLOR[t], alpha=0.9,
                       edgecolor=SURFACE, linewidth=1.4, zorder=4, label=t)
            # centroid label, lifted further when two groups nearly coincide
            cx, cy = pc1[m].mean(), pc2[m].mean()
            dy = 14
            while any(abs(cx - px) < 0.13 * span_x and abs(cy + dy / 40 * span_y - py)
                      < 0.10 * span_y for px, py in placed):
                dy += 15
            ax.annotate(t, (cx, cy), xytext=(0, dy), textcoords="offset points",
                        ha="center", fontsize=11, color=COLOR[t],
                        fontweight=BOLD, zorder=5)
            placed.append((cx, cy + dy / 40 * span_y))
        ax.set_xlim(pc1.min() - 0.16 * span_x, pc1.max() + 0.16 * span_x)
        ax.set_ylim(pc2.min() - 0.22 * span_y, pc2.max() + 0.42 * span_y)

        ax.set_xlabel(f"PC1  ({v1:.1f}%)", fontsize=12, color=INK, fontweight=BOLD)
        ax.set_ylabel(f"PC2  ({v2:.1f}%)", fontsize=12, color=INK, fontweight=BOLD)
        ax.set_title(f"VCaP {medium}   (n = {len(rs)})", fontsize=13,
                     color=INK, fontweight=BOLD, pad=8)
        ax.grid(True, color="#f4f4f5", linewidth=0.8, zorder=0)
        ax.set_axisbelow(True)
        for side in ("top", "right"):
            ax.spines[side].set_visible(False)
        for side in ("left", "bottom"):
            ax.spines[side].set_color("#c8c8c8")
        ax.tick_params(colors=INK, labelsize=10, length=3, width=0.8)
        for t in ax.get_xticklabels() + ax.get_yticklabels():
            t.set_fontweight(BOLD)

    handles = [plt.Line2D([], [], marker="o", linestyle="", markersize=9,
                          color=COLOR[t], label=t) for t in TREATMENTS]
    leg = fig.legend(handles=handles, loc="lower center", ncol=4, frameon=False,
                     fontsize=11, handletextpad=0.5, columnspacing=1.8,
                     bbox_to_anchor=(0.5, 0.005))
    for t in leg.get_texts():
        t.set_color(INK)
        t.set_fontweight(BOLD)

    fig.suptitle("PCA of variance-stabilised counts — top 500 variable genes",
                 fontsize=13.5, color=INK, fontweight=BOLD, y=0.98)
    fig.tight_layout(rect=(0, 0.09, 1, 0.93))

    stem = OUT_DIR / "PCA_FBS_CS"
    fig.savefig(f"{stem}.pdf")
    fig.savefig(f"{stem}.png", dpi=300)
    plt.close(fig)

    for medium in ["FBS", "CS"]:
        rs = by_medium[medium]
        print(f"{medium}: PC1 {rs[0]['pc1_var']}%  PC2 {rs[0]['pc2_var']}%  "
              f"PC3 {rs[0]['pc3_var']}%")
        for t in TREATMENTS:
            v = [float(r["PC1"]) for r in rs if r["treatment"] == t]
            w = [float(r["PC2"]) for r in rs if r["treatment"] == t]
            print(f"   {t:5s} PC1 {np.mean(v):+8.2f}   PC2 {np.mean(w):+7.2f}")
    print(f"wrote {stem}.pdf")


if __name__ == "__main__":
    main()
