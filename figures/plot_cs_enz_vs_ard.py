#!/usr/bin/env python3
"""Enz vs ARD log2FC in CS: all genes, then within each AR site-associated set.

One figure, five panels sharing axes -- Overall, A(I), A(II), R(I), R(II).
Points are coloured when the gene reaches padj < 0.05 under both contrasts.
"""

import csv
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

RESULTS_DIR = Path(__file__).resolve().parent
DESEQ_DIR = RESULTS_DIR / "deseq2"
OUT_DIR = RESULTS_DIR / "plots"

MEDIUM = "CS"
X_CONTRAST, Y_CONTRAST = "Enz", "ARD"
ALPHA = 0.05

SETS = [
    ("A(I)", "AR_activated_6h_padj0.05_FC1.5up_252genes.txt"),
    ("A(II)", "AR_activated_24h_padj0.05_FC1.5up_447genes.txt"),
    ("R(I)", "AR_repressed_6h_padj0.05_FC1.5down_40genes.txt"),
    ("R(II)", "AR_repressed_24h_padj0.05_FC1.5down_108genes.txt"),
]

ACCENT = "#1F7AB5"      # significant under both contrasts
NS_GREY = "#A8AEB6"
FIT = "#D06A22"         # least-squares fit
INK = "#000000"
BOLD = "bold"
SURFACE = "#ffffff"


def load_contrast(path: Path) -> dict:
    out = {}
    for row in csv.DictReader(open(path)):
        name = row["gene_name"]
        if not name:
            continue
        try:
            lfc = float(row["log2FoldChange"])
        except ValueError:
            continue
        try:
            padj = float(row["padj"])
        except ValueError:
            padj = np.nan
        out[name] = (lfc, padj)
    return out


def panel(ax, genes, x_stats, y_stats, title, lim, point_size, alpha):
    x = np.array([x_stats[g][0] for g in genes])
    y = np.array([y_stats[g][0] for g in genes])
    sig = ((np.nan_to_num([x_stats[g][1] for g in genes], nan=1.0) < ALPHA) &
           (np.nan_to_num([y_stats[g][1] for g in genes], nan=1.0) < ALPHA))

    ax.axhline(0, color="#dcdcdc", linewidth=0.8, zorder=1)
    ax.axvline(0, color="#dcdcdc", linewidth=0.8, zorder=1)
    ax.plot([-lim, lim], [-lim, lim], color="#c8c8c8", linewidth=1.0,
            linestyle=(0, (4, 3)), zorder=2)

    for mask, color, z in [(~sig, NS_GREY, 3), (sig, ACCENT, 4)]:
        if mask.any():
            ax.scatter(x[mask], y[mask], s=point_size, color=color,
                       alpha=alpha, edgecolor="none", zorder=z)

    # least-squares fit across the whole panel
    slope, intercept = np.polyfit(x, y, 1)
    xs = np.array([-lim, lim])
    ax.plot(xs, slope * xs + intercept, color=FIT, linewidth=1.8, zorder=5)

    r = np.corrcoef(x, y)[0, 1]
    ax.text(0.04, 0.96, f"r = {r:.2f}\nn = {len(genes):,}\nslope = {slope:.2f}",
            transform=ax.transAxes, va="top", ha="left",
            fontsize=9, color=INK, fontweight=BOLD, linespacing=1.45,
            bbox=dict(boxstyle="round,pad=0.22", fc=SURFACE, ec="none", alpha=0.8))

    ax.set_xlim(-lim, lim)
    ax.set_ylim(-lim, lim)
    ax.set_aspect("equal")
    ax.set_title(title, fontsize=12, color=INK, fontweight=BOLD, pad=6)
    ax.grid(True, color="#f2f2f2", linewidth=0.7, zorder=0)
    ax.set_axisbelow(True)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_color("#c8c8c8")
        ax.spines[side].set_linewidth(0.8)
    ax.tick_params(colors=INK, labelsize=9, length=3, width=0.8)
    for t in ax.get_xticklabels() + ax.get_yticklabels():
        t.set_fontweight(BOLD)

    return int((np.abs(x) > lim).sum() + (np.abs(y) > lim).sum()), sig.sum()


def main() -> None:
    OUT_DIR.mkdir(exist_ok=True)
    xs = load_contrast(DESEQ_DIR / f"{MEDIUM}_{X_CONTRAST}_vs_DMSO.deseq2.csv")
    ys = load_contrast(DESEQ_DIR / f"{MEDIUM}_{Y_CONTRAST}_vs_DMSO.deseq2.csv")
    overall = sorted(set(xs) & set(ys))

    pooled = np.abs(np.concatenate([[xs[g][0] for g in overall],
                                    [ys[g][0] for g in overall]]))
    lim = float(np.ceil(np.percentile(pooled, 99.5) * 2) / 2)

    fig, axes = plt.subplots(2, 3, figsize=(9.4, 7.2))
    fig.patch.set_facecolor(SURFACE)
    flat = axes.ravel()

    off, nsig = panel(flat[0], overall, xs, ys, "Overall", lim, 2.0, 0.16)
    rows = [("Overall", len(overall), nsig, off)]

    for ax, (label, list_file) in zip(flat[1:], SETS):
        genes = [g.strip() for g in open(RESULTS_DIR / list_file) if g.strip()]
        genes = [g for g in genes if g in xs and g in ys]
        off, nsig = panel(ax, genes, xs, ys, label, lim, 9.0, 0.6)
        rows.append((label, len(genes), nsig, off))

    flat[-1].axis("off")

    for ax in flat[:5]:
        ax.set_xlabel(f"{X_CONTRAST} vs DMSO  log$_2$FC", fontsize=10,
                      color=INK, fontweight=BOLD)
        ax.set_ylabel(f"{Y_CONTRAST} vs DMSO  log$_2$FC", fontsize=10,
                      color=INK, fontweight=BOLD)

    handles = [
        plt.Line2D([], [], marker="o", linestyle="", markersize=8, color=ACCENT,
                   label=f"padj < {ALPHA} in both"),
        plt.Line2D([], [], marker="o", linestyle="", markersize=8, color=NS_GREY,
                   label="otherwise"),
        plt.Line2D([], [], color=FIT, linewidth=2, label="least-squares fit"),
        plt.Line2D([], [], color="#c8c8c8", linewidth=1.4, linestyle=(0, (4, 3)),
                   label="y = x"),
    ]
    leg = flat[-1].legend(handles=handles, loc="center", frameon=False,
                          fontsize=11, handletextpad=0.6, labelspacing=0.8)
    for t in leg.get_texts():
        t.set_color(INK)
        t.set_fontweight(BOLD)

    fig.suptitle(f"{X_CONTRAST} vs {Y_CONTRAST} response — VCaP {MEDIUM}",
                 fontsize=14, color=INK, fontweight=BOLD, y=0.985)

    fig.tight_layout(rect=(0, 0.03, 1, 0.965), h_pad=3.2)
    fig.text(0.02, 0.012,
             f"axes clipped at ±{lim:g} log$_2$FC; "
             "'Overall' is every gene with a symbol tested in both contrasts",
             ha="left", fontsize=8, color=INK, fontweight=BOLD)

    stem = OUT_DIR / f"{MEDIUM}_{X_CONTRAST}_vs_{Y_CONTRAST}_correlation"
    fig.savefig(f"{stem}.pdf")
    fig.savefig(f"{stem}.png", dpi=300)
    plt.close(fig)

    with open(f"{stem}.tsv", "w") as fh:
        fh.write("set\tn\tpearson_r\tslope\tn_sig_both\n")
        for label, n, nsig, _ in rows:
            genes = (overall if label == "Overall" else
                     [g.strip() for g in open(RESULTS_DIR / dict(SETS)[label])
                      if g.strip() and g.strip() in xs and g.strip() in ys])
            gx = np.array([xs[g][0] for g in genes])
            gy = np.array([ys[g][0] for g in genes])
            slope = np.polyfit(gx, gy, 1)[0]
            fh.write(f"{label}\t{n}\t{np.corrcoef(gx, gy)[0, 1]:.4f}\t"
                     f"{slope:.4f}\t{nsig}\n")
            print(f"  {label:8s} n={n:6d}  r={np.corrcoef(gx, gy)[0, 1]:.3f}  "
                  f"slope={slope:.2f}  sig-both={nsig}")
    print(f"wrote {stem}.pdf")


if __name__ == "__main__":
    main()
