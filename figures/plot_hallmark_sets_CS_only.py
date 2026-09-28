#!/usr/bin/env python3
"""CS-only version of the Hallmark gene bar plots (Enz vs ARD, log2FC vs DMSO).

One panel per gene set, charcoal-stripped (CS) medium only, with large bold
black text. Outputs to ../plots_ARD/.
"""
import csv
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

RESULTS_DIR = Path(__file__).resolve().parent
DESEQ_DIR = RESULTS_DIR / "deseq2"
OUT_DIR = RESULTS_DIR.parent / "plots_ARD"

from plot_hallmark_sets_enz_vs_ard import GENE_SETS, load   # reuse gene lists + loader

ALPHA = 0.05
ENZ_COL = "#0E9086"; ARD_COL = "#9147C4"; INK = "#000000"; BOLD = "bold"; SURFACE = "#ffffff"

def draw(stem_name: str, set_label: str, GENES: list, d: dict) -> None:
    GENES = [g for g in GENES if all(g in d[k] for k in d)]
    order = sorted(GENES, key=lambda g: d["enz"][g][0], reverse=True)
    y = np.arange(len(order)); h = 0.36
    lim = max(abs(d[k][g][0]) for k in ("enz","ard") for g in order) * 1.35

    fig_h = max(4.6, 0.36 * len(order) + 2.2)
    fig, ax = plt.subplots(figsize=(7.6, fig_h)); fig.patch.set_facecolor(SURFACE)
    ax.set_facecolor(SURFACE)
    ax.axvline(0, color="#c8c8c8", linewidth=1.0, zorder=2)

    for i, g in enumerate(order):
        for off, key, col in [(+h/2, "enz", ENZ_COL), (-h/2, "ard", ARD_COL)]:
            lfc, padj = d[key][g]
            ax.barh(y[i]+off, lfc, height=h, color=col,
                    alpha=0.9 if padj < ALPHA else 0.3,
                    edgecolor=SURFACE, linewidth=1.2, zorder=3)
            if padj < ALPHA:
                ax.text(lfc + (0.03*lim if lfc >= 0 else -0.03*lim), y[i]+off, "*",
                        ha="left" if lfc >= 0 else "right", va="center",
                        fontsize=15, color=col, fontweight=BOLD, zorder=4)

    n_e = sum(d["enz"][g][1] < ALPHA for g in order)
    n_a = sum(d["ard"][g][1] < ALPHA for g in order)
    n_d = sum(d["diff"][g][1] < ALPHA for g in order)
    ax.set_title(f"Hallmark {set_label} genes",
                 fontsize=17, color=INK, fontweight=BOLD, pad=10)
    ax.set_xlim(-lim, lim); ax.set_ylim(-0.6, len(order)-0.4)
    ax.set_xlabel("log$_2$FC vs DMSO", fontsize=16, color=INK, fontweight=BOLD)
    ax.xaxis.grid(True, color="#f0f0f0", linewidth=0.8, zorder=0); ax.set_axisbelow(True)
    for side in ("top","right","left"): ax.spines[side].set_visible(False)
    ax.spines["bottom"].set_color("#c8c8c8")
    ax.tick_params(axis="x", colors=INK, labelsize=14, length=3, width=0.8)
    ax.tick_params(axis="y", length=0, pad=4)
    for t in ax.get_xticklabels(): t.set_fontweight(BOLD)

    ax.set_yticks(y)
    labels = [g if d["diff"][g][1] < ALPHA else f"{g} (ns)" for g in order]
    ax.set_yticklabels(labels, fontsize=15, color=INK, fontweight=BOLD)

    handles = [plt.Rectangle((0,0),1,1,color=ENZ_COL,alpha=0.9,label="Enz"),
               plt.Rectangle((0,0),1,1,color=ARD_COL,alpha=0.9,label="ARD"),
               plt.Rectangle((0,0),1,1,color="#999999",alpha=0.3,label="padj ≥ 0.05")]
    leg = ax.legend(handles=handles, loc="upper right", frameon=False,
                    fontsize=14, handlelength=1.2, labelspacing=0.5)
    for t in leg.get_texts(): t.set_color(INK); t.set_fontweight(BOLD)

    fig.tight_layout(rect=(0, 0.05, 1, 1))
    note = "* = padj < 0.05; faded bars are not significant"
    if any(d["diff"][g][1] >= ALPHA for g in order):
        note += "; '(ns)' = drugs do not differ"
    fig.text(0.012, 0.012, note, ha="left", fontsize=11, color=INK, fontweight=BOLD)
    stem = OUT_DIR / f"{stem_name}_Enz_vs_ARD_CS"
    fig.savefig(f"{stem}.pdf", facecolor=SURFACE); fig.savefig(f"{stem}.png", dpi=300, facecolor=SURFACE)
    plt.close(fig)
    with open(f"{stem}.tsv","w") as fh:
        fh.write("gene\tEnz_log2FC\tEnz_padj\tARD_log2FC\tARD_padj\tARDvsEnz_log2FC\tARDvsEnz_padj\n")
        for g in order:
            fh.write(f"{g}\t{d['enz'][g][0]:.4f}\t{d['enz'][g][1]:.3g}\t{d['ard'][g][0]:.4f}\t"
                     f"{d['ard'][g][1]:.3g}\t{d['diff'][g][0]:.4f}\t{d['diff'][g][1]:.3g}\n")
    print(f"  {set_label}: Enz sig {n_e}/{len(order)}, ARD sig {n_a}/{len(order)}, differ {n_d}/{len(order)} -> {stem}.png")

def main() -> None:
    OUT_DIR.mkdir(exist_ok=True)
    d = dict(enz=load("CS_Enz_vs_DMSO.deseq2.csv"),
             ard=load("CS_ARD_vs_DMSO.deseq2.csv"),
             diff=load("CS_ARD_vs_Enz.deseq2.csv"))
    for stem_name,(label,genes) in GENE_SETS.items():
        draw(stem_name, label, genes, d)

if __name__ == "__main__":
    main()
