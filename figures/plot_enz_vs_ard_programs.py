#!/usr/bin/env python3
"""Do Enz and ARD drive the same transcriptional program?

Panel A: Enz vs ARD log2FC, with genes that differ significantly between the
         two drugs (ARD-vs-Enz contrast) highlighted by which drug drives them.
Panel B: cholesterol / SREBP genes, Enz -> ARD slope chart.
Panel C: canonical AR target genes, same chart, as the shared-program control.
"""

import csv
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

RESULTS_DIR = Path(__file__).resolve().parent
DESEQ_DIR = RESULTS_DIR / "deseq2"
OUT_DIR = RESULTS_DIR / "plots"

MEDIUM = "CS"
ALPHA = 0.05
FC = 0.584

CHOLESTEROL = ["HMGCR", "HMGCS1", "LDLR", "INSIG1", "SCD", "FASN", "SQLE", "MVD",
               "MVK", "IDI1", "FDFT1", "FDPS", "DHCR7", "DHCR24", "ACSS2",
               "MSMO1", "LSS", "CYP51A1", "ELOVL6", "STARD4", "SREBF1", "SREBF2",
               "ACACA", "NSDHL", "EBP", "TM7SF2", "SC5D", "PCSK9", "ACAT2",
               "HSD17B7"]
AR_TARGETS = ["KLK3", "KLK2", "TMPRSS2", "FKBP5", "NKX3-1", "STEAP4", "PGC",
              "ABCC4", "SLC45A3", "ACSL3"]

ENZ_COL = "#0E9086"     # jade  — Enz-specific
ARD_COL = "#9147C4"     # violet — ARD-specific
SHARED_COL = "#3F3F46"   # significant under both (neutral baseline class)
NS_GREY = "#A8AEB6"
INK = "#000000"
BOLD = "bold"
SURFACE = "#ffffff"


def load(name: str) -> dict:
    out = {}
    for row in csv.DictReader(open(DESEQ_DIR / name)):
        g = row["gene_name"]
        if not g:
            continue
        try:
            lfc = float(row["log2FoldChange"])
        except ValueError:
            continue
        try:
            padj = float(row["padj"])
        except ValueError:
            padj = 1.0
        out[g] = (lfc, padj)
    return out


def slope_panel(ax, genes, enz, ard, diff, title, label_n):
    kept = [g for g in genes if g in enz and g in ard]
    e = np.array([enz[g][0] for g in kept])
    a = np.array([ard[g][0] for g in kept])
    differs = np.array([diff.get(g, (0, 1))[1] < ALPHA for g in kept])

    for gi, (g, ev, av, d) in enumerate(zip(kept, e, a, differs)):
        col = INK if d else NS_GREY
        ax.plot([0, 1], [ev, av], color=col, linewidth=1.1,
                alpha=0.75 if d else 0.45, zorder=3 if d else 2)
        ax.scatter([0, 1], [ev, av], s=13, color=col,
                   alpha=0.8 if d else 0.45, edgecolor="none", zorder=4)

    for xi, vals, col in [(0, e, ENZ_COL), (1, a, ARD_COL)]:
        ax.plot([xi - 0.16, xi + 0.16], [vals.mean()] * 2, color=col,
                linewidth=3.2, solid_capstyle="butt", zorder=6)
        ax.text(xi, vals.mean(), f"  {vals.mean():+.2f}", va="center",
                ha="left" if xi == 0 else "right", fontsize=10, color=col,
                fontweight=BOLD, zorder=7,
                bbox=dict(boxstyle="round,pad=0.15", fc=SURFACE, ec="none", alpha=0.85))

    ax.axhline(0, color="#c8c8c8", linewidth=1.0, zorder=1)
    ax.set_xticks([0, 1])
    ax.set_xticklabels(["Enz", "ARD"], fontsize=12, color=INK, fontweight=BOLD)
    ax.set_xlim(-0.45, 1.45)
    ax.tick_params(axis="x", length=0, pad=5)
    ax.set_title(f"{title}\n{differs.sum()}/{len(kept)} differ between drugs",
                 fontsize=11.5, color=INK, fontweight=BOLD, pad=8)
    ax.set_ylabel("log$_2$FC vs DMSO", fontsize=11, color=INK, fontweight=BOLD)
    ax.grid(axis="y", color="#f2f2f2", linewidth=0.7, zorder=0)
    ax.set_axisbelow(True)
    for side in ("top", "right", "bottom"):
        ax.spines[side].set_visible(False)
    ax.spines["left"].set_color("#c8c8c8")
    ax.tick_params(axis="y", colors=INK, labelsize=10)
    for t in ax.get_yticklabels():
        t.set_fontweight(BOLD)
    return kept, e, a, differs


def main() -> None:
    OUT_DIR.mkdir(exist_ok=True)
    enz = load(f"{MEDIUM}_Enz_vs_DMSO.deseq2.csv")
    ard = load(f"{MEDIUM}_ARD_vs_DMSO.deseq2.csv")
    diff = load(f"{MEDIUM}_ARD_vs_Enz.deseq2.csv")

    genes = [g for g in enz if g in ard and g in diff]
    e = np.array([enz[g][0] for g in genes])
    a = np.array([ard[g][0] for g in genes])
    # both      = significant under Enz and ARD in the same direction
    # specific  = significant under one drug only AND the drugs differ
    #             significantly in the direct ARD-vs-Enz contrast
    # ambiguous = significant under one drug only, but the drugs do not differ
    #             significantly -- no evidence they act differently
    sig_e = np.array([enz[g][1] < ALPHA for g in genes])
    sig_a = np.array([ard[g][1] < ALPHA for g in genes])
    sig_d = np.array([diff[g][1] < ALPHA for g in genes])
    same_dir = np.sign(e) == np.sign(a)

    shared = sig_e & sig_a & same_dir
    opposite = sig_e & sig_a & ~same_dir
    enz_spec = sig_e & ~sig_a & sig_d
    ard_spec = sig_a & ~sig_e & sig_d
    ambiguous = (sig_e ^ sig_a) & ~sig_d

    fig = plt.figure(figsize=(13.0, 5.4))
    gs = fig.add_gridspec(1, 3, width_ratios=[1.35, 1, 1], wspace=0.32)
    fig.patch.set_facecolor(SURFACE)

    # ---- Panel A: Enz vs ARD, drug-specific genes highlighted ----------------
    ax = fig.add_subplot(gs[0, 0])
    lim = 2.6
    ax.axhline(0, color="#dcdcdc", linewidth=0.8, zorder=1)
    ax.axvline(0, color="#dcdcdc", linewidth=0.8, zorder=1)
    ax.plot([-lim, lim], [-lim, lim], color="#c8c8c8", linewidth=1.0,
            linestyle=(0, (4, 3)), zorder=2)

    rest = ~(enz_spec | ard_spec | shared)
    for mask, color, size, alpha, z in [
        (rest, NS_GREY, 3, 0.20, 3),
        (shared, SHARED_COL, 6, 0.45, 4),
        (enz_spec, ENZ_COL, 11, 0.75, 5),
        (ard_spec, ARD_COL, 11, 0.75, 5),
    ]:
        ax.scatter(e[mask], a[mask], s=size, color=color, alpha=alpha,
                   edgecolor="none", zorder=z)

    ax.set_xlim(-lim, lim)
    ax.set_ylim(-lim, lim)
    ax.set_aspect("equal")
    ax.set_xlabel("Enz vs DMSO  log$_2$FC", fontsize=11, color=INK, fontweight=BOLD)
    ax.set_ylabel("ARD vs DMSO  log$_2$FC", fontsize=11, color=INK, fontweight=BOLD)
    ax.set_title(f"Enz vs ARD response — VCaP {MEDIUM}",
                 fontsize=11.5, color=INK, fontweight=BOLD, pad=8)
    ax.text(0.03, 0.97,
            f"both  {shared.sum()}\n"
            f"Enz-specific  {enz_spec.sum()}\n"
            f"ARD-specific  {ard_spec.sum()}\n"
            f"ambiguous  {ambiguous.sum()}",
            transform=ax.transAxes, va="top", ha="left", fontsize=10,
            color=INK, fontweight=BOLD, linespacing=1.5,
            bbox=dict(boxstyle="round,pad=0.25", fc=SURFACE, ec="none", alpha=0.85))
    ax.grid(True, color="#f2f2f2", linewidth=0.7, zorder=0)
    ax.set_axisbelow(True)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_color("#c8c8c8")
    ax.tick_params(colors=INK, labelsize=10)
    for t in ax.get_xticklabels() + ax.get_yticklabels():
        t.set_fontweight(BOLD)

    handles = [
        plt.Line2D([], [], marker="o", linestyle="", markersize=7, color=SHARED_COL,
                   label="both"),
        plt.Line2D([], [], marker="o", linestyle="", markersize=7, color=ENZ_COL,
                   label="Enz-specific"),
        plt.Line2D([], [], marker="o", linestyle="", markersize=7, color=ARD_COL,
                   label="ARD-specific"),
        plt.Line2D([], [], marker="o", linestyle="", markersize=7, color=NS_GREY,
                   label="ambiguous / not DE"),
    ]
    leg = ax.legend(handles=handles, loc="lower right", frameon=False, fontsize=9.5)
    for t in leg.get_texts():
        t.set_color(INK)
        t.set_fontweight(BOLD)

    # ---- Panels B and C: slope charts ---------------------------------------
    axb = fig.add_subplot(gs[0, 1])
    chol = slope_panel(axb, CHOLESTEROL, enz, ard, diff,
                       "Cholesterol / SREBP genes", True)
    axc = fig.add_subplot(gs[0, 2])
    art = slope_panel(axc, AR_TARGETS, enz, ard, diff,
                      "Canonical AR target genes", True)

    fig.suptitle(f"Enz and ARD share the AR program but diverge elsewhere — VCaP {MEDIUM}",
                 fontsize=13.5, color=INK, fontweight=BOLD, y=0.985)
    fig.tight_layout(rect=(0, 0.035, 1, 0.90))
    fig.text(0.012, 0.012,
             "dark lines = genes differing significantly between the drugs "
             f"(ARD vs Enz padj < {ALPHA}); coloured rules = set mean",
             ha="left", fontsize=8.5, color=INK, fontweight=BOLD)

    stem = OUT_DIR / f"{MEDIUM}_Enz_vs_ARD_programs"
    fig.savefig(f"{stem}.pdf")
    fig.savefig(f"{stem}.png", dpi=300)
    plt.close(fig)

    with open(f"{stem}.tsv", "w") as fh:
        fh.write("gene\tEnz_log2FC\tEnz_padj\tARD_log2FC\tARD_padj\t"
                 "ARDvsEnz_log2FC\tARDvsEnz_padj\tclass\n")
        for i, g in enumerate(genes):
            if not (enz_spec[i] or ard_spec[i] or shared[i] or opposite[i]
                    or ambiguous[i]):
                continue
            cls = ("both" if shared[i] else "opposite" if opposite[i]
                   else "Enz-specific" if enz_spec[i]
                   else "ARD-specific" if ard_spec[i] else "ambiguous")
            fh.write(f"{g}\t{enz[g][0]:.4f}\t{enz[g][1]:.3g}\t{ard[g][0]:.4f}\t"
                     f"{ard[g][1]:.3g}\t{diff[g][0]:.4f}\t{diff[g][1]:.3g}\t{cls}\n")

    print(f"{MEDIUM}: both {shared.sum()}, Enz-specific {enz_spec.sum()}, "
          f"ARD-specific {ard_spec.sum()}, ambiguous {ambiguous.sum()}, "
          f"opposite {opposite.sum()}")
    print(f"  cholesterol set: {chol[3].sum()}/{len(chol[0])} differ; "
          f"Enz mean {chol[1].mean():+.2f}, ARD mean {chol[2].mean():+.2f}")
    print(f"  AR targets:      {art[3].sum()}/{len(art[0])} differ; "
          f"Enz mean {art[1].mean():+.2f}, ARD mean {art[2].mean():+.2f}")
    print(f"wrote {stem}.pdf")


if __name__ == "__main__":
    main()
