#!/usr/bin/env python3
"""Effect of Enz and ARD on the Hallmark Cholesterol Homeostasis genes that
came out of the Enrichr overlap.

Two panels, FBS and CS, sharing gene rows: paired horizontal bars per gene.
"""

import csv
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

RESULTS_DIR = Path(__file__).resolve().parent
DESEQ_DIR = RESULTS_DIR / "deseq2"
OUT_DIR = RESULTS_DIR / "plots"

# Enrichr overlaps, MSigDB Hallmark 2020 (gene lists as shown in the tooltips)
GENE_SETS = {
    "Cholesterol_hallmark": ("Cholesterol Homeostasis", [
        "FDPS", "STARD4", "MVK", "ACSS2", "ECH1", "CYP51A1", "LSS", "SREBF2",
        "ACTG1", "SCD", "FASN", "DHCR7", "FDFT1", "LGMN"]),
    "MycTargetsV1_hallmark": ("Myc Targets V1", [
        "YWHAE", "PRPS2", "EIF4A1", "SET", "HSP90AB1", "ODC1", "HNRNPU", "RRP9",
        "SRM", "PRDX3", "SYNCRIP", "FBL", "PRDX4", "XPO1", "TRIM28", "PCBP1",
        "C1QBP", "G3BP1", "EIF4H", "CYC1", "CCT4", "XRCC6", "STARD7", "PABPC4",
        "CNBP", "CAD", "MRPS18B", "NAP1L1", "LSM2", "CCNA2", "AIMP2", "CANX",
        "SERBP1", "POLE3", "SRSF2", "SNRPG", "HPRT1", "HNRNPC", "ABCE1",
        "SNRPA", "RAN"]),
    "E2FTargets_hallmark": ("E2F Targets", [
        "MRE11", "CDCA3", "CDCA8", "BUB1B", "SYNCRIP", "PRDX4", "XPO1", "PTTG1",
        "CHEK2", "NBN", "DLGAP5", "PLK4", "XRCC6", "RFC3", "CBX5", "RPA1",
        "HMGA1", "NAP1L1", "PAICS", "CIT", "CENPE", "MTHFD2", "ANP32E", "CKS2",
        "SRSF2", "KIF2C", "TRIP13", "TP53", "RAN"]),
    "G2MCheckpoint_hallmark": ("G2-M Checkpoint", [
        "TROAP", "ODC1", "AMD1", "HNRNPU", "TTK", "SYNCRIP", "MT2A", "XPO1",
        "PTTG1", "G3BP1", "NEK2", "BUB1", "PLK4", "HSPA8", "STIL", "ODF2",
        "HMGA1", "NDC80", "CCNA2", "H2BC12", "CENPE", "MARCKS", "DBF4", "CKS2",
        "SRSF2", "KIF2C", "NUP98", "KIF20B"]),
}

ALPHA = 0.05
ENZ_COL = "#0E9086"
ARD_COL = "#9147C4"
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
            padj = np.nan
        out[g] = (lfc, padj)
    return out


def draw(stem_name: str, set_label: str, GENES: list, data: dict) -> None:
    missing = [g for g in GENES if not all(g in data[m][k] for m in data for k in data[m])]
    if missing:
        print(f"  not found in the count matrix, dropped: {', '.join(missing)}")
    GENES = [g for g in GENES if g not in missing]
    # order by the CS Enz effect, most suppressed at the bottom
    order = sorted(GENES, key=lambda g: data["CS"]["enz"][g][0], reverse=True)
    y = np.arange(len(order))
    h = 0.36

    lim = max(abs(d[k][g][0]) for d in data.values()
              for k in ("enz", "ard") for g in order) * 1.35

    fig_h = max(4.4, 0.30 * len(order) + 2.0)
    fig, axes = plt.subplots(1, 2, figsize=(9.0, fig_h), sharey=True)
    fig.patch.set_facecolor(SURFACE)

    for ax, med in zip(axes, ["FBS", "CS"]):
        d = data[med]
        ax.set_facecolor(SURFACE)
        ax.axvline(0, color="#c8c8c8", linewidth=1.0, zorder=2)

        for i, g in enumerate(order):
            for off, key, col in [(+h / 2, "enz", ENZ_COL), (-h / 2, "ard", ARD_COL)]:
                lfc, padj = d[key][g]
                ax.barh(y[i] + off, lfc, height=h, color=col,
                        alpha=0.9 if padj < ALPHA else 0.3,
                        edgecolor=SURFACE, linewidth=1.2, zorder=3)
                if padj < ALPHA:      # asterisk on the open end of the bar
                    ax.text(lfc + (0.03 * lim if lfc >= 0 else -0.03 * lim),
                            y[i] + off, "*", ha="left" if lfc >= 0 else "right",
                            va="center", fontsize=12, color=col,
                            fontweight=BOLD, zorder=4)

        n_sig_e = sum(d["enz"][g][1] < ALPHA for g in order)
        n_sig_a = sum(d["ard"][g][1] < ALPHA for g in order)
        n_diff = sum(d["diff"][g][1] < ALPHA for g in order)
        ax.set_title(f"{med}\nEnz sig {n_sig_e}/{len(order)}   "
                     f"ARD sig {n_sig_a}/{len(order)}   differ {n_diff}/{len(order)}",
                     fontsize=11.5, color=INK, fontweight=BOLD, pad=8)

        ax.set_xlim(-lim, lim)
        ax.set_ylim(-0.6, len(order) - 0.4)
        ax.set_xlabel("log$_2$FC vs DMSO", fontsize=11.5, color=INK, fontweight=BOLD)
        ax.xaxis.grid(True, color="#f0f0f0", linewidth=0.8, zorder=0)
        ax.set_axisbelow(True)
        for side in ("top", "right", "left"):
            ax.spines[side].set_visible(False)
        ax.spines["bottom"].set_color("#c8c8c8")
        ax.tick_params(axis="x", colors=INK, labelsize=10, length=3, width=0.8)
        ax.tick_params(axis="y", length=0)
        for t in ax.get_xticklabels():
            t.set_fontweight(BOLD)

    axes[0].set_yticks(y)
    # bold gene label where the two drugs differ significantly in CS
    labels = [g if data["CS"]["diff"][g][1] < ALPHA else f"{g} (ns)" for g in order]
    axes[0].set_yticklabels(labels, fontsize=11, color=INK, fontweight=BOLD)
    axes[0].tick_params(axis="y", length=0, pad=4)

    handles = [
        plt.Rectangle((0, 0), 1, 1, color=ENZ_COL, alpha=0.9, label="Enz"),
        plt.Rectangle((0, 0), 1, 1, color=ARD_COL, alpha=0.9, label="ARD"),
        plt.Rectangle((0, 0), 1, 1, color="#999999", alpha=0.3, label="padj ≥ 0.05"),
    ]
    leg = axes[1].legend(handles=handles, loc="upper right", frameon=False,
                         fontsize=11, handlelength=1.2, labelspacing=0.5)
    for t in leg.get_texts():
        t.set_color(INK)
        t.set_fontweight(BOLD)

    fig.suptitle(f"Hallmark {set_label} genes — VCaP",
                 fontsize=14, color=INK, fontweight=BOLD, y=0.985)
    fig.tight_layout(rect=(0, 0.055 * 4.4 / fig_h, 1, 1 - 0.06 * 5.8 / fig_h))
    fig.text(0.012, 0.010 * 4.4 / fig_h,
             "* = padj < 0.05 for that drug; faded bars are not significant; "
             "'(ns)' = the two drugs do not differ significantly in CS",
             ha="left", fontsize=8.5, color=INK, fontweight=BOLD)

    stem = OUT_DIR / f"{stem_name}_Enz_vs_ARD"
    fig.savefig(f"{stem}.pdf")
    fig.savefig(f"{stem}.png", dpi=300)
    plt.close(fig)

    with open(f"{stem}.tsv", "w") as fh:
        fh.write("medium\tgene\tEnz_log2FC\tEnz_padj\tARD_log2FC\tARD_padj\t"
                 "ARDvsEnz_log2FC\tARDvsEnz_padj\n")
        for med in ["FBS", "CS"]:
            d = data[med]
            for g in order:
                fh.write(f"{med}\t{g}\t{d['enz'][g][0]:.4f}\t{d['enz'][g][1]:.3g}\t"
                         f"{d['ard'][g][0]:.4f}\t{d['ard'][g][1]:.3g}\t"
                         f"{d['diff'][g][0]:.4f}\t{d['diff'][g][1]:.3g}\n")

    for med in ["FBS", "CS"]:
        d = data[med]
        e = np.array([d["enz"][g][0] for g in order])
        a = np.array([d["ard"][g][0] for g in order])
        print(f"  {med}: Enz mean {e.mean():+.2f} ({sum(d['enz'][g][1] < ALPHA for g in order)}/{len(order)} sig)   "
              f"ARD mean {a.mean():+.2f} ({sum(d['ard'][g][1] < ALPHA for g in order)}/{len(order)} sig)   "
              f"differ {sum(d['diff'][g][1] < ALPHA for g in order)}/{len(order)}")
    print(f"  wrote {stem}.pdf")


def main() -> None:
    OUT_DIR.mkdir(exist_ok=True)
    data = {}
    for med in ["FBS", "CS"]:
        data[med] = dict(
            enz=load(f"{med}_Enz_vs_DMSO.deseq2.csv"),
            ard=load(f"{med}_ARD_vs_DMSO.deseq2.csv"),
            diff=load(f"{med}_ARD_vs_Enz.deseq2.csv"),
        )
    for stem_name, (label, genes) in GENE_SETS.items():
        print(f"{label} ({len(genes)} genes)")
        draw(stem_name, label, genes, data)


if __name__ == "__main__":
    main()
