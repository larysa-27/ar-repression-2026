#!/usr/bin/env python3
"""CS-only summary bars: log2FC per contrast, for the activated and repressed
gene sets side by side.

Two figures -- 6h sites A(I)/R(I) and 24h sites A(II)/R(II). Each has two
sections, and within each section one bar per contrast (Enz, ARD, DHT vs DMSO)
showing the set mean, with every gene overlaid as a point.
"""

import csv
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

RESULTS_DIR = Path(__file__).resolve().parent
DESEQ_DIR = RESULTS_DIR / "deseq2"
OUT_DIR = RESULTS_DIR / "plots"

MEDIUM = "CS"
CONTRASTS = ["Enz", "ARD", "DHT"]
ALPHA = 0.05

FIGURES = [
    ("6h", [("A(I)", "AR_activated_6h_padj0.05_FC1.5up_252genes.txt"),
            ("R(I)", "AR_repressed_6h_padj0.05_FC1.5down_40genes.txt")]),
    ("24h", [("A(II)", "AR_activated_24h_padj0.05_FC1.5up_447genes.txt"),
             ("R(II)", "AR_repressed_24h_padj0.05_FC1.5down_108genes.txt")]),
]

# validated categorical trio (dataviz six-checks, light surface): jade, violet, amber
# Prism palette used for the UGT2B15 panels: Enz pink, ARD teal, DHT dark violet
CONTRAST_COLOR = {"Enz": "#FF6699", "ARD": "#4FA3A0", "DHT": "#3B0F9E"}
NS_GREY = "#A8AEB6"
INK = "#000000"
INK_MUTED = "#000000"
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


def draw(tag: str, sections: list) -> Path:
    stats = {c: load_contrast(DESEQ_DIR / f"{MEDIUM}_{c}_vs_DMSO.deseq2.csv")
             for c in CONTRASTS}

    bars, section_spans = [], []
    x = 0.0
    for label, list_file in sections:
        genes = [g.strip() for g in open(RESULTS_DIR / list_file) if g.strip()]
        start = x
        for contrast in CONTRASTS:
            s = stats[contrast]
            vals = np.array([s[g][0] for g in genes if g in s])
            padj = np.array([s[g][1] for g in genes if g in s])
            sig = np.nan_to_num(padj, nan=1.0) < ALPHA
            bars.append(dict(x=x, contrast=contrast, section=label,
                             vals=vals, sig=sig))
            x += 1.0
        section_spans.append((label, start, x - 1.0, len(vals)))
        x += 1.35   # gap between sections

    fig, ax = plt.subplots(figsize=(6.6, 4.5))
    fig.patch.set_facecolor(SURFACE)
    ax.set_facecolor(SURFACE)
    ax.axhline(0, color="#c8c8c8", linewidth=1.0, zorder=2)

    # the DHT tail runs to +7 / -5; clipping to the bulk keeps the small Enz and
    # ARD effects readable. Points outside are pinned to the edge as triangles.
    pooled = np.concatenate([b["vals"] for b in bars])
    ylo, yhi = np.percentile(pooled, [1, 99])
    pad = 0.14 * (yhi - ylo)
    ylo, yhi = ylo - pad, yhi + pad
    span = yhi - ylo
    ax.set_ylim(ylo, yhi)

    rng = np.random.default_rng(0)
    off_scale = 0
    for b in bars:
        col = CONTRAST_COLOR[b["contrast"]]
        b["mean"] = b["vals"].mean()
        b["ci"] = 1.96 * b["vals"].std(ddof=1) / np.sqrt(len(b["vals"]))

        # soft bar behind the cloud, saturated rule at the mean
        ax.bar(b["x"], b["mean"], width=0.74, color=col, alpha=0.16,
               edgecolor="none", zorder=2)

        y = b["vals"]
        jx = b["x"] + rng.uniform(-0.26, 0.26, len(y))
        inside = (y >= ylo) & (y <= yhi)
        for smask, color, alpha, size in [
            (~b["sig"], NS_GREY, 0.5, 7),
            (b["sig"], col, 0.6, 7),
        ]:
            m = smask & inside
            if m.any():
                ax.scatter(jx[m], y[m], s=size * 0.75, color=color, alpha=alpha,
                           edgecolor="none", zorder=3)
            # off-scale values pinned to the edge
            for edge, sel, marker in [(yhi, y > yhi, "^"), (ylo, y < ylo, "v")]:
                m = smask & sel
                if m.any():
                    ax.scatter(jx[m], np.full(m.sum(), edge), s=9, marker=marker,
                               color=color, alpha=0.8, edgecolor="none", zorder=3)
        off_scale += int((~inside).sum())

        ax.plot([b["x"] - 0.37, b["x"] + 0.37], [b["mean"]] * 2,
                color=col, linewidth=2.6, solid_capstyle="butt", zorder=5)
        ax.errorbar(b["x"], b["mean"], yerr=b["ci"], fmt="none", ecolor=INK,
                    elinewidth=1.0, capsize=3.5, capthick=1.0, zorder=6)

    for b in bars:
        off = b["ci"] + 0.03 * span
        ax.text(b["x"], b["mean"] + (off if b["mean"] >= 0 else -off),
                f"{b['mean']:+.2f}", ha="center",
                va="bottom" if b["mean"] >= 0 else "top",
                fontsize=11.5, color=INK, fontweight=BOLD, zorder=7,
                bbox=dict(boxstyle="round,pad=0.12", fc=SURFACE, ec="none", alpha=0.75))
        # how much of the set moves significantly under this contrast
        ax.text(b["x"], 0.012, f"{b['sig'].sum()}",
                transform=ax.get_xaxis_transform(), ha="center", va="bottom",
                fontsize=10.5, color=INK, fontweight=BOLD, zorder=7)

    # section labels under the axis (gene numbers are given in the legend)
    for label, xa, xb, n in section_spans:
        mid = (xa + xb) / 2
        ax.text(mid, -0.115, f"{label} genes", transform=
                ax.get_xaxis_transform(), ha="center", va="top",
                fontsize=14.5, color=INK, fontweight=BOLD)

    ax.set_xticks([b["x"] for b in bars])
    ax.set_xticklabels([b["contrast"] for b in bars], fontsize=13.5,
                       color=INK, fontweight=BOLD)
    ax.tick_params(axis="x", length=0, pad=4)
    ax.set_xlim(-0.7, bars[-1]["x"] + 0.7)
    ax.set_ylabel("log$_2$(fold change) vs DMSO", fontsize=14, color=INK, fontweight=BOLD)

    handles = [plt.Line2D([], [], marker="o", linestyle="", markersize=9,
                          color=CONTRAST_COLOR[c], label=c)
               for c in CONTRASTS]
    handles.append(plt.Line2D([], [], marker="o", linestyle="", markersize=9,
                              color=NS_GREY, label=f"padj ≥ {ALPHA}"))
    leg = ax.legend(handles=handles, loc="upper left", bbox_to_anchor=(1.01, 1.0),
                    frameon=False, fontsize=12, handletextpad=0.5,
                    labelspacing=0.6, borderpad=0.2)
    leg.set_zorder(7)
    for t in leg.get_texts():
        t.set_color(INK)
        t.set_fontweight(BOLD)

    ax.yaxis.grid(True, color="#f0f0f0", linewidth=0.8, zorder=0)
    ax.set_axisbelow(True)
    for side in ("top", "right", "bottom"):
        ax.spines[side].set_visible(False)
    ax.spines["left"].set_color("#c8c8c8")
    ax.spines["left"].set_linewidth(0.8)
    ax.tick_params(axis="y", colors=INK, labelsize=13, length=3, width=0.9)
    for t in ax.get_yticklabels():
        t.set_fontweight(BOLD)

    fig.tight_layout()
    stem = OUT_DIR / f"CS_log2FC_sections_{tag}"
    fig.savefig(f"{stem}.pdf")
    fig.savefig(f"{stem}.png", dpi=300)
    plt.close(fig)

    with open(f"{stem}.tsv", "w") as fh:
        fh.write("section\tcontrast\tn\tmean_log2FC\tmedian_log2FC\tn_padj_lt_0.05\n")
        for b in bars:
            fh.write(f"{b['section']}\t{b['contrast']}\t{len(b['vals'])}\t"
                     f"{b['vals'].mean():.4f}\t{np.median(b['vals']):.4f}\t{b['sig'].sum()}\n")

    print(f"{tag}: " + " | ".join(
        f"{b['section']} {b['contrast']} {b['vals'].mean():+.2f} "
        f"({b['sig'].sum()}/{len(b['vals'])} sig)" for b in bars))
    return Path(f"{stem}.pdf")


def main() -> None:
    OUT_DIR.mkdir(exist_ok=True)
    for tag, sections in FIGURES:
        draw(tag, sections)


if __name__ == "__main__":
    main()
