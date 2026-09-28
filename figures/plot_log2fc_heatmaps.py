#!/usr/bin/env python3
"""log2FC heatmaps for the AR site-associated gene sets.

Four figures: {6h, 24h} x {FBS, CS}. Each figure carries two panels -- the
activated set A(I)/A(II) and the repressed set R(I)/R(II) -- sharing three
columns (Enz, ARD, DHT, each vs DMSO) on one diverging log2FC scale.

Two variants are written per figure:
  * `_top`  -- the strongest DHT responders per panel, labels sized for print
  * `_full` -- every gene in the set, small type on a tall page
"""

import csv
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LinearSegmentedColormap, Normalize

RESULTS_DIR = Path(__file__).resolve().parent
DESEQ_DIR = RESULTS_DIR / "deseq2"
OUT_DIR = RESULTS_DIR / "plots"

CONTRASTS = ["Enz", "ARD", "DHT"]
ALPHA = 0.05
TOP_N = 40

FIGURES = [
    ("6h", [("activated", "A(I)", "AR_activated_6h_padj0.05_FC1.5up_252genes.txt"),
            ("repressed", "R(I)", "AR_repressed_6h_padj0.05_FC1.5down_40genes.txt")]),
    ("24h", [("activated", "A(II)", "AR_activated_24h_padj0.05_FC1.5up_447genes.txt"),
             ("repressed", "R(II)", "AR_repressed_24h_padj0.05_FC1.5down_108genes.txt")]),
]

# diverging ramp: deep marine -> warm bone midpoint -> burnt terracotta.
# two hues either side of a neutral centre, lightness symmetric about the middle
DIVERGING = LinearSegmentedColormap.from_list(
    "marine_terracotta",
    ["#0B3D54", "#14688A", "#4E9BB8", "#9CC6D8", "#D8E5EB",
     "#F4F1EC",
     "#F6DCC4", "#E7AE83", "#CE7F4D", "#A9542A", "#75300F"],
)

INK = "#1f2328"
INK_MUTED = "#6b7280"
SURFACE = "#ffffff"
GRID = "#e5e7eb"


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


def build_panel(list_file: str, stats: dict, direction: str, top_n):
    """Rows for one panel: gene names, log2FC matrix, significance mask."""
    genes = [g.strip() for g in open(RESULTS_DIR / list_file) if g.strip()]
    kept = [g for g in genes if all(g in stats[c] for c in CONTRASTS)]

    lfc = np.array([[stats[c][g][0] for c in CONTRASTS] for g in kept])
    padj = np.array([[stats[c][g][1] for c in CONTRASTS] for g in kept])
    sig = np.nan_to_num(padj, nan=1.0) < ALPHA

    dht = lfc[:, CONTRASTS.index("DHT")]
    if top_n is not None and len(kept) > top_n:
        keep_idx = np.argsort(-np.abs(dht))[:top_n]
        kept = [kept[i] for i in keep_idx]
        lfc, sig, dht = lfc[keep_idx], sig[keep_idx], dht[keep_idx]

    # strongest response first: activated descending, repressed ascending
    order = np.argsort(-dht) if direction == "activated" else np.argsort(dht)
    return [kept[i] for i in order], lfc[order], sig[order], len(genes)


def draw(tag: str, medium: str, panels: list, variant: str) -> Path:
    top_n = TOP_N if variant == "top" else None
    stats = {c: load_contrast(DESEQ_DIR / f"{medium}_{c}_vs_DMSO.deseq2.csv")
             for c in CONTRASTS}

    built = []
    for direction, label, list_file in panels:
        names, lfc, sig, n_listed = build_panel(list_file, stats, direction, top_n)
        built.append(dict(direction=direction, label=label, names=names,
                          lfc=lfc, sig=sig, n_listed=n_listed))

    # one shared symmetric scale; saturate the extreme tail so mid-range
    # detail survives next to the very large DHT responses
    allv = np.abs(np.concatenate([b["lfc"].ravel() for b in built]))
    # cap the scale so the small Enz/ARD and repressed-set effects stay visible;
    # the few very large DHT responses saturate (colorbar carries extend arrows)
    vmax = float(np.clip(np.ceil(np.quantile(allv, 0.95) * 2) / 2, 1.5, 3.0))
    norm = Normalize(vmin=-vmax, vmax=vmax)

    if variant == "top":
        row_h, col_w, label_fs, dot = 0.155, 0.52, 7.0, 9.0
    else:
        row_h, col_w, label_fs, dot = 0.052, 0.50, 3.2, 1.6

    pw = col_w * len(CONTRASTS)
    lab_w = 1.05
    gap = 0.55
    top_m, bot_m = 1.2, 1.1
    fig_w = lab_w + pw + gap + lab_w + pw + 0.45
    body_h = max(len(b["names"]) for b in built) * row_h
    fig_h = top_m + body_h + bot_m

    fig = plt.figure(figsize=(fig_w, fig_h))
    fig.patch.set_facecolor(SURFACE)

    for i, b in enumerate(built):
        n = len(b["names"])
        h = n * row_h
        x0 = (lab_w + (lab_w + pw + gap) * i) / fig_w
        y0 = (fig_h - top_m - h) / fig_h          # anchor panels to the top
        ax = fig.add_axes([x0, y0, pw / fig_w, h / fig_h])
        ax.set_facecolor(SURFACE)

        ax.imshow(b["lfc"], cmap=DIVERGING, norm=norm,
                  aspect="auto", interpolation="nearest")

        # padj < 0.05 marked with a dot, tinted to stay visible on its cell
        ys, xs = np.nonzero(b["sig"])
        if len(ys):
            strong = np.abs(b["lfc"][ys, xs]) > 0.55 * vmax
            for mask, color in [(~strong, "#3f3f46"), (strong, "#ffffff")]:
                if mask.any():
                    ax.scatter(xs[mask], ys[mask], s=dot, color=color,
                               alpha=0.85, linewidths=0, zorder=3)

        ax.set_xticks(range(len(CONTRASTS)))
        ax.set_xticklabels(CONTRASTS, fontsize=9, color=INK)
        ax.xaxis.set_ticks_position("top")
        ax.set_yticks(range(n))
        ax.set_yticklabels(b["names"], fontsize=label_fs, color=INK)
        ax.tick_params(length=0, pad=2.5)

        # hairline cell separators
        ax.set_xticks(np.arange(-0.5, len(CONTRASTS), 1), minor=True)
        ax.set_yticks(np.arange(-0.5, n, 1), minor=True)
        if variant == "top":
            ax.grid(which="minor", color=SURFACE, linewidth=0.7)
        ax.tick_params(which="minor", length=0)
        for s in ax.spines.values():
            s.set_color(GRID)
            s.set_linewidth(0.7)

        shown = f"top {n} of {b['n_listed']}" if top_n and n < b["n_listed"] else f"n = {n}"
        ax.set_title(f"{b['label']}   ({shown})", fontsize=10, color=INK, pad=22)

    fig.suptitle(
        f"log$_2$FC vs DMSO — VCaP {medium}, {tag} sites",
        fontsize=12.5, color=INK, y=1 - 0.34 / fig_h,
    )

    cax = fig.add_axes([0.5 - 1.1 / fig_w, 0.56 / fig_h, 2.2 / fig_w, 0.11 / fig_h])
    cb = fig.colorbar(plt.cm.ScalarMappable(norm=norm, cmap=DIVERGING),
                      cax=cax, orientation="horizontal", extend="both")
    cax.set_title("log$_2$FC vs DMSO", fontsize=8.5, color=INK, pad=4)
    cb.ax.tick_params(labelsize=7.5, colors=INK_MUTED, length=2.5, width=0.7)
    cb.outline.set_visible(False)

    fig.text(0.5, 0.16 / fig_h,
             f"dot = padj < {ALPHA};  colour saturates beyond ±{vmax:g};  "
             f"rows ordered by DHT log$_2$FC",
             ha="center", fontsize=7.5, color=INK_MUTED)

    stem = OUT_DIR / f"heatmap_log2FC_{tag}_{medium}_{variant}"
    fig.savefig(f"{stem}.pdf", bbox_inches="tight")
    fig.savefig(f"{stem}.png", dpi=300, bbox_inches="tight")
    plt.close(fig)

    print(f"  {tag:3s} {medium:3s} {variant:4s}: "
          + " | ".join(f"{b['label']} {len(b['names'])} rows" for b in built)
          + f" | scale ±{vmax:g} | {fig_w:.1f}x{fig_h:.1f} in")
    return Path(f"{stem}.pdf")


def main() -> None:
    OUT_DIR.mkdir(exist_ok=True)
    for tag, panels in FIGURES:
        for medium in ["FBS", "CS"]:
            for variant in ["top", "full"]:
                draw(tag, medium, panels, variant)


if __name__ == "__main__":
    main()
