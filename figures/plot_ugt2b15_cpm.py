#!/usr/bin/env python3
"""Plot UGT2B15 CPM per condition for the 9DK3P7 VCaP RNA-seq set.

Sample -> condition mapping is read from the mapping-stats filenames, which
encode `9DK3P7_<n>_<n>_VC_<medium>_<treatment>_<rep>.tsv`. One figure per
medium (FBS, CS).
"""

import re
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

# gene symbol to plot; override on the command line, e.g. `python3 plot_ugt2b15_cpm.py KLK3`
GENE = sys.argv[1] if len(sys.argv) > 1 else "UGT2B15"

RESULTS_DIR = Path(__file__).resolve().parent
MATRIX = RESULTS_DIR / "9DK3P7-expression-matrix.tsv"
STATS_DIR = RESULTS_DIR / "9DK3P7_mapping-stats"
OUT_DIR = RESULTS_DIR / "plots"

TREATMENT_ORDER = ["DMSO", "Enz", "ARD", "DHT"]
# validated categorical palette (dataviz six-checks, light surface)
TREATMENT_COLOR = {
    "DMSO": "#4C6EF5",
    "Enz": "#0E9594",
    "ARD": "#B14BD8",
    "DHT": "#E8590C",
}
INK = "#1a1a1a"
INK_MUTED = "#6b6b6b"
SURFACE = "#ffffff"

SAMPLE_RE = re.compile(
    r"^(?P<col>9DK3P7_(?P<idx>\d+))_\d+_VC_(?P<medium>FBS|CS)_(?P<treatment>\w+?)_(?P<rep>\d+)$"
)


def load_sample_sheet() -> pd.DataFrame:
    rows = []
    for path in sorted(STATS_DIR.glob("9DK3P7_*.tsv")):
        m = SAMPLE_RE.match(path.stem)
        if not m:
            raise ValueError(f"unrecognised sample name: {path.name}")
        rows.append(
            {
                "column": f"{m['col']}_cpm",
                "sample": path.stem,
                "medium": m["medium"],
                "treatment": m["treatment"],
                "replicate": int(m["rep"]),
            }
        )
    sheet = pd.DataFrame(rows)
    unknown = set(sheet["treatment"]) - set(TREATMENT_ORDER)
    if unknown:
        raise ValueError(f"treatments missing from TREATMENT_ORDER: {sorted(unknown)}")
    return sheet


def load_gene_cpm(sheet: pd.DataFrame) -> pd.DataFrame:
    usecols = ["gene_id", "gene_name"] + sheet["column"].tolist()
    matrix = pd.read_csv(MATRIX, sep="\t", usecols=usecols)
    hit = matrix.loc[matrix["gene_name"] == GENE]
    if len(hit) != 1:
        raise ValueError(f"expected exactly 1 row for {GENE}, found {len(hit)}")

    cpm = hit[sheet["column"]].iloc[0].astype(float)
    tidy = sheet.copy()
    tidy["cpm"] = cpm.to_numpy()
    tidy["gene_id"] = hit["gene_id"].iloc[0]
    return tidy


def plot_medium(tidy: pd.DataFrame, medium: str) -> Path:
    sub = tidy[tidy["medium"] == medium]
    means, sds, ns, points = [], [], [], []
    for treatment in TREATMENT_ORDER:
        vals = sub.loc[sub["treatment"] == treatment, "cpm"].to_numpy()
        means.append(vals.mean())
        # sample SD; only meaningful with >= 3 replicates
        sds.append(vals.std(ddof=1) if vals.size >= 3 else np.nan)
        ns.append(vals.size)
        points.append(vals)

    x = np.arange(len(TREATMENT_ORDER))
    colors = [TREATMENT_COLOR[t] for t in TREATMENT_ORDER]

    fig, ax = plt.subplots(figsize=(4.2, 4.4))
    fig.patch.set_facecolor(SURFACE)
    ax.set_facecolor(SURFACE)

    ax.bar(
        x,
        means,
        width=0.62,
        color=colors,
        edgecolor=SURFACE,
        linewidth=2,  # 2px surface gap between adjacent fills
        zorder=2,
    )
    ax.errorbar(
        x,
        means,
        # upper-only, so the lower cap is not buried inside the bar fill
        yerr=[np.zeros(len(sds)), np.nan_to_num(sds)],
        fmt="none",
        ecolor=INK,
        elinewidth=1.1,
        capsize=4,
        capthick=1.1,
        zorder=3,
    )

    rng = np.random.default_rng(0)
    for xi, vals in zip(x, points):
        jitter = np.linspace(-0.11, 0.11, len(vals)) if len(vals) > 1 else np.array([0.0])
        jitter = jitter + rng.normal(0, 0.012, len(vals))
        ax.scatter(
            xi + jitter,
            vals,
            s=26,
            facecolor="white",
            edgecolor=INK,
            linewidth=1.0,
            zorder=4,
        )

    headroom = 1.22
    ymax = max(np.nanmax(np.array(means) + np.nan_to_num(sds)), max(v.max() for v in points))
    ax.set_ylim(0, ymax * headroom)

    for xi, mean, vals in zip(x, means, points):
        top = max(mean, vals.max())
        ax.text(
            xi,
            top + ymax * 0.045,
            f"{mean:,.0f}" if mean >= 100 else f"{mean:,.1f}",
            ha="center",
            va="bottom",
            fontsize=8.5,
            color=INK,
        )

    ax.set_xticks(x)
    ax.set_xticklabels(
        [f"{t}\n(n={n})" for t, n in zip(TREATMENT_ORDER, ns)], fontsize=9.5, color=INK
    )
    ax.set_ylabel("CPM", fontsize=10, color=INK)
    ax.set_title(f"{GENE} — VCaP, {medium}", fontsize=11.5, color=INK, pad=10)

    ax.yaxis.grid(True, color="#e6e6e6", linewidth=0.8, zorder=0)
    ax.set_axisbelow(True)
    ax.xaxis.grid(False)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_color("#c8c8c8")
        ax.spines[side].set_linewidth(0.8)
    ax.tick_params(axis="both", colors=INK_MUTED, labelsize=9, length=3, width=0.8)
    for label in ax.get_xticklabels():
        label.set_color(INK)

    note = "bars = mean; points = replicates"
    note += "; error bars = SD" if medium == "FBS" else " (n=2, no SD shown)"
    fig.text(0.5, 0.012, note, ha="center", fontsize=7.5, color=INK_MUTED)

    fig.tight_layout(rect=(0, 0.035, 1, 1))
    out_pdf = OUT_DIR / f"{GENE}_CPM_{medium}.pdf"
    fig.savefig(out_pdf)
    fig.savefig(out_pdf.with_suffix(".png"), dpi=300)
    plt.close(fig)
    return out_pdf


def main() -> None:
    OUT_DIR.mkdir(exist_ok=True)
    sheet = load_sample_sheet()
    tidy = load_gene_cpm(sheet)

    tidy_out = OUT_DIR / f"{GENE}_CPM_per_sample.tsv"
    tidy[
        ["sample", "column", "medium", "treatment", "replicate", "gene_id", "cpm"]
    ].to_csv(tidy_out, sep="\t", index=False)

    summary = (
        tidy.groupby(["medium", "treatment"])["cpm"]
        .agg(n="size", mean="mean", sd=lambda v: v.std(ddof=1))
        .reset_index()
    )
    summary["treatment"] = pd.Categorical(
        summary["treatment"], categories=TREATMENT_ORDER, ordered=True
    )
    summary = summary.sort_values(["medium", "treatment"])
    summary_out = OUT_DIR / f"{GENE}_CPM_summary.tsv"
    summary.to_csv(summary_out, sep="\t", index=False, float_format="%.2f")

    for medium in ["FBS", "CS"]:
        print(f"wrote {plot_medium(tidy, medium)}")
    print(f"wrote {tidy_out}")
    print(f"wrote {summary_out}")
    print(summary.to_string(index=False, float_format=lambda v: f"{v:.2f}"))


if __name__ == "__main__":
    main()
