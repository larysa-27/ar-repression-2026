#!/usr/bin/env python3

from __future__ import annotations

import argparse
import gzip
import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description=(
            "Plot a deepTools reference-point matrix as a single profile axis "
            "with one line per region group. This is useful for replacing the "
            "small profile plots above heatmaps."
        )
    )
    parser.add_argument("-m", "--matrix", type=Path, required=True, help="Input matrix .gz")
    parser.add_argument("-o", "--output", type=Path, required=True, help="Output figure path")
    parser.add_argument(
        "--regions-label",
        nargs="+",
        required=True,
        help="Legend labels in region-group order.",
    )
    parser.add_argument(
        "--colors",
        nargs="+",
        required=True,
        help="Line colors in region-group order.",
    )
    parser.add_argument(
        "--title",
        default="",
        help="Optional title shown above the axis.",
    )
    parser.add_argument(
        "--sample-index",
        type=int,
        default=1,
        help="1-based sample track index to plot from a multi-sample matrix.",
    )
    parser.add_argument(
        "--ref-point-label",
        default="",
        help="Label shown at the central reference point.",
    )
    parser.add_argument(
        "--y-max",
        type=float,
        default=None,
        help="Optional y-axis upper limit.",
    )
    parser.add_argument(
        "--width",
        type=float,
        default=1.15,
        help="Figure width in inches.",
    )
    parser.add_argument(
        "--height",
        type=float,
        default=0.95,
        help="Figure height in inches.",
    )
    parser.add_argument(
        "--font-size",
        type=float,
        default=7.0,
        help="Base font size for title, ticks, and legend.",
    )
    parser.add_argument(
        "--line-width",
        type=float,
        default=1.2,
        help="Line width for the profile curves.",
    )
    return parser.parse_args()


def load_matrix(matrix_path: Path) -> tuple[dict, np.ndarray]:
    with gzip.open(matrix_path, "rt") as handle:
        header = json.loads(handle.readline().strip()[1:])
        rows = []
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            rows.append([float(value) for value in fields[6:]])
    return header, np.asarray(rows, dtype=float)


def validate_count(values: list[str], expected: int, what: str) -> None:
    if len(values) != expected:
        raise ValueError(f"Expected {expected} {what}, got {len(values)}.")


def build_x_coordinates(header: dict, sample_bins: int) -> tuple[np.ndarray, list[float], list[str | None]]:
    upstream = int(header["upstream"][0])
    downstream = int(header["downstream"][0])
    bin_size = int(header["bin size"][0])
    x_values = np.arange(sample_bins) * bin_size - upstream + (bin_size / 2)
    tick_positions = [-upstream, 0, downstream]
    tick_labels = [f"-{upstream // 1000} kb", None, f"+{downstream // 1000} kb"]
    return x_values, tick_positions, tick_labels


def compute_overlay_profiles(
    header: dict,
    matrix_values: np.ndarray,
    sample_index: int,
) -> list[np.ndarray]:
    sample_bounds = header["sample_boundaries"]
    group_bounds = header["group_boundaries"]

    sample_ranges = list(zip(sample_bounds[:-1], sample_bounds[1:]))
    group_ranges = list(zip(group_bounds[:-1], group_bounds[1:]))

    if sample_index < 1 or sample_index > len(sample_ranges):
        raise ValueError(
            f"Sample index {sample_index} is out of range for {len(sample_ranges)} sample tracks."
        )

    col_start, col_end = sample_ranges[sample_index - 1]
    profiles: list[np.ndarray] = []
    for row_start, row_end in group_ranges:
        profiles.append(np.nanmean(matrix_values[row_start:row_end, col_start:col_end], axis=0))
    return profiles


def plot_profiles(
    x_values: np.ndarray,
    profiles: list[np.ndarray],
    region_labels: list[str],
    colors: list[str],
    title: str,
    ref_point_label: str,
    output_path: Path,
    y_max: float | None,
    tick_positions: list[float],
    tick_labels: list[str | None],
    width: float,
    height: float,
    font_size: float,
    line_width: float,
) -> None:
    plt.style.use("seaborn-v0_8-white")
    fig, ax = plt.subplots(figsize=(width, height))

    handles = []
    for profile, label, color in zip(profiles, region_labels, colors):
        line = ax.plot(
            x_values,
            profile,
            color=color,
            linewidth=line_width,
            label=label,
        )[0]
        handles.append(line)

    ax.axvline(0, color="0.45", linewidth=0.8, linestyle="--")
    ax.set_xlim(x_values[0], x_values[-1])
    ax.set_xticks(tick_positions)
    ax.set_xticklabels([tick_labels[0], ref_point_label, tick_labels[2]], fontsize=font_size)
    ax.tick_params(axis="y", labelsize=font_size - 0.5)
    ax.tick_params(axis="x", labelsize=font_size - 0.5)
    ax.spines["top"].set_visible(True)
    ax.spines["right"].set_visible(True)
    ax.spines["left"].set_linewidth(0.8)
    ax.spines["right"].set_linewidth(0.8)
    ax.spines["top"].set_linewidth(0.8)
    ax.spines["bottom"].set_linewidth(0.8)
    ax.grid(False)

    if title:
        ax.set_title(title, fontsize=font_size + 0.5, pad=2)
    if y_max is not None:
        ax.set_ylim(top=y_max)

    ax.legend(
        handles=handles,
        labels=region_labels,
        loc="upper right",
        fontsize=font_size - 1,
        frameon=False,
        handlelength=1.8,
        borderaxespad=0.2,
        labelspacing=0.25,
    )
    fig.tight_layout(pad=0.2)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(output_path, dpi=300)
    plt.close(fig)


def main() -> None:
    args = parse_args()
    header, matrix_values = load_matrix(args.matrix)
    profiles = compute_overlay_profiles(header, matrix_values, args.sample_index)
    validate_count(args.regions_label, len(profiles), "region labels")
    validate_count(args.colors, len(profiles), "colors")

    sample_bounds = header["sample_boundaries"]
    sample_bins = sample_bounds[1] - sample_bounds[0]
    x_values, tick_positions, tick_labels = build_x_coordinates(header, sample_bins)

    plot_profiles(
        x_values=x_values,
        profiles=profiles,
        region_labels=args.regions_label,
        colors=args.colors,
        title=args.title,
        ref_point_label=args.ref_point_label,
        output_path=args.output,
        y_max=args.y_max,
        tick_positions=tick_positions,
        tick_labels=tick_labels,
        width=args.width,
        height=args.height,
        font_size=args.font_size,
        line_width=args.line_width,
    )
    print(f"Saved {args.output}")


if __name__ == "__main__":
    main()
