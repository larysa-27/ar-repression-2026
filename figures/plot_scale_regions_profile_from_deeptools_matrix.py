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
            "Plot deepTools scale-regions matrices with one panel per region group "
            "and sample tracks as lines."
        )
    )
    parser.add_argument("-m", "--matrix", type=Path, required=True, help="Input matrix .gz")
    parser.add_argument("-o", "--output", type=Path, required=True, help="Output figure path")
    parser.add_argument(
        "--samples-label",
        nargs="+",
        required=True,
        help="Sample labels in matrix order.",
    )
    parser.add_argument(
        "--regions-label",
        nargs="+",
        required=True,
        help="Region-group labels in matrix order.",
    )
    parser.add_argument(
        "--colors",
        nargs="+",
        required=True,
        help="Line colors in sample order.",
    )
    parser.add_argument(
        "--start-label",
        default="TSS",
        help="Label for the 5' boundary of the scaled region.",
    )
    parser.add_argument(
        "--end-label",
        default="TES",
        help="Label for the 3' boundary of the scaled region.",
    )
    parser.add_argument(
        "--reverse-x",
        action="store_true",
        help="Reverse the x-axis, useful for minus-strand plots.",
    )
    parser.add_argument(
        "--y-max",
        type=float,
        default=None,
        help="Optional y-axis upper limit.",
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


def compute_profiles(
    header: dict,
    matrix_values: np.ndarray,
) -> tuple[list[tuple[int, int]], list[np.ndarray]]:
    sample_bounds = header["sample_boundaries"]
    group_bounds = header["group_boundaries"]

    sample_ranges = list(zip(sample_bounds[:-1], sample_bounds[1:]))
    group_ranges = list(zip(group_bounds[:-1], group_bounds[1:]))

    profiles: list[np.ndarray] = []
    for row_start, row_end in group_ranges:
        group_profiles = []
        for col_start, col_end in sample_ranges:
            group_profiles.append(
                np.nanmean(matrix_values[row_start:row_end, col_start:col_end], axis=0)
            )
        profiles.append(np.asarray(group_profiles))
    return sample_ranges, profiles


def build_scale_region_axis(header: dict, sample_bins: int) -> tuple[np.ndarray, list[float]]:
    upstream = int(header["upstream"][0])
    downstream = int(header["downstream"][0])
    body = int(header["body"][0])
    total = upstream + body + downstream

    x_values = np.linspace(0, total, sample_bins, endpoint=False)
    tick_positions = [upstream, upstream + body]
    return x_values, tick_positions


def plot_profiles(
    x_values: np.ndarray,
    profiles: list[np.ndarray],
    sample_labels: list[str],
    region_labels: list[str],
    colors: list[str],
    output_path: Path,
    y_max: float | None,
    tick_positions: list[float],
    start_label: str,
    end_label: str,
    reverse_x: bool,
) -> None:
    figure_width = max(6.0, 2.8 * len(region_labels) + 1.5)
    fig, axes = plt.subplots(
        1,
        len(region_labels),
        figsize=(figure_width, 3.2),
        sharey=True,
    )
    if len(region_labels) == 1:
        axes = [axes]

    line_handles = []
    for ax, region_label, group_profiles in zip(axes, region_labels, profiles):
        for index, (sample_label, color) in enumerate(zip(sample_labels, colors)):
            line = ax.plot(
                x_values,
                group_profiles[index],
                color=color,
                linewidth=2,
                label=sample_label,
            )[0]
            if len(line_handles) < len(sample_labels):
                line_handles.append(line)

        ax.set_title(region_label, fontsize=20, color="black")
        ax.set_xticks(tick_positions)
        ax.set_xticklabels([start_label, end_label], fontsize=20, color="black")
        ax.grid(False)
        for spine in ax.spines.values():
            spine.set_visible(True)
            spine.set_linewidth(1.0)
            spine.set_color("black")
        ax.tick_params(axis="x", labelsize=20, colors="black")
        ax.tick_params(axis="y", labelsize=20, colors="black")
        if reverse_x:
            ax.invert_xaxis()
        if y_max is not None:
            ax.set_ylim(top=y_max)

    axes[0].set_ylabel("BPM", fontsize=20, color="black")
    fig.legend(
        handles=line_handles,
        labels=sample_labels,
        loc="center left",
        bbox_to_anchor=(0.99, 0.5),
        frameon=False,
        fontsize=16,
        labelcolor="black",
    )
    fig.tight_layout(rect=(0, 0, 0.9, 1))
    output_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(output_path, dpi=300)
    plt.close(fig)


def main() -> None:
    args = parse_args()
    header, matrix_values = load_matrix(args.matrix)

    sample_ranges, profiles = compute_profiles(header, matrix_values)
    validate_count(args.samples_label, len(sample_ranges), "sample labels")
    validate_count(args.regions_label, len(profiles), "region labels")
    validate_count(args.colors, len(sample_ranges), "colors")

    x_values, tick_positions = build_scale_region_axis(
        header,
        sample_ranges[0][1] - sample_ranges[0][0],
    )

    plt.style.use("seaborn-v0_8-whitegrid")
    plot_profiles(
        x_values=x_values,
        profiles=profiles,
        sample_labels=args.samples_label,
        region_labels=args.regions_label,
        colors=args.colors,
        output_path=args.output,
        y_max=args.y_max,
        tick_positions=tick_positions,
        start_label=args.start_label,
        end_label=args.end_label,
        reverse_x=args.reverse_x,
    )
    print(f"Saved {args.output}")


if __name__ == "__main__":
    main()
