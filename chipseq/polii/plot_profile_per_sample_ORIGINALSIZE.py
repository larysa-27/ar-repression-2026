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
            "Plot deepTools computeMatrix output with one panel per sample "
            "and one line per region group."
        )
    )
    parser.add_argument("-m", "--matrix", type=Path, required=True, help="Input matrix .gz")
    parser.add_argument("-o", "--output", type=Path, required=True, help="Output figure path")
    parser.add_argument(
        "--samples-label",
        nargs="+",
        required=True,
        help="Panel labels in sample order.",
    )
    parser.add_argument(
        "--regions-label",
        nargs="+",
        required=True,
        help="Line labels in region-group order.",
    )
    parser.add_argument(
        "--colors",
        nargs="+",
        required=True,
        help="Line colors in region-group order.",
    )
    parser.add_argument(
        "--ref-point-label",
        default="",
        help="Label shown at the central reference point.",
    )
    parser.add_argument(
        "--hide-sample-titles",
        action="store_true",
        help="Hide the panel titles above each sample.",
    )
    parser.add_argument(
        "--hide-x-tick-labels",
        action="store_true",
        help="Hide the x-axis tick labels such as -2 kb and +2 kb.",
    )
    parser.add_argument("--y-max", type=float, default=None, help="Optional y-axis upper limit.")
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


def compute_profiles_per_sample(
    header: dict,
    matrix_values: np.ndarray,
) -> tuple[list[tuple[int, int]], list[np.ndarray]]:
    sample_bounds = header["sample_boundaries"]
    group_bounds = header["group_boundaries"]

    sample_ranges = list(zip(sample_bounds[:-1], sample_bounds[1:]))
    group_ranges = list(zip(group_bounds[:-1], group_bounds[1:]))

    profiles: list[np.ndarray] = []
    for col_start, col_end in sample_ranges:
        sample_profiles = []
        for row_start, row_end in group_ranges:
            sample_profiles.append(
                np.nanmean(matrix_values[row_start:row_end, col_start:col_end], axis=0)
            )
        profiles.append(np.asarray(sample_profiles))
    return sample_ranges, profiles


def plot_profiles(
    x_values: np.ndarray,
    profiles: list[np.ndarray],
    sample_labels: list[str],
    region_labels: list[str],
    colors: list[str],
    ref_point_label: str,
    output_path: Path,
    y_max: float | None,
    tick_positions: list[float],
    tick_labels: list[str | None],
    hide_sample_titles: bool,
    hide_x_tick_labels: bool,
) -> None:
    figure_width = max(6.0, 2.8 * len(sample_labels) + 1.5)   # was 2.45/1.1 -> 511 pt wide
    fig, axes = plt.subplots(1, len(sample_labels), figsize=(figure_width, 3.2), sharey=True)   # 3.2 not 3.7 -> 230 pt tall
    if len(sample_labels) == 1:
        axes = [axes]

    line_handles = []
    for ax, sample_label, sample_profiles in zip(axes, sample_labels, profiles):
        for index, (region_label, color) in enumerate(zip(region_labels, colors)):
            line = ax.plot(
                x_values,
                sample_profiles[index],
                color=color,
                linewidth=2,
                label=region_label,
            )[0]
            if len(line_handles) < len(region_labels):
                line_handles.append(line)

        ax.axvline(0, color="0.35", linewidth=1, linestyle="--")
        if not hide_sample_titles:
            ax.set_title(sample_label, fontsize=20, color="black")
        ax.set_xlim(x_values[0], x_values[-1])
        ax.set_xticks(tick_positions)
        if hide_x_tick_labels:
            ax.set_xticklabels(["", "", ""])
        else:
            ax.set_xticklabels(
                [tick_labels[0], ref_point_label, tick_labels[2]],
                fontsize=20,
                color="black",
            )
        ax.grid(False)
        for spine in ax.spines.values():
            spine.set_visible(True)
            spine.set_linewidth(1.0)
            spine.set_color("black")
        ax.tick_params(axis="x", labelsize=22, colors="black")
        ax.tick_params(axis="y", labelsize=22, colors="black")
        if y_max is not None:
            ax.set_ylim(top=y_max)

    axes[0].set_ylabel("BPM", fontsize=20, color="black")
    fig.legend(
        handles=line_handles,
        labels=region_labels,
        loc="center left",
        bbox_to_anchor=(0.99, 0.5),
        frameon=False,
        fontsize=20,
        labelcolor="black",
    )
    fig.tight_layout(rect=(0, 0, 0.9, 1))
    output_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(output_path, dpi=300)
    plt.close(fig)


def main() -> None:
    args = parse_args()
    header, matrix_values = load_matrix(args.matrix)

    sample_ranges, profiles = compute_profiles_per_sample(header, matrix_values)
    group_count = len(profiles[0])
    validate_count(args.samples_label, len(sample_ranges), "sample labels")
    validate_count(args.regions_label, group_count, "region labels")
    validate_count(args.colors, group_count, "colors")

    x_values, tick_positions, tick_labels = build_x_coordinates(
        header, sample_ranges[0][1] - sample_ranges[0][0]
    )

    plt.style.use("seaborn-v0_8-whitegrid")
    plot_profiles(
        x_values=x_values,
        profiles=profiles,
        sample_labels=args.samples_label,
        region_labels=args.regions_label,
        colors=args.colors,
        ref_point_label=args.ref_point_label,
        output_path=args.output,
        y_max=args.y_max,
        tick_positions=tick_positions,
        tick_labels=tick_labels,
        hide_sample_titles=args.hide_sample_titles,
        hide_x_tick_labels=args.hide_x_tick_labels,
    )
    print(f"Saved {args.output}")


if __name__ == "__main__":
    main()
