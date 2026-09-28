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
            "Plot selected region groups from a deepTools computeMatrix output "
            "with one panel per chosen group and a shared legend outside the axes."
        )
    )
    parser.add_argument(
        "-m",
        "--matrix",
        type=Path,
        required=True,
        help="Path to the deepTools computeMatrix .gz file.",
    )
    parser.add_argument(
        "-o",
        "--output",
        type=Path,
        required=True,
        help="Output figure path.",
    )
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
        help="Display labels for the selected region groups, in the same order as --group-indices.",
    )
    parser.add_argument(
        "--group-indices",
        nargs="+",
        type=int,
        required=True,
        help="1-based region-group indices to plot, for example: 1 2 4",
    )
    parser.add_argument(
        "--colors",
        nargs="+",
        required=True,
        help="Line colors in sample order.",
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


def build_x_coordinates(header: dict, sample_bins: int) -> tuple[np.ndarray, list[float], list[str]]:
    upstream = int(header["upstream"][0])
    downstream = int(header["downstream"][0])
    bin_size = int(header["bin size"][0])
    x_values = np.arange(sample_bins) * bin_size - upstream + (bin_size / 2)
    tick_positions = [-upstream, 0, downstream]
    tick_labels = [f"-{upstream // 1000} kb", None, f"+{downstream // 1000} kb"]
    return x_values, tick_positions, tick_labels


def compute_group_profiles(
    matrix_values: np.ndarray,
    sample_ranges: list[tuple[int, int]],
    group_ranges: list[tuple[int, int]],
    selected_group_indices: list[int],
) -> list[np.ndarray]:
    profiles: list[np.ndarray] = []
    for group_index in selected_group_indices:
        row_start, row_end = group_ranges[group_index]
        group_profiles = []
        for col_start, col_end in sample_ranges:
            group_profiles.append(
                np.nanmean(matrix_values[row_start:row_end, col_start:col_end], axis=0)
            )
        profiles.append(np.asarray(group_profiles))
    return profiles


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

        ax.axvline(0, color="0.35", linewidth=1, linestyle="--")
        ax.set_title(region_label, fontsize=20, color="black")
        ax.set_xlim(x_values[0], x_values[-1])
        ax.set_xticks(tick_positions)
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
        ax.tick_params(axis="x", labelsize=20, colors="black")
        ax.tick_params(axis="y", labelsize=20, colors="black")
        if y_max is not None:
            ax.set_ylim(top=y_max)

    axes[0].set_ylabel("BPM", fontsize=20, color="black")
    fig.legend(
        handles=line_handles,
        labels=sample_labels,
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

    sample_bounds = header["sample_boundaries"]
    group_bounds = header["group_boundaries"]
    sample_ranges = list(zip(sample_bounds[:-1], sample_bounds[1:]))
    group_ranges = list(zip(group_bounds[:-1], group_bounds[1:]))

    validate_count(args.samples_label, len(sample_ranges), "sample labels")
    validate_count(args.colors, len(sample_ranges), "colors")
    validate_count(args.regions_label, len(args.group_indices), "region labels")

    zero_based_group_indices = []
    for group_index in args.group_indices:
        if group_index < 1 or group_index > len(group_ranges):
            raise ValueError(
                f"Group index {group_index} is out of range for {len(group_ranges)} groups."
            )
        zero_based_group_indices.append(group_index - 1)

    x_values, tick_positions, tick_labels = build_x_coordinates(
        header,
        sample_ranges[0][1] - sample_ranges[0][0],
    )
    profiles = compute_group_profiles(
        matrix_values=matrix_values,
        sample_ranges=sample_ranges,
        group_ranges=group_ranges,
        selected_group_indices=zero_based_group_indices,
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
    )
    print(f"Saved {args.output}")


if __name__ == "__main__":
    main()
