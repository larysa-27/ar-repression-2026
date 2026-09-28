#!/bin/bash

set -euo pipefail

module purge
module load conda/miniforge3/24.11.3-0
conda activate deeptools

matrix_path="${1:-matrix_VCaP+48hDHT+24hENZ.gz}"
plot_dir="${2:-plots}"
sample_labels_csv="${3:-}"
region_labels_csv="${4:-}"
colors_csv="${5:-}"

if [[ ! -f "$matrix_path" ]]; then
    echo "Matrix not found: $matrix_path" >&2
    echo "Usage: bash $0 [matrix_path] [plot_dir] [sample1,sample2] [group1,group2] [color1,color2]" >&2
    exit 1
fi

script_dir=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
repo_root=$(cd "${script_dir}/../../.." && pwd)
pretty_group_script="${repo_root}/re-plot/plot_profile_from_deeptools_matrix.py"
pretty_sample_script="${repo_root}/re-plot/plot_profile_per_sample_from_deeptools_matrix.py"

if [[ ! -f "$pretty_group_script" || ! -f "$pretty_sample_script" ]]; then
    echo "Could not find custom plotting scripts under ${repo_root}/re-plot" >&2
    exit 1
fi

mkdir -p "$plot_dir"

matrix_name=$(basename "$matrix_path")
matrix_stem="${matrix_name%.gz}"

meta_tsv=$(python - "$matrix_path" "$sample_labels_csv" "$region_labels_csv" "$colors_csv" <<'PY'
import csv
import gzip
import json
import re
import sys
from pathlib import Path

palette = [
    "darkcyan",
    "orchid",
    "royalblue",
    "firebrick",
    "darkorange",
    "seagreen",
    "goldenrod",
    "slateblue",
]

matrix_path = Path(sys.argv[1])
sample_labels_csv = sys.argv[2].strip()
region_labels_csv = sys.argv[3].strip()
colors_csv = sys.argv[4].strip()

with gzip.open(matrix_path, "rt") as handle:
    header = json.loads(handle.readline().strip()[1:])

sample_count = len(header["sample_boundaries"]) - 1
group_count = len(header["group_boundaries"]) - 1

stem = matrix_path.name.removesuffix(".gz")
tokens = [token for token in re.split(r"[_+]+", stem.replace("matrix_", "")) if token]

def parse_csv(text, count, prefix):
    if text:
        values = [item.strip() for item in text.split(",") if item.strip()]
    else:
        values = []
    if not values:
        if prefix == "sample":
            values = tokens[:count]
            if len(values) < count:
                values.extend(f"Sample {i}" for i in range(len(values) + 1, count + 1))
        else:
            values = [f"Group {i}" for i in range(1, count + 1)]
    if len(values) != count:
        raise SystemExit(f"Expected {count} {prefix} labels, got {len(values)}: {values}")
    return values

sample_labels = parse_csv(sample_labels_csv, sample_count, "sample")
region_labels = parse_csv(region_labels_csv, group_count, "group")

if colors_csv:
    colors = [item.strip() for item in colors_csv.split(",") if item.strip()]
else:
    colors = palette[:]
while len(colors) < max(sample_count, group_count):
    colors.extend(palette)

sample_colors = colors[:sample_count]
group_colors = colors[:group_count]

writer = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
writer.writerow(["sample_labels", *sample_labels])
writer.writerow(["region_labels", *region_labels])
writer.writerow(["sample_colors", *sample_colors])
writer.writerow(["group_colors", *group_colors])
PY
)

mapfile -t meta_lines <<< "$meta_tsv"

parse_meta_line() {
    local line="$1"
    IFS=$'\t' read -r -a fields <<< "$line"
    printf '%s\n' "${fields[@]:1}"
}

mapfile -t sample_labels < <(parse_meta_line "${meta_lines[0]}")
mapfile -t region_labels < <(parse_meta_line "${meta_lines[1]}")
mapfile -t sample_colors < <(parse_meta_line "${meta_lines[2]}")
mapfile -t group_colors < <(parse_meta_line "${meta_lines[3]}")

python "$pretty_group_script" \
    -m "$matrix_path" \
    -o "${plot_dir}/Profile_${matrix_stem}_custom_per_group.pdf" \
    --samples-label "${sample_labels[@]}" \
    --regions-label "${region_labels[@]}" \
    --colors "${sample_colors[@]}" \
    --ref-point-label ""

python "$pretty_sample_script" \
    -m "$matrix_path" \
    -o "${plot_dir}/Profile_${matrix_stem}_custom_per_sample.pdf" \
    --samples-label "${sample_labels[@]}" \
    --regions-label "${region_labels[@]}" \
    --colors "${group_colors[@]}" \
    --ref-point-label "" \
    --y-max 2.3

echo "Saved ${plot_dir}/Profile_${matrix_stem}_custom_per_group.pdf"
echo "Saved ${plot_dir}/Profile_${matrix_stem}_custom_per_sample.pdf"
