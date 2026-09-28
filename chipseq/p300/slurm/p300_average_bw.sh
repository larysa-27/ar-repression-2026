#!/bin/bash
#SBATCH -p short
#SBATCH -c 2
#SBATCH -N 1
#SBATCH -t 0-01:00
#SBATCH --mem=8G
#SBATCH -o p300_average_%j.out
#SBATCH -e p300_average_%j.err

set -euo pipefail

if [[ $# -lt 1 || $# -gt 3 ]]; then
    echo "Usage: sbatch $0 <sample_manifest.tsv> [chrom_sizes_path_or_url] [output_dir]" >&2
    exit 1
fi

sample_manifest=$1
chrom_sizes_input=${2:-http://hgdownload.soe.ucsc.edu/goldenPath/hg19/bigZips/hg19.chrom.sizes}
output_dir=${3:-results/tracks}

module load conda/miniforge3
mkdir -p "$output_dir"

chrom_sizes_file="$chrom_sizes_input"
cleanup_file=""

if [[ "$chrom_sizes_input" == http://* || "$chrom_sizes_input" == https://* ]]; then
    chrom_sizes_file=$(mktemp "${TMPDIR:-/tmp}/hg19.chrom.sizes.XXXXXX")
    cleanup_file="$chrom_sizes_file"

    if command -v curl >/dev/null 2>&1; then
        curl -L "$chrom_sizes_input" -o "$chrom_sizes_file"
    elif command -v wget >/dev/null 2>&1; then
        wget -O "$chrom_sizes_file" "$chrom_sizes_input"
    else
        echo "Need curl or wget to download chrom sizes from URL" >&2
        exit 1
    fi
fi

trap '[[ -n "$cleanup_file" ]] && rm -f "$cleanup_file"' EXIT

while IFS=$'\t' read -r sample_name output_prefix replicate_bw_1 replicate_bw_2 replicate_bw_3; do
    if [[ $sample_name == "sample_name" ]]; then
        continue
    fi

    conda activate wiggletools
    wiggletools mean "$replicate_bw_1" "$replicate_bw_2" "$replicate_bw_3" > "${output_dir}/${output_prefix}.wig"

    conda activate wigToBigWig
    wigToBigWig "${output_dir}/${output_prefix}.wig" "$chrom_sizes_file" "${output_dir}/${output_prefix}.wig.bw"
done < "$sample_manifest"
