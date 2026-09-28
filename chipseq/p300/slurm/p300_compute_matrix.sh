#!/bin/bash
#SBATCH -p short
#SBATCH -c 4
#SBATCH -N 1
#SBATCH -t 0-02:00
#SBATCH --mem=16G
#SBATCH -o p300_matrix_%x_%j.out
#SBATCH -e p300_matrix_%x_%j.err

set -euo pipefail

if [[ $# -lt 5 ]]; then
    echo "Usage: sbatch --job-name=<name> $0 <output_dir> <output_prefix> <regions_csv> <bigwig1> <bigwig2> [bigwig3 ...]" >&2
    exit 1
fi

output_dir=$1
output_prefix=$2
regions_csv=$3
shift 3
bigwigs=("$@")

IFS=',' read -r -a regions <<< "$regions_csv"

module load conda/miniforge3
conda activate deeptools
mkdir -p "$output_dir"
output_base="${output_dir}/${output_prefix}"

computeMatrix reference-point \
    --referencePoint center \
    -b 2000 \
    -a 2000 \
    -R "${regions[@]}" \
    -S "${bigwigs[@]}" \
    --skipZeros \
    -o "${output_base}.gz" \
    --outFileNameMatrix "${output_base}.gz.tab" \
    --outFileSortedRegions "${output_base}.gz.bed" \
    --missingDataAsZero
