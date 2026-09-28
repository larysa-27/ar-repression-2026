#!/bin/bash
#SBATCH -p short
#SBATCH -c 4
#SBATCH -N 1
#SBATCH -t 0-01:20
#SBATCH --mem=16G
#SBATCH -o ar_vcap_matrix_%x_%j.out
#SBATCH -e ar_vcap_matrix_%x_%j.err

set -euo pipefail

if [[ $# -lt 4 ]]; then
    echo "Usage: sbatch --job-name=<name> $0 <output_dir> <output_prefix> <regions_csv> <bigwig1> [bigwig2 ...]" >&2
    exit 1
fi

output_dir=$1
output_prefix=$2
regions_csv=$3
shift 3
bigwigs=("$@")
mkdir -p "$output_dir"
output_base="${output_dir}/${output_prefix}"

IFS=',' read -r -a regions <<< "$regions_csv"

module load conda/miniforge3
conda activate deeptools

computeMatrix reference-point \
    --referencePoint center \
    -b 2000 \
    -a 2000 \
    -R "${regions[@]}" \
    -S "${bigwigs[@]}" \
    --skipZeros \
    --missingDataAsZero \
    -o "${output_base}.gz" \
    --outFileNameMatrix "${output_base}.gz.tab" \
    --outFileSortedRegions "${output_base}.gz.bed"
