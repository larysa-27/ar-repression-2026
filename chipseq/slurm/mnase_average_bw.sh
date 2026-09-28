#!/bin/bash
#SBATCH -p short
#SBATCH -c 2
#SBATCH -N 1
#SBATCH -t 0-00:30
#SBATCH --mem=8G
#SBATCH -o mnase_average_%j.out
#SBATCH -e mnase_average_%j.err

set -euo pipefail

if [[ $# -lt 2 || $# -gt 3 ]]; then
    echo "Usage: sbatch $0 <sample_manifest.tsv> <chrom_sizes_file> [output_dir]" >&2
    exit 1
fi

sample_manifest=$1
chrom_sizes=$2
output_dir=${3:-results/mnase/tracks}
mkdir -p "$output_dir"

module load conda/miniforge3

while IFS=$'\t' read -r sample_name output_prefix replicate_bw_1 replicate_bw_2; do
    if [[ $sample_name == "sample_name" ]]; then
        continue
    fi

    conda activate wiggletools
    wiggletools mean "$replicate_bw_1" "$replicate_bw_2" > "${output_dir}/${output_prefix}.wig"

    conda activate wigToBigWig
    wigToBigWig "${output_dir}/${output_prefix}.wig" "$chrom_sizes" "${output_dir}/${output_prefix}.wig.bw"
done < "$sample_manifest"
