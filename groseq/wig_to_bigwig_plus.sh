#!/bin/bash
#SBATCH -p short
#SBATCH -c 4
#SBATCH -N 1
#SBATCH -t 0-02:00
#SBATCH --mem=32G
#SBATCH -o bigwig_plus_%j.out
#SBATCH -e bigwig_plus_%j.err

set -euo pipefail
set -x

module load conda/miniforge3
conda activate wigToBigWig

: "${OUTPUT_DIR:?OUTPUT_DIR is required}"
: "${CHROM_SIZES:?CHROM_SIZES is required}"

cd "${OUTPUT_DIR}"

wigToBigWig EtOH_plus.wig "${CHROM_SIZES}" EtOH_plus.wig.bw
wigToBigWig DHT_0.5h_plus.wig "${CHROM_SIZES}" DHT_0.5h_plus.wig.bw
wigToBigWig DHT_2h_plus.wig "${CHROM_SIZES}" DHT_2h_plus.wig.bw
