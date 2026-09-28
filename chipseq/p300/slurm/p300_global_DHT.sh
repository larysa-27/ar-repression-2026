#!/bin/bash
#SBATCH -p short
#SBATCH -c 4
#SBATCH -N 1
#SBATCH -t 0-02:00
#SBATCH --mem=16G
#SBATCH -o results/logs/p300_global_DHT_%j.out
#SBATCH -e results/logs/p300_global_DHT_%j.err

set -euo pipefail

module load conda/miniforge3
conda activate deeptools

mkdir -p results/matrices results/logs

computeMatrix reference-point \
    --referencePoint center \
    -b 2000 \
    -a 2000 \
    -R ${PROJECT_ROOT}/p300/MACS3/VC_p300_DHT_merged.bed \
    -S results/tracks/p300_VCaP_DMSO.wig.bw results/tracks/p300_VCaP_Enz.wig.bw results/tracks/p300_VCaP_DHT.wig.bw \
    --skipZeros \
    -o results/matrices/matrix_p300_global_DHT.gz \
    --outFileNameMatrix results/matrices/matrix_p300_global_DHT.gz.tab \
    --outFileSortedRegions results/matrices/matrix_p300_global_DHT.gz.bed \
    --missingDataAsZero
