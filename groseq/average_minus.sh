#!/bin/bash
#SBATCH -p short
#SBATCH -c 4
#SBATCH -N 1
#SBATCH -t 0-02:30
#SBATCH --mem=16G
#SBATCH -o averaged_minus_%j.out
#SBATCH -e averaged_minus_%j.err

set -euo pipefail

module load conda/miniforge3
conda activate wiggletools

: "${OUTPUT_DIR:?OUTPUT_DIR is required}"
: "${INPUT_DIR:?INPUT_DIR is required}"

mkdir -p "${OUTPUT_DIR}"
cd "${OUTPUT_DIR}"

wiggletools mean "${INPUT_DIR}/SRR3923617.minus.bw" "${INPUT_DIR}/SRR3923618.minus.bw" > EtOH_minus.wig
wiggletools mean "${INPUT_DIR}/SRR3923619.minus.bw" "${INPUT_DIR}/SRR3923620.minus.bw" > DHT_0.5h_minus.wig
wiggletools mean "${INPUT_DIR}/SRR3923621.minus.bw" "${INPUT_DIR}/SRR3923622.minus.bw" > DHT_2h_minus.wig
