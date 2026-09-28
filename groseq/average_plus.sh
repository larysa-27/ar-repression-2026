#!/bin/bash
#SBATCH -p short
#SBATCH -c 4
#SBATCH -N 1
#SBATCH -t 0-02:30
#SBATCH --mem=16G
#SBATCH -o averaged_plus_%j.out
#SBATCH -e averaged_plus_%j.err

set -euo pipefail

module load conda/miniforge3
conda activate wiggletools

: "${OUTPUT_DIR:?OUTPUT_DIR is required}"
: "${INPUT_DIR:?INPUT_DIR is required}"

mkdir -p "${OUTPUT_DIR}"
cd "${OUTPUT_DIR}"

wiggletools mean "${INPUT_DIR}/SRR3923617.plus.bw" "${INPUT_DIR}/SRR3923618.plus.bw" > EtOH_plus.wig
wiggletools mean "${INPUT_DIR}/SRR3923619.plus.bw" "${INPUT_DIR}/SRR3923620.plus.bw" > DHT_0.5h_plus.wig
wiggletools mean "${INPUT_DIR}/SRR3923621.plus.bw" "${INPUT_DIR}/SRR3923622.plus.bw" > DHT_2h_plus.wig
