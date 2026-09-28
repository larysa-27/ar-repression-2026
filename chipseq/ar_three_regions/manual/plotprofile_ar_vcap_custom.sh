#!/bin/bash

set -euo pipefail

module load conda/miniforge3
conda activate deeptools

matrix_path="${1:-results/ar_vcap_3regions/matrices/matrix_AR_DHT_Enza_VCaP_3regions.gz}"
output_path="${2:-results/ar_vcap_3regions/plots/Profile_matrix_AR_DHT_Enza_VCaP_3regions_custom.pdf}"

python scripts/manual/plot_profile_from_deeptools_matrix.py \
    -m "$matrix_path" \
    -o "$output_path" \
    --samples-label "FL DHT" "FL Enza" \
    --regions-label "DHT only" "DHT+Enza overlap" "Enza only" \
    --colors firebrick steelblue
