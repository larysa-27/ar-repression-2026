#!/bin/bash

set -euo pipefail

module load conda/miniforge3
conda activate deeptools

matrix_dir="results/ar_vcap_3regions/matrices"
plot_dir="results/ar_vcap_3regions/plots"
mkdir -p "$plot_dir"

plotProfile -m "${matrix_dir}/matrix_AR_DHT_Enza_VCaP_3regions.gz" \
    -out "${plot_dir}/Profile_matrix_AR_DHT_Enza_VCaP_3regions_per_group.pdf" \
    --perGroup \
    --colors firebrick steelblue \
    --regionsLabel "DHT only" "DHT+Enza overlap" "Enza only" \
    --samplesLabel "FL DHT" "FL Enza" \
    --legendLocation upper-right \
    --plotHeight 7 \
    --plotWidth 8 \
    --refPointLabel ""
