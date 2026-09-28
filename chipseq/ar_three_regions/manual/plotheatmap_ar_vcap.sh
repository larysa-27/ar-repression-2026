#!/bin/bash

set -euo pipefail

module load conda/miniforge3
conda activate deeptools

matrix_dir="results/ar_vcap_3regions/matrices"
plot_dir="results/ar_vcap_3regions/plots"
mkdir -p "$plot_dir"

plotHeatmap -m "${matrix_dir}/matrix_AR_DHT_Enza_VCaP_3regions.gz" \
    -out "${plot_dir}/Heatmap_matrix_AR_DHT_Enza_VCaP_3regions.pdf" \
    --sortRegions no \
    --colorMap Blues \
    --boxAroundHeatmaps no \
    --refPointLabel "AR" \
    --regionsLabel "DHT" "DHT/Enz" "Enz" \
    --samplesLabel "ARfl DHT" "ARfl Enz" \
    --heatmapHeight 10 \
    --heatmapWidth 3
