#!/bin/bash

set -euo pipefail
module load conda/miniforge3
conda activate deeptools
matrix_dir="results/matrices"
plot_dir="results/plots"
mkdir -p "$plot_dir"

plotHeatmap -m "${matrix_dir}/matrix_p300_global.gz" \
    -out "${plot_dir}/matrix_p300_global_scaled.pdf" \
    --colorList "white,purple" \
    --boxAroundHeatmaps no \
    --refPointLabel "p300" \
    --regionsLabel "p300" \
    --heatmapHeight 10 \
    --heatmapWidth 3.2 \
    --samplesLabel "DMSO" "Enz" "DHT" \
    --yMax 3.0

plotHeatmap -m "${matrix_dir}/matrix_p300_global_DHT.gz" \
    -out "${plot_dir}/matrix_p300_global_DHT_scaled.pdf" \
    --colorList "white,purple" \
    --boxAroundHeatmaps no \
    --refPointLabel "p300" \
    --regionsLabel "p300_DHT" \
    --heatmapHeight 10 \
    --heatmapWidth 3.2 \
    --samplesLabel "DMSO" "Enz" "DHT" \
    --yMax 3.0

plotHeatmap -m "${matrix_dir}/matrix_p300_AI_RI.gz" \
    -out "${plot_dir}/matrix_p300_AI_RI_scaled.pdf" \
    --colorList "white,purple" \
    --boxAroundHeatmaps no \
    --refPointLabel "AR" \
    --regionsLabel "AI" "RI" \
    --heatmapHeight 10 \
    --heatmapWidth 3.2 \
    --samplesLabel "DMSO" "Enz" "DHT" \
    --yMax 3.0

plotHeatmap -m "${matrix_dir}/matrix_p300_AII_RII.gz" \
    -out "${plot_dir}/matrix_p300_AII_RII_scaled.pdf" \
    --colorList "white,purple" \
    --boxAroundHeatmaps no \
    --refPointLabel "AR" \
    --regionsLabel "AII" "RII" \
    --heatmapHeight 10 \
    --heatmapWidth 3.2 \
    --samplesLabel "DMSO" "Enz" "DHT" \
    --yMax 3.0

plotHeatmap -m "${matrix_dir}/matrix_p300_AI_RI_global.gz" \
    -out "${plot_dir}/matrix_p300_AI_RI_global_scaled.pdf" \
    --colorList "white,purple" \
    --boxAroundHeatmaps no \
    --refPointLabel "AR" \
    --regionsLabel "AI" "RI" "p300" \
    --heatmapHeight 10 \
    --heatmapWidth 3.2 \
    --samplesLabel "DMSO" "Enz" "DHT" \
    --yMax 3.0

plotHeatmap -m "${matrix_dir}/matrix_p300_AII_RII_global.gz" \
    -out "${plot_dir}/matrix_p300_AII_RII_global_scaled.pdf" \
    --colorList "white,purple" \
    --boxAroundHeatmaps no \
    --refPointLabel "AR" \
    --regionsLabel "AII" "RII" "p300" \
    --heatmapHeight 10 \
    --heatmapWidth 3.2 \
    --samplesLabel "DMSO" "Enz" "DHT" \
    --yMax 3.0
