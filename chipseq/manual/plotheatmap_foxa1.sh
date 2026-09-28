#!/bin/bash

set -euo pipefail
module load conda/miniforge3
conda activate deeptools
matrix_dir="results/foxa1/matrices"
plot_dir="results/foxa1/plots"
mkdir -p "$plot_dir"

plotHeatmap -m "${matrix_dir}/matrix_FOXA1_global.gz" \
    -out "${plot_dir}/matrix_FOXA1_global.gz.pdf" \
    --colorList "white,purple" \
    --boxAroundHeatmaps no \
    --refPointLabel "FOXA1" \
    --regionsLabel "FOXA1" \
    --heatmapHeight 10 \
    --heatmapWidth 3.2 \
    --samplesLabel VCaP \
    --yMax 1.0

plotHeatmap -m "${matrix_dir}/matrix_FOXA1_AI_RI.gz" \
    -out "${plot_dir}/matrix_FOXA1_AI_RI.gz.pdf" \
    --colorList "white,purple" \
    --boxAroundHeatmaps no \
    --refPointLabel "AR" \
    --regionsLabel "AI" "RI" \
    --heatmapHeight 10 \
    --heatmapWidth 3.2 \
    --samplesLabel VCaP \
    --yMax 1.0

plotHeatmap -m "${matrix_dir}/matrix_FOXA1_AII_RII.gz" \
    -out "${plot_dir}/matrix_FOXA1_AII_RII.gz.pdf" \
    --colorList "white,purple" \
    --boxAroundHeatmaps no \
    --refPointLabel "AR" \
    --regionsLabel "AII" "RII" \
    --heatmapHeight 10 \
    --heatmapWidth 3.2 \
    --samplesLabel VCaP \
    --yMax 1.0

plotHeatmap -m "${matrix_dir}/matrix_FOXA1_AI_RI_global.gz" \
    -out "${plot_dir}/matrix_FOXA1_AI_RI_global.gz_scaled.pdf" \
    --colorList "white,purple" \
    --boxAroundHeatmaps no \
    --refPointLabel "AR" \
    --regionsLabel "AI" "RI" "FOXA1" \
    --heatmapHeight 10 \
    --heatmapWidth 3.2 \
    --samplesLabel VCaP \
    --yMax 3.0

plotHeatmap -m "${matrix_dir}/matrix_FOXA1_AII_RII_global.gz" \
    -out "${plot_dir}/matrix_FOXA1_AII_RII_global.gz_scaled.pdf" \
    --colorList "white,purple" \
    --boxAroundHeatmaps no \
    --refPointLabel "AR" \
    --regionsLabel "AII" "RII" "FOXA1" \
    --heatmapHeight 10 \
    --heatmapWidth 3.2 \
    --samplesLabel VCaP \
    --yMax 3.0
