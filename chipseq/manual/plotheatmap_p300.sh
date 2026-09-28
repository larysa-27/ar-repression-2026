#!/bin/bash

set -euo pipefail
module load conda/miniforge3
conda activate deeptools
matrix_dir="results/p300/matrices"
plot_dir="results/p300/plots"
mkdir -p "$plot_dir"

plotHeatmap -m "${matrix_dir}/matrix_p300_global.gz" \
    -out "${plot_dir}/matrix_p300_global.gz_scaled.pdf" \
    --colorList "white,purple" \
    --boxAroundHeatmaps no \
    --refPointLabel "p300" \
    --regionsLabel "p300" \
    --heatmapHeight 10 \
    --heatmapWidth 3.2 \
    --samplesLabel VCaP \
    --yMax 35.0

plotHeatmap -m "${matrix_dir}/matrix_p300_AI_RI.gz" \
    -out "${plot_dir}/matrix_p300_AI_RI.gz_scaled.pdf" \
    --colorList "white,purple" \
    --boxAroundHeatmaps no \
    --refPointLabel "AR" \
    --regionsLabel "AI" "RI" \
    --heatmapHeight 10 \
    --heatmapWidth 3.2 \
    --samplesLabel VCaP \
    --yMax 35.0

plotHeatmap -m "${matrix_dir}/matrix_p300_AII_RII.gz" \
    -out "${plot_dir}/matrix_p300_AII_RII.gz_scaled.pdf" \
    --colorList "white,purple" \
    --boxAroundHeatmaps no \
    --refPointLabel "AR" \
    --regionsLabel "AII" "RII" \
    --heatmapHeight 10 \
    --heatmapWidth 3.2 \
    --samplesLabel VCaP \
    --yMax 35.0

plotHeatmap -m "${matrix_dir}/matrix_p300_AI_RI_global.gz" \
    -out "${plot_dir}/matrix_p300_AI_RI_global.gz_scaled.pdf" \
    --colorList "white,purple" \
    --boxAroundHeatmaps no \
    --refPointLabel "AR" \
    --regionsLabel "AI" "RI" "p300" \
    --heatmapHeight 10 \
    --heatmapWidth 3.2 \
    --samplesLabel VCaP \
    --yMax 3.0

plotHeatmap -m "${matrix_dir}/matrix_p300_AII_RII_global.gz" \
    -out "${plot_dir}/matrix_p300_AII_RII_global.gz_scaled.pdf" \
    --colorList "white,purple" \
    --boxAroundHeatmaps no \
    --refPointLabel "AR" \
    --regionsLabel "AII" "RII" "p300" \
    --heatmapHeight 10 \
    --heatmapWidth 3.2 \
    --samplesLabel VCaP \
    --yMax 3.0
