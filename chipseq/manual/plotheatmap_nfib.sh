#!/bin/bash

set -euo pipefail
module load conda/miniforge3
conda activate deeptools
matrix_dir="results/nfib/matrices"
plot_dir="results/nfib/plots"
mkdir -p "$plot_dir"

plotHeatmap -m "${matrix_dir}/matrix_NFIB_global.gz" \
    -out "${plot_dir}/matrix_NFIB_global_scaled.gz.pdf" \
    --colorList "white,indigo" \
    --boxAroundHeatmaps no \
    --refPointLabel "NFIB" \
    --regionsLabel "NFIB" \
    --heatmapHeight 10 \
    --heatmapWidth 3.2 \
    --samplesLabel VCaP \
    --yMax 3.0

plotHeatmap -m "${matrix_dir}/matrix_NFIB_AI_RI_VC.gz" \
    -out "${plot_dir}/matrix_NFIB_AI_RI_VC.gz_scaled.pdf" \
    --colorList "white,indigo" \
    --boxAroundHeatmaps no \
    --refPointLabel "AR" \
    --regionsLabel "AI" "RI" \
    --heatmapHeight 10 \
    --heatmapWidth 3.2 \
    --samplesLabel "VCaP" \
    --yMax 3 \
    --zMax 3

plotHeatmap -m "${matrix_dir}/matrix_NFIB_AII_RII_VC.gz" \
    -out "${plot_dir}/matrix_NFIB_AII_RII_VC.gz_scaled.pdf" \
    --colorList "white,indigo" \
    --boxAroundHeatmaps no \
    --refPointLabel "AR" \
    --regionsLabel "AII" "RII" \
    --heatmapHeight 10 \
    --heatmapWidth 3.2 \
    --samplesLabel VCaP \
    --yMax 3.0

plotHeatmap -m "${matrix_dir}/matrix_NFIB_AI_RI_global.gz" \
    -out "${plot_dir}/matrix_NFIB_AI_RI_global.gz_scaled.pdf" \
    --colorList "white,indigo" \
    --boxAroundHeatmaps no \
    --refPointLabel "AR" \
    --regionsLabel "AI" "RI" "NFIB" \
    --heatmapHeight 10 \
    --heatmapWidth 3.2 \
    --samplesLabel VCaP \
    --yMax 3.0

plotHeatmap -m "${matrix_dir}/matrix_NFIB_AII_RII_global.gz" \
    -out "${plot_dir}/matrix_NFIB_AII_RII_global.gz_scaled.pdf" \
    --colorList "white,indigo" \
    --boxAroundHeatmaps no \
    --refPointLabel "AR" \
    --regionsLabel "AII" "RII" "NFIB" \
    --heatmapHeight 10 \
    --heatmapWidth 3.2 \
    --samplesLabel VCaP \
    --yMax 3.0
