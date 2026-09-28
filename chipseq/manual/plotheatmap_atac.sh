#!/bin/bash

set -euo pipefail

module load conda/miniforge3
conda activate deeptools

matrix_dir="results/atac/matrices"
plot_dir="results/atac/plots"
mkdir -p "$plot_dir"

plotHeatmap -m "${matrix_dir}/matrix_ATAC_AI_RI.gz" \
    -out "${plot_dir}/matrix_ATAC_AI_RI.gz_scaled.pdf" \
    --colorList "white,darkcyan" \
    --boxAroundHeatmaps no \
    --refPointLabel "AR" \
    --regionsLabel "AI" "RI" \
    --heatmapHeight 10 \
    --heatmapWidth 3.2 \
    --samplesLabel "DMSO" "Enz" \
    --yMax 2.0

plotHeatmap -m "${matrix_dir}/matrix_ATAC_AI_RI_global.gz" \
    -out "${plot_dir}/matrix_ATAC_AI_RI_global.gz_scaled.pdf" \
    --colorList "white,darkcyan" \
    --boxAroundHeatmaps no \
    --refPointLabel "AR" \
    --regionsLabel "AI" "RI" "ATAC" \
    --heatmapHeight 10 \
    --heatmapWidth 3.2 \
    --samplesLabel "DMSO" "Enz" \
    --yMax 2.0

plotHeatmap -m "${matrix_dir}/matrix_ATAC_AI_RI_global_merged.gz" \
    -out "${plot_dir}/matrix_ATAC_AI_RI_global_merged.gz_scaled.pdf" \
    --colorList "white,darkcyan" \
    --boxAroundHeatmaps no \
    --refPointLabel "AR" \
    --regionsLabel "AI" "RI" "ATACi" "ATACm" \
    --heatmapHeight 10 \
    --heatmapWidth 3.2 \
    --samplesLabel "DMSO" "Enz" \
    --yMax 2.0

plotHeatmap -m "${matrix_dir}/matrix_ATAC_AII_RII.gz" \
    -out "${plot_dir}/matrix_ATAC_AII_RII.gz_scaled.pdf" \
    --colorList "white,darkcyan" \
    --boxAroundHeatmaps no \
    --refPointLabel "AR" \
    --regionsLabel "AII" "RII" \
    --heatmapHeight 10 \
    --heatmapWidth 3.2 \
    --samplesLabel "DMSO" "Enz" \
    --yMax 2.0

plotHeatmap -m "${matrix_dir}/matrix_ATAC_AII_RII_global.gz" \
    -out "${plot_dir}/matrix_ATAC_AII_RII_global.gz_scaled.pdf" \
    --colorList "white,darkcyan" \
    --boxAroundHeatmaps no \
    --refPointLabel "AR" \
    --regionsLabel "AII" "RII" "ATAC" \
    --heatmapHeight 10 \
    --heatmapWidth 3.2 \
    --samplesLabel "DMSO" "Enz" \
    --yMax 2.0

plotHeatmap -m "${matrix_dir}/matrix_ATAC_AII_RII_global_merged.gz" \
    -out "${plot_dir}/matrix_ATAC_AII_RII_global_merged.gz_scaled.pdf" \
    --colorList "white,darkcyan" \
    --boxAroundHeatmaps no \
    --refPointLabel "AR" \
    --regionsLabel "AII" "RII" "ATACi" "ATACm" \
    --heatmapHeight 10 \
    --heatmapWidth 3.2 \
    --samplesLabel "DMSO" "Enz" \
    --yMax 2.0
