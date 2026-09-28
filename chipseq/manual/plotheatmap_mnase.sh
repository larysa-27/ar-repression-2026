#!/bin/bash

set -euo pipefail
module load conda/miniforge3
conda activate deeptools
matrix_dir="results/mnase/matrices"
plot_dir="results/mnase/plots"
mkdir -p "$plot_dir"

plotHeatmap -m "${matrix_dir}/matrix_MNase_AI_RI.gz" \
    -out "${plot_dir}/matrix_MNase_AI_RI.gz_scaled.pdf" \
    --colorList "white,indigo" \
    --boxAroundHeatmaps no \
    --refPointLabel "AR" \
    --regionsLabel "AI" "RI" \
    --heatmapHeight 10 \
    --heatmapWidth 3.2 \
    --samplesLabel VCaP \
    --yMax 3.0

plotHeatmap -m "${matrix_dir}/matrix_MNase_AI_RI_global.gz" \
    -out "${plot_dir}/matrix_MNase_AI_RI_global.gz_scaled.pdf" \
    --colorList "white,indigo" \
    --boxAroundHeatmaps no \
    --refPointLabel "AR" \
    --regionsLabel "AI" "RI" "ATAC" \
    --heatmapHeight 10 \
    --heatmapWidth 3.2 \
    --samplesLabel VCaP \
    --yMax 3.0

plotHeatmap -m "${matrix_dir}/matrix_MNase_AI_RI_global_merged.gz" \
    -out "${plot_dir}/matrix_MNase_AI_RI_global_merged.gz_scaled.pdf" \
    --colorList "white,indigo" \
    --boxAroundHeatmaps no \
    --refPointLabel "AR" \
    --regionsLabel "AI" "RI" "ATACi" "ATACm" \
    --heatmapHeight 10 \
    --heatmapWidth 3.2 \
    --samplesLabel VCaP \
    --yMax 3.0

plotHeatmap -m "${matrix_dir}/matrix_MNase_AII_RII.gz" \
    -out "${plot_dir}/matrix_MNase_AII_RII.gz_scaled.pdf" \
    --colorList "white,indigo" \
    --boxAroundHeatmaps no \
    --refPointLabel "AR" \
    --regionsLabel "AII" "RII" \
    --heatmapHeight 10 \
    --heatmapWidth 3.2 \
    --samplesLabel VCaP \
    --yMax 3.0

plotHeatmap -m "${matrix_dir}/matrix_MNase_AII_RII_global.gz" \
    -out "${plot_dir}/matrix_MNase_AII_RII_global.gz_scaled.pdf" \
    --colorList "white,indigo" \
    --boxAroundHeatmaps no \
    --refPointLabel "AR" \
    --regionsLabel "AII" "RII" "ATAC" \
    --heatmapHeight 10 \
    --heatmapWidth 3.2 \
    --samplesLabel VCaP \
    --yMax 3.0

plotHeatmap -m "${matrix_dir}/matrix_MNase_AII_RII_global_merged.gz" \
    -out "${plot_dir}/matrix_MNase_AII_RII_global_merged.gz_scaled.pdf" \
    --colorList "white,indigo" \
    --boxAroundHeatmaps no \
    --refPointLabel "AR" \
    --regionsLabel "AII" "RII" "ATACi" "ATACm" \
    --heatmapHeight 10 \
    --heatmapWidth 3.2 \
    --samplesLabel VCaP \
    --yMax 3.0
