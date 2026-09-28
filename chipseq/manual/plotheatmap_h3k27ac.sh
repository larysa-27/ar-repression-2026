#!/bin/bash

set -euo pipefail
module load conda/miniforge3
conda activate deeptools
matrix_dir="results/h3k27ac/matrices"
plot_dir="results/h3k27ac/plots"
mkdir -p "$plot_dir"

plotHeatmap -m "${matrix_dir}/matrix_H3K27Ac_AI_RI.gz" \
    -out "${plot_dir}/matrix_H3K27Ac_AI_RI.gz_scaled.pdf" \
    --colorList "white,purple" \
    --boxAroundHeatmaps no \
    --refPointLabel "AR" \
    --regionsLabel "AI" "RI" \
    --heatmapHeight 10 \
    --heatmapWidth 3.2 \
    --samplesLabel VCaP \
    --yMax 2.3

plotHeatmap -m "${matrix_dir}/matrix_H3K27Ac_AI_RI_global.gz" \
    -out "${plot_dir}/matrix_H3K27Ac_AI_RI_global.gz_scaled.pdf" \
    --colorList "white,purple" \
    --boxAroundHeatmaps no \
    --refPointLabel "AR" \
    --regionsLabel "AI" "RI" "H3K27Ac" \
    --heatmapHeight 10 \
    --heatmapWidth 3.2 \
    --samplesLabel VCaP \
    --yMax 2.3

plotHeatmap -m "${matrix_dir}/matrix_H3K27Ac_AI_RI_global_merged.gz" \
    -out "${plot_dir}/matrix_H3K27Ac_AI_RI_global_merged.gz_scaled.pdf" \
    --colorList "white,purple" \
    --boxAroundHeatmaps no \
    --refPointLabel "AR" \
    --regionsLabel "AI" "RI" "H3K27Ac_i" "H3K27Ac_m" \
    --heatmapHeight 10 \
    --heatmapWidth 3.2 \
    --samplesLabel VCaP \
    --yMax 2.3

plotHeatmap -m "${matrix_dir}/matrix_H3K27Ac_AII_RII.gz" \
    -out "${plot_dir}/matrix_H3K27Ac_AII_RII.gz_scaled.pdf" \
    --colorList "white,purple" \
    --boxAroundHeatmaps no \
    --refPointLabel "AR" \
    --regionsLabel "AII" "RII" \
    --heatmapHeight 10 \
    --heatmapWidth 3.2 \
    --samplesLabel VCaP \
    --yMax 2.3

plotHeatmap -m "${matrix_dir}/matrix_H3K27Ac_AII_RII_global.gz" \
    -out "${plot_dir}/matrix_H3K27Ac_AII_RII_global.gz_scaled.pdf" \
    --colorList "white,purple" \
    --boxAroundHeatmaps no \
    --refPointLabel "AR" \
    --regionsLabel "AII" "RII" "H3K27Ac" \
    --heatmapHeight 10 \
    --heatmapWidth 3.2 \
    --samplesLabel VCaP \
    --yMax 2.3

plotHeatmap -m "${matrix_dir}/matrix_H3K27Ac_AII_RII_global_merged.gz" \
    -out "${plot_dir}/matrix_H3K27Ac_AII_RII_global_merged.gz_scaled.pdf" \
    --colorList "white,purple" \
    --boxAroundHeatmaps no \
    --refPointLabel "AR" \
    --regionsLabel "AII" "RII" "H3K27Ac_i" "H3K27Ac_m" \
    --heatmapHeight 10 \
    --heatmapWidth 3.2 \
    --samplesLabel VCaP \
    --yMax 2.3
