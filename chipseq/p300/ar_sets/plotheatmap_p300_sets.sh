#!/bin/bash
# p300 heatmaps at DA / NDA / DR / NDR regions. Run from
# ${PROJECT_ROOT}/p300_VCaP_DMSO_Enz_DHT after
# scripts/helpers/submit_p300_matrix_sets.sh has finished.

set -euo pipefail
module load conda/miniforge3
conda activate deeptools

matrix_dir="results/matrices"
plot_dir="results/plots"
mkdir -p "$plot_dir"

LAB=("DA" "NDA" "DR" "NDR")
YMAX=3.0      # profile panel on top of the heatmap (paper setting)
ZMAX=6.0      # heatmap colour ceiling; adjust after the first look

for tp in 6h 24h; do
    m="${matrix_dir}/matrix_p300_sets_${tp}.gz"

    plotHeatmap -m "$m" \
        -out "${plot_dir}/Heatmap_p300_sets_${tp}.pdf" \
        --colorList "white,purple" \
        --boxAroundHeatmaps no \
        --refPointLabel "" \
        --regionsLabel "${LAB[@]}" \
        --samplesLabel "DMSO" "Enz" "DHT" \
        --sortRegions descend \
        --sortUsing mean \
        --sortUsingSamples 1 \
        --heatmapHeight 10 \
        --heatmapWidth 3.2 \
        --yMax "$YMAX" \
        --zMax "$ZMAX" \
        --yAxisLabel "p300" \
        --outFileSortedRegions "${plot_dir}/Heatmap_p300_sets_${tp}_sorted.bed"
done
