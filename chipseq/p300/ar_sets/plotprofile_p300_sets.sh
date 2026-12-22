#!/bin/bash
# p300 profile plots at directly / not-directly AR-regulated H3K27Ac regions
# (DA, NDA, DR, NDR), 6 h and 24 h.
# Run from ${PROJECT_ROOT}/p300_VCaP_DMSO_Enz_DHT after
# scripts/helpers/submit_p300_matrix_sets.sh has finished.
#
# Y axis is fixed across panels so the four region sets are comparable.
# Set YMAX before running to pin the ceiling, e.g.  YMAX=0.25 bash <this script>

set -euo pipefail
module load conda/miniforge3
conda activate deeptools

matrix_dir="results/matrices"
plot_dir="results/plots"
mkdir -p "$plot_dir"

LAB=("DA" "NDA" "DR" "NDR")                               # matrix order
REGION_COLORS=("#1F8A8A" "#8FC8C7" "#B452CD" "#DDAEE6")   # DA, NDA, DR, NDR
SAMPLE_COLORS=("#595959" "#FF6699" "#3B0F9E")             # DMSO, Enz, DHT
YLIM=(--yMin 0)
[[ -n "${YMAX:-}" ]] && YLIM+=(--yMax "$YMAX")

for tp in 6h 24h; do
    m="${matrix_dir}/matrix_p300_sets_${tp}.gz"

    # one panel per region set, three treatment curves -- the main comparison
    plotProfile -m "$m" \
        -out "${plot_dir}/Profile_p300_sets_${tp}_perGroup.pdf" \
        --outFileNameData "${plot_dir}/Profile_p300_sets_${tp}_perGroup.tab" \
        --perGroup \
        --plotType se \
        --colors "${SAMPLE_COLORS[@]}" \
        --regionsLabel "${LAB[@]}" \
        --samplesLabel "DMSO" "Enz" "DHT" \
        --legendLocation upper-right \
        --numPlotsPerRow 4 \
        --plotHeight 6 \
        --plotWidth 5 \
        --refPointLabel "" \
        --yAxisLabel "p300 (normalized coverage)" \
        "${YLIM[@]}"

    # one panel per treatment, four region curves
    plotProfile -m "$m" \
        -out "${plot_dir}/Profile_p300_sets_${tp}_perSample.pdf" \
        --outFileNameData "${plot_dir}/Profile_p300_sets_${tp}_perSample.tab" \
        --plotType se \
        --colors "${REGION_COLORS[@]}" \
        --regionsLabel "${LAB[@]}" \
        --samplesLabel "DMSO" "Enz" "DHT" \
        --legendLocation upper-right \
        --numPlotsPerRow 3 \
        --plotHeight 6 \
        --plotWidth 5 \
        --refPointLabel "" \
        --yAxisLabel "p300 (normalized coverage)" \
        "${YLIM[@]}"
done
