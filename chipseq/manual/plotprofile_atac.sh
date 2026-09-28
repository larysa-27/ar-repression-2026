#!/bin/bash

set -euo pipefail
module load conda/miniforge3
conda activate deeptools
matrix_dir="results/atac/matrices"
plot_dir="results/atac/plots"
mkdir -p "$plot_dir"

plotProfile -m "${matrix_dir}/matrix_ATAC_AI_RI.gz" \
    -out "${plot_dir}/Profile_matrix_ATAC_AI_RI.gz.pdf" \
    --colors darkcyan orchid \
    --regionsLabel "A(I)" "R(I)" \
    --samplesLabel DMSO Enz \
    --legendLocation upper-right \
    --plotHeight 6 \
    --plotWidth 5 \
    --refPointLabel "" \
    --yMax 2.0
    #--perGroup

plotProfile -m "${matrix_dir}/matrix_ATAC_AI_RI_global.gz" \
    -out "${plot_dir}/Profile_matrix_ATAC_AI_RI_global.gz.pdf" \
    --colors darkcyan orchid purple \
    --regionsLabel "A(I)" "R(I)" "ATAC" \
    --samplesLabel DMSO Enz \
    --legendLocation upper-right \
    --plotHeight 6 \
    --plotWidth 5 \
    --refPointLabel "" \
    --yMax 2.0
    #--perGroup

plotProfile -m "${matrix_dir}/matrix_ATAC_AI_RI_global_merged.gz" \
    -out "${plot_dir}/Profile_matrix_ATAC_AI_RI_global_merged.gz_per_group.pdf" \
    --colors darkcyan orchid purple royalblue \
    --regionsLabel "A(I)" "R(I)" "ATACi" "ATACm" \
    --samplesLabel DMSO Enz \
    --legendLocation upper-right \
    --plotHeight 6 \
    --plotWidth 5 \
    --refPointLabel "" \
    --yMax 2.0 \
    --perGroup

plotProfile -m "${matrix_dir}/matrix_ATAC_AII_RII.gz" \
    -out "${plot_dir}/Profile_matrix_ATAC_AII_RII.gz.pdf" \
    --colors darkcyan orchid \
    --regionsLabel "A(II)" "R(II)" \
    --samplesLabel DMSO Enz \
    --legendLocation upper-right \
    --plotHeight 6 \
    --plotWidth 5 \
    --refPointLabel "" \
    --yMax 2.0
    #--perGroup

plotProfile -m "${matrix_dir}/matrix_ATAC_AII_RII_global.gz" \
    -out "${plot_dir}/Profile_matrix_ATAC_AII_RII_global.gz.pdf" \
    --colors darkcyan orchid purple \
    --regionsLabel "A(II)" "R(II)" "ATAC" \
    --samplesLabel DMSO Enz \
    --legendLocation upper-right \
    --plotHeight 6 \
    --plotWidth 5 \
    --refPointLabel "" \
    --yMax 2.0
    #--perGroup

plotProfile -m "${matrix_dir}/matrix_ATAC_AII_RII_global_merged.gz" \
    -out "${plot_dir}/Profile_matrix_ATAC_AII_RII_global_merged.gz_per_group.pdf" \
    --colors darkcyan orchid purple royalblue \
    --regionsLabel "A(II)" "R(II)" "ATACi" "ATACm" \
    --samplesLabel DMSO Enz \
    --legendLocation upper-right \
    --plotHeight 6 \
    --plotWidth 5 \
    --refPointLabel "" \
    --yMax 2.0 \
    --perGroup
