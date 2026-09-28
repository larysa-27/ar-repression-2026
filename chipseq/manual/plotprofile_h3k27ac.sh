#!/bin/bash

set -euo pipefail
module load conda/miniforge3
conda activate deeptools
matrix_dir="results/h3k27ac/matrices"
plot_dir="results/h3k27ac/plots"
mkdir -p "$plot_dir"

plotProfile -m "${matrix_dir}/matrix_H3K27Ac_AI_RI.gz" \
    -out "${plot_dir}/Profile_matrix_H3K27Ac_AI_RI.gz.pdf" \
    --colors darkcyan orchid \
    --regionsLabel "A(I)" "R(I)" \
    --samplesLabel VCaP \
    --legendLocation upper-right \
    --plotHeight 6 \
    --plotWidth 5 \
    --refPointLabel "" \
    --perGroup

plotProfile -m "${matrix_dir}/matrix_H3K27Ac_AI_RI.gz" \
    -out "${plot_dir}/Profile_matrix_H3K27Ac_AI_RI.gz_per_sample.pdf" \
    --colors darkcyan orchid \
    --regionsLabel "A(I)" "R(I)" \
    --samplesLabel VCaP \
    --legendLocation upper-right \
    --plotHeight 6 \
    --plotWidth 5 \
    --refPointLabel "" \
    --yMax 2.3

plotProfile -m "${matrix_dir}/matrix_H3K27Ac_AI_RI_global.gz" \
    -out "${plot_dir}/Profile_H3K27Ac_AI_RI_global.gz.pdf" \
    --colors darkcyan orchid purple \
    --regionsLabel "A(I)" "R(I)" "H3K27Ac" \
    --samplesLabel VCaP \
    --legendLocation upper-right \
    --plotHeight 6 \
    --plotWidth 5 \
    --refPointLabel "" \
    --perGroup

plotProfile -m "${matrix_dir}/matrix_H3K27Ac_AI_RI_global.gz" \
    -out "${plot_dir}/Profile_H3K27Ac_AI_RI_global.gz_per_sample.pdf" \
    --colors darkcyan orchid purple \
    --regionsLabel "A(I)" "R(I)" "H3K27Ac" \
    --samplesLabel VCaP \
    --legendLocation upper-right \
    --plotHeight 6 \
    --plotWidth 5 \
    --refPointLabel "" \
    --yMax 2.3

plotProfile -m "${matrix_dir}/matrix_H3K27Ac_AI_RI_global_merged.gz" \
    -out "${plot_dir}/Profile_matrix_H3K27Ac_AI_RI_global_merged.gz_per_group.pdf" \
    --colors darkcyan orchid purple royalblue \
    --regionsLabel "A(I)" "R(I)" "H3K27Ac_i" "H3K27Ac_m" \
    --samplesLabel VCaP \
    --legendLocation upper-right \
    --plotHeight 6 \
    --plotWidth 5 \
    --refPointLabel "" \
    --yMax 2.3 \
    --perGroup

plotProfile -m "${matrix_dir}/matrix_H3K27Ac_AII_RII.gz" \
    -out "${plot_dir}/Profile_matrix_H3K27Ac_AII_RII.gz.pdf" \
    --colors darkcyan orchid \
    --regionsLabel "A(II)" "R(II)" \
    --samplesLabel VCaP \
    --legendLocation upper-right \
    --plotHeight 6 \
    --plotWidth 5 \
    --refPointLabel "" \
    --perGroup

plotProfile -m "${matrix_dir}/matrix_H3K27Ac_AII_RII.gz" \
    -out "${plot_dir}/Profile_matrix_H3K27Ac_AII_RII.gz_per_sample.pdf" \
    --colors darkcyan orchid \
    --regionsLabel "A(II)" "R(II)" \
    --samplesLabel VCaP \
    --legendLocation upper-right \
    --plotHeight 6 \
    --plotWidth 5 \
    --refPointLabel "" \
    --yMax 2.3

plotProfile -m "${matrix_dir}/matrix_H3K27Ac_AII_RII_global.gz" \
    -out "${plot_dir}/Profile_H3K27Ac_AII_RII_global.gz.pdf" \
    --colors darkcyan orchid purple \
    --regionsLabel "A(II)" "R(II)" "H3K27Ac" \
    --samplesLabel VCaP \
    --legendLocation upper-right \
    --plotHeight 6 \
    --plotWidth 5 \
    --refPointLabel "" \
    --perGroup

plotProfile -m "${matrix_dir}/matrix_H3K27Ac_AII_RII_global.gz" \
    -out "${plot_dir}/Profile_H3K27Ac_AII_RII_global.gz_per_sample.pdf" \
    --colors darkcyan orchid purple \
    --regionsLabel "A(II)" "R(II)" "H3K27Ac" \
    --samplesLabel VCaP \
    --legendLocation upper-right \
    --plotHeight 6 \
    --plotWidth 5 \
    --refPointLabel "" \
    --yMax 2.3

plotProfile -m "${matrix_dir}/matrix_H3K27Ac_AII_RII_global_merged.gz" \
    -out "${plot_dir}/Profile_matrix_H3K27Ac_AII_RII_global_merged.gz_per_group.pdf" \
    --colors darkcyan orchid purple royalblue \
    --regionsLabel "A(II)" "R(II)" "H3K27Ac_i" "H3K27Ac_m" \
    --samplesLabel VCaP \
    --legendLocation upper-right \
    --plotHeight 6 \
    --plotWidth 5 \
    --refPointLabel "" \
    --yMax 2.3 \
    --perGroup 
