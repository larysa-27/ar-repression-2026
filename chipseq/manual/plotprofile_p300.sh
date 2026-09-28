#!/bin/bash

set -euo pipefail
module load conda/miniforge3
conda activate deeptools
matrix_dir="results/p300/matrices"
plot_dir="results/p300/plots"
mkdir -p "$plot_dir"

plotProfile -m "${matrix_dir}/matrix_p300_global.gz" \
    -out "${plot_dir}/Profile_matrix_p300_global.gz.pdf" \
    --colors purple \
    --regionsLabel "p300" \
    --samplesLabel VCaP \
    --legendLocation upper-right \
    --plotHeight 6 \
    --plotWidth 5 \
    --refPointLabel "" \
    --yMax 35.0

plotProfile -m "${matrix_dir}/matrix_p300_AI_RI.gz" \
    -out "${plot_dir}/Profile_matrix_p300_AI_RI.gz.pdf" \
    --colors darkcyan orchid \
    --regionsLabel "A(I)" "R(I)" \
    --samplesLabel VCaP \
    --legendLocation upper-right \
    --plotHeight 6 \
    --plotWidth 5 \
    --refPointLabel "" \
    --yMax 35.0
    #--perGroup

plotProfile -m "${matrix_dir}/matrix_p300_AI_RI.gz" \
    -out "${plot_dir}/Profile_matrix_p300_AI_RI.gz_per_sample.pdf" \
    --colors darkcyan orchid \
    --regionsLabel "A(I)" "R(I)" \
    --samplesLabel VCaP \
    --legendLocation upper-right \
    --plotHeight 6 \
    --plotWidth 5 \
    --refPointLabel "" \
    --yMax 35.0

plotProfile -m "${matrix_dir}/matrix_p300_AI_RI_global.gz" \
    -out "${plot_dir}/Profile_p300_AI_RI_global.gz.pdf" \
    --colors darkcyan orchid purple \
    --regionsLabel "A(I)" "R(I)" "p300" \
    --samplesLabel VCaP \
    --legendLocation upper-right \
    --plotHeight 6 \
    --plotWidth 5 \
    --refPointLabel "" \
    --yMax 35.0
    #--perGroup

plotProfile -m "${matrix_dir}/matrix_p300_AI_RI_global.gz" \
    -out "${plot_dir}/Profile_p300_AI_RI_global.gz_per_sample.pdf" \
    --colors darkcyan orchid purple \
    --regionsLabel "A(I)" "R(I)" "p300" \
    --samplesLabel VCaP \
    --legendLocation upper-right \
    --plotHeight 6 \
    --plotWidth 5 \
    --refPointLabel ""

plotProfile -m "${matrix_dir}/matrix_p300_AII_RII.gz" \
    -out "${plot_dir}/Profile_matrix_p300_AII_RII.gz.pdf" \
    --colors darkcyan orchid \
    --regionsLabel "A(II)" "R(II)" \
    --samplesLabel VCaP \
    --legendLocation upper-right \
    --plotHeight 6 \
    --plotWidth 5 \
    --refPointLabel "" \
    --yMax 35.0
    #--perGroup

plotProfile -m "${matrix_dir}/matrix_p300_AII_RII.gz" \
    -out "${plot_dir}/Profile_matrix_p300_AII_RII.gz_per_sample.pdf" \
    --colors darkcyan orchid \
    --regionsLabel "A(II)" "R(II)" \
    --samplesLabel VCaP \
    --legendLocation upper-right \
    --plotHeight 6 \
    --plotWidth 5 \
    --refPointLabel ""

plotProfile -m "${matrix_dir}/matrix_p300_AII_RII_global.gz" \
    -out "${plot_dir}/Profile_p300_AII_RII_global.gz.pdf" \
    --colors darkcyan orchid purple \
    --regionsLabel "A(II)" "R(II)" "p300" \
    --samplesLabel VCaP \
    --legendLocation upper-right \
    --plotHeight 6 \
    --plotWidth 5 \
    --refPointLabel "" \
    --yMax 35.0
    #--perGroup

plotProfile -m "${matrix_dir}/matrix_p300_AII_RII_global.gz" \
    -out "${plot_dir}/Profile_p300_AII_RII_global.gz_per_sample.pdf" \
    --colors darkcyan orchid purple \
    --regionsLabel "A(II)" "R(II)" "p300" \
    --samplesLabel VCaP \
    --legendLocation upper-right \
    --plotHeight 6 \
    --plotWidth 5 \
    --refPointLabel ""
