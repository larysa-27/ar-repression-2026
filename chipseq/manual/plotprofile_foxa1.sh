#!/bin/bash

set -euo pipefail
module load conda/miniforge3
conda activate deeptools
matrix_dir="results/foxa1/matrices"
plot_dir="results/foxa1/plots"
mkdir -p "$plot_dir"

plotProfile -m "${matrix_dir}/matrix_FOXA1_global.gz" \
    -out "${plot_dir}/Profile_matrix_FOXA1_global.gz.pdf" \
    --colors purple \
    --regionsLabel "FOXA1" \
    --samplesLabel VCaP \
    --legendLocation upper-right \
    --plotHeight 6 \
    --plotWidth 5 \
    --refPointLabel ""

plotProfile -m "${matrix_dir}/matrix_FOXA1_AI_RI.gz" \
    -out "${plot_dir}/Profile_matrix_FOXA1_AI_RI.gz.pdf" \
    --colors darkcyan orchid \
    --regionsLabel "A(I)" "R(I)" \
    --samplesLabel VCaP \
    --legendLocation upper-right \
    --plotHeight 6 \
    --plotWidth 5 \
    --refPointLabel "" \
    --yMax 1.0
    
    --perGroup 

plotProfile -m "${matrix_dir}/matrix_FOXA1_AI_RI.gz" \
    -out "${plot_dir}/Profile_matrix_FOXA1_AI_RI.gz_per_sample.pdf" \
    --colors darkcyan orchid \
    --regionsLabel "A(I)" "R(I)" \
    --samplesLabel VCaP \
    --legendLocation upper-right \
    --plotHeight 6 \
    --plotWidth 5 \
    --refPointLabel ""


plotProfile -m "${matrix_dir}/matrix_FOXA1_AII_RII.gz" \
    -out "${plot_dir}/Profile_matrix_FOXA1_AII_RII.gz.pdf" \
    --colors darkcyan orchid \
    --regionsLabel "A(II)" "R(II)" \
    --samplesLabel VCaP \
    --legendLocation upper-right \
    --plotHeight 6 \
    --plotWidth 5 \
    --refPointLabel "" \
    --yMax 1.0
    
    --perGroup

plotProfile -m "${matrix_dir}/matrix_FOXA1_AII_RII.gz" \
    -out "${plot_dir}/Profile_matrix_FOXA1_AII_RII.gz_per_sample.pdf" \
    --colors darkcyan orchid \
    --regionsLabel "A(II)" "R(II)" \
    --samplesLabel VCaP \
    --legendLocation upper-right \
    --plotHeight 6 \
    --plotWidth 5 \
    --refPointLabel ""

plotProfile -m "${matrix_dir}/matrix_FOXA1_AI_RI_global.gz" \
    -out "${plot_dir}/Profile_matrix_FOXA1_AI_RI_global.gz.pdf" \
    --colors darkcyan orchid purple \
    --regionsLabel "A(I)" "R(I)" "FOXA1" \
    --samplesLabel VCaP \
    --legendLocation upper-right \
    --plotHeight 6 \
    --plotWidth 5 \
    --refPointLabel "" \
    --perGroup

plotProfile -m "${matrix_dir}/matrix_FOXA1_AI_RI_global.gz" \
    -out "${plot_dir}/Profile_matrix_FOXA1_AI_RI_global.gz_per_sample.pdf" \
    --colors darkcyan orchid purple \
    --regionsLabel "A(I)" "R(I)" "FOXA1" \
    --samplesLabel VCaP \
    --legendLocation upper-right \
    --plotHeight 6 \
    --plotWidth 5 \
    --refPointLabel "" \
    --yMax 1.0

plotProfile -m "${matrix_dir}/matrix_FOXA1_AII_RII_global.gz" \
    -out "${plot_dir}/Profile_matrix_FOXA1_AII_RII_global.gz.pdf" \
    --colors darkcyan orchid purple \
    --regionsLabel "A(II)" "R(II)" "FOXA1" \
    --samplesLabel VCaP \
    --legendLocation upper-right \
    --plotHeight 6 \
    --plotWidth 5 \
    --refPointLabel "" \
    --perGroup

plotProfile -m "${matrix_dir}/matrix_FOXA1_AII_RII_global.gz" \
    -out "${plot_dir}/Profile_matrix_FOXA1_AII_RII_global.gz_per_sample.pdf" \
    --colors darkcyan orchid purple \
    --regionsLabel "A(II)" "R(II)" "FOXA1" \
    --samplesLabel VCaP \
    --legendLocation upper-right \
    --plotHeight 6 \
    --plotWidth 5 \
    --refPointLabel "" \
     --yMax 1.0
    
