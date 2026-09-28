#!/bin/bash

set -euo pipefail
module load conda/miniforge3
conda activate deeptools
matrix_dir="results/nfib/matrices"
plot_dir="results/nfib/plots"
mkdir -p "$plot_dir"

plotProfile -m "${matrix_dir}/matrix_NFIB_global.gz" \
    -out "${plot_dir}/Profile_matrix_NFIB_global.gz.pdf" \
    --colors indigo \
    --regionsLabel "NFIB" \
    --samplesLabel VCaP \
    --legendLocation upper-right \
    --plotHeight 6 \
    --plotWidth 5 \
    --refPointLabel "NFIB"

plotProfile -m "${matrix_dir}/matrix_NFIB_AI_RI_VC.gz" \
    -out "${plot_dir}/Profile_matrix_NFIB_AI_RI_VC.gz.pdf" \
    --colors darkcyan orchid \
    --regionsLabel "AI" "RI" \
    --samplesLabel VCaP \
    --legendLocation upper-right \
    --plotHeight 6 \
    --plotWidth 5 \
    --refPointLabel "" \
    --perGroup

plotProfile -m "${matrix_dir}/matrix_NFIB_AII_RII_VC.gz" \
    -out "${plot_dir}/Profile_matrix_NFIB_AII_RII_VC.gz.pdf" \
    --colors darkcyan orchid \
    --regionsLabel "AII" "RII" \
    --samplesLabel VCaP \
    --legendLocation upper-right \
    --plotHeight 6 \
    --plotWidth 5 \
    --refPointLabel "" \
    --perGroup

plotProfile -m "${matrix_dir}/matrix_NFIB_AI_RI_global.gz" \
    -out "${plot_dir}/Profile_matrix_NFIB_AI_RI_global.gz.pdf" \
    --colors darkcyan orchid indigo \
    --regionsLabel "AI" "RI" "NFIB" \
    --samplesLabel VCaP \
    --legendLocation upper-right \
    --plotHeight 6 \
    --plotWidth 5 \
    --refPointLabel "" \
    --perGroup

    plotProfile -m "${matrix_dir}/matrix_NFIB_AI_RI_global.gz" \
    -out "${plot_dir}/Profile_matrix_NFIB_AI_RI_global.gz_per_sample.pdf" \
    --colors darkcyan orchid indigo \
    --regionsLabel "AI" "RI" "NFIB" \
    --samplesLabel VCaP \
    --legendLocation upper-right \
    --plotHeight 6 \
    --plotWidth 5 \
    --refPointLabel "" \
    --yMax 3.0 \
    --perGroup
 

plotProfile -m "${matrix_dir}/matrix_NFIB_AII_RII_global.gz" \
    -out "${plot_dir}/Profile_matrix_NFIB_AII_RII_global.gz.pdf" \
    --colors darkcyan orchid indigo \
    --regionsLabel "AII" "RII" "NFIB" \
    --samplesLabel VCaP \
    --legendLocation upper-right \
    --plotHeight 6 \
    --plotWidth 5 \
    --refPointLabel "" \
    --perGroup


plotProfile -m "${matrix_dir}/matrix_NFIB_AII_RII_global.gz" \
    -out "${plot_dir}/Profile_matrix_NFIB_AII_RII_global.gz_per_sample.pdf" \
    --colors darkcyan orchid indigo \
    --regionsLabel "AII" "RII" "NFIB" \
    --samplesLabel VCaP \
    --legendLocation upper-right \
    --plotHeight 6 \
    --plotWidth 5 \
    --refPointLabel "" \
    --yMax 3.0 \
    --perGroup
  
