#!/bin/bash

set -euo pipefail
module load conda/miniforge3
conda activate deeptools
matrix_dir="results/matrices"
plot_dir="results/plots"
mkdir -p "$plot_dir"

plotProfile -m "${matrix_dir}/matrix_p300_global.gz" \
    -out "${plot_dir}/Profile_matrix_p300_global.gz.pdf" \
    --colors purple \
    --regionsLabel "p300" \
    --samplesLabel "DMSO" "Enz" "DHT" \
    --legendLocation upper-right \
    --plotHeight 6 \
    --plotWidth 5 \
    --refPointLabel "p300"

plotProfile -m "${matrix_dir}/matrix_p300_global_DHT.gz" \
    -out "${plot_dir}/Profile_matrix_p300_global_DHT.gz.pdf" \
    --colors purple \
    --regionsLabel "p300_DHT" \
    --samplesLabel "DMSO" "Enz" "DHT" \
    --legendLocation upper-right \
    --plotHeight 6 \
    --plotWidth 5 \
    --refPointLabel "p300"

plotProfile -m "${matrix_dir}/matrix_p300_AI_RI.gz" \
    -out "${plot_dir}/Profile_matrix_p300_AI_RI.gz.pdf" \
    --colors darkcyan orchid \
    --regionsLabel "A(I)" "R(I)" \
    --samplesLabel "DMSO" "Enz" "DHT" \
    --legendLocation upper-right \
    --plotHeight 6 \
    --plotWidth 5 \
    --refPointLabel "" \
    --perGroup

plotProfile -m "${matrix_dir}/matrix_p300_AI_RI.gz" \
    -out "${plot_dir}/Profile_matrix_p300_AI_RI.gz_per_sample.pdf" \
    --colors darkcyan orchid \
    --regionsLabel "A(I)" "R(I)" \
    --samplesLabel "DMSO" "Enz" "DHT" \
    --legendLocation upper-right \
    --plotHeight 6 \
    --plotWidth 5 \
    --refPointLabel ""

plotProfile -m "${matrix_dir}/matrix_p300_AII_RII.gz" \
    -out "${plot_dir}/Profile_matrix_p300_AII_RII.gz.pdf" \
    --colors darkcyan orchid \
    --regionsLabel "A(II)" "R(II)" \
    --samplesLabel "DMSO" "Enz" "DHT" \
    --legendLocation upper-right \
    --plotHeight 6 \
    --plotWidth 5 \
    --refPointLabel "" \
    --perGroup

plotProfile -m "${matrix_dir}/matrix_p300_AII_RII.gz" \
    -out "${plot_dir}/Profile_matrix_p300_AII_RII.gz_per_sample.pdf" \
    --colors darkcyan orchid \
    --regionsLabel "A(II)" "R(II)" \
    --samplesLabel "DMSO" "Enz" "DHT" \
    --legendLocation upper-right \
    --plotHeight 6 \
    --plotWidth 5 \
    --refPointLabel ""

plotProfile -m "${matrix_dir}/matrix_p300_AI_RI_global.gz" \
    -out "${plot_dir}/Profile_matrix_p300_AI_RI_global.gz.pdf" \
    --colors darkcyan orchid purple \
    --regionsLabel "A(I)" "R(I)" "p300" \
    --samplesLabel "DMSO" "Enz" "DHT" \
    --legendLocation upper-right \
    --plotHeight 6 \
    --plotWidth 5 \
    --refPointLabel "" \
    --perGroup

plotProfile -m "${matrix_dir}/matrix_p300_AI_RI_global.gz" \
    -out "${plot_dir}/Profile_matrix_p300_AI_RI_global.gz_per_sample.pdf" \
    --colors darkcyan orchid purple \
    --regionsLabel "A(I)" "R(I)" "p300" \
    --samplesLabel "DMSO" "Enz" "DHT" \
    --legendLocation upper-right \
    --plotHeight 6 \
    --plotWidth 5 \
    --refPointLabel ""

plotProfile -m "${matrix_dir}/matrix_p300_AII_RII_global.gz" \
    -out "${plot_dir}/Profile_matrix_p300_AII_RII_global.gz.pdf" \
    --colors darkcyan orchid purple \
    --regionsLabel "A(II)" "R(II)" "p300" \
    --samplesLabel "DMSO" "Enz" "DHT" \
    --legendLocation upper-right \
    --plotHeight 6 \
    --plotWidth 5 \
    --refPointLabel "" \
    --perGroup

plotProfile -m "${matrix_dir}/matrix_p300_AII_RII_global.gz" \
    -out "${plot_dir}/Profile_matrix_p300_AII_RII_global.gz_per_sample.pdf" \
    --colors darkcyan orchid purple \
    --regionsLabel "A(II)" "R(II)" "p300" \
    --samplesLabel "DMSO" "Enz" "DHT" \
    --legendLocation upper-right \
    --plotHeight 6 \
    --plotWidth 5 \
    --refPointLabel ""
