#!/bin/bash

set -euo pipefail
module load conda/miniforge3
conda activate deeptools
matrix_dir="results/mnase/matrices"
plot_dir="results/mnase/plots"
mkdir -p "$plot_dir"

plotProfile -m "${matrix_dir}/matrix_MNase_AI_RI.gz" \
    -out "${plot_dir}/Profile_matrix_MNase_AI_RI.gz.pdf" \
    --colors darkcyan orchid \
    --regionsLabel "A(I)" "R(I)" \
    --samplesLabel VCaP \
    --legendLocation none \
    --plotHeight 6 \
    --plotWidth 5 \
    --refPointLabel "" \
    --perGroup

plotProfile -m "${matrix_dir}/matrix_MNase_AI_RI.gz" \
    -out "${plot_dir}/Profile_matrix_MNase_AI_RI.gz_per_sample.pdf" \
    --colors darkcyan orchid \
    --regionsLabel "A(I)" "R(I)" \
    --samplesLabel VCaP \
    --legendLocation best \
    --plotHeight 6 \
    --plotWidth 5 \
    --refPointLabel "" \
    --yMax 0.1

plotProfile -m "${matrix_dir}/matrix_MNase_AI_RI_global.gz" \
    -out "${plot_dir}/Profile_matrix_MNase_AI_RI_global.gz.pdf" \
    --colors darkcyan orchid purple \
    --regionsLabel "A(I)" "R(I)" "ATAC" \
    --samplesLabel VCaP \
    --legendLocation best \
    --plotHeight 6 \
    --plotWidth 5 \
    --refPointLabel "" \
    --yMax 0.1 \
    --perGroup

plotProfile -m "${matrix_dir}/matrix_MNase_AI_RI_global.gz" \
    -out "${plot_dir}/Profile_matrix_MNase_AI_RI_global.gz_per_sample.pdf" \
    --colors darkcyan orchid purple \
    --regionsLabel "A(I)" "R(I)" "ATAC" \
    --samplesLabel VCaP \
    --legendLocation best \
    --plotHeight 6 \
    --plotWidth 5 \
    --refPointLabel "" \
    --yMax 0.1

plotProfile -m "${matrix_dir}/matrix_MNase_AI_RI_global_merged.gz" \
    -out "${plot_dir}/Profile_matrix_MNase_AI_RI_global_merged.gz_per_group.pdf" \
    --colors darkcyan orchid purple royalblue \
    --regionsLabel "A(I)" "R(I)" "ATACi" "ATACm" \
    --samplesLabel VCaP \
    --legendLocation best \
    --plotHeight 6 \
    --plotWidth 5 \
    --refPointLabel "" \
    --yMax 0.1 \
    --perGroup


    plotProfile -m "${matrix_dir}/matrix_MNase_AI_RI_global_merged.gz" \
    -out "${plot_dir}/Profile_matrix_MNase_AI_RI_global_merged.gz_per_sample.pdf" \
    --colors darkcyan orchid purple royalblue \
    --regionsLabel "A(I)" "R(I)" "ATACi" "ATACm" \
    --samplesLabel VCaP \
    --legendLocation best \
    --plotHeight 6 \
    --plotWidth 5 \
    --refPointLabel "" \
    --yMax 0.1
   

plotProfile -m "${matrix_dir}/matrix_MNase_AII_RII.gz" \
    -out "${plot_dir}/Profile_matrix_MNase_AII_RII.gz.pdf" \
    --colors darkcyan orchid purple \
    --regionsLabel "A(II)" "R(II)" \
    --samplesLabel VCaP \
    --legendLocation best \
    --plotHeight 6 \
    --plotWidth 5 \
    --refPointLabel "" \
    --yMax 0.1 \
    --perGroup

plotProfile -m "${matrix_dir}/matrix_MNase_AII_RII.gz" \
    -out "${plot_dir}/Profile_matrix_MNase_AII_RII.gz_per_sample.pdf" \
    --colors darkcyan orchid purple \
    --regionsLabel "A(II)" "R(II)" \
    --samplesLabel VCaP \
    --legendLocation best \
    --plotHeight 6 \
    --plotWidth 5 \
    --refPointLabel "" \
    --yMax 0.1 

plotProfile -m "${matrix_dir}/matrix_MNase_AII_RII_global.gz" \
    -out "${plot_dir}/Profile_matrix_MNase_AII_RII_global.gz.pdf" \
    --colors darkcyan orchid purple \
    --regionsLabel "A(II)" "R(II)" "ATAC" \
    --samplesLabel VCaP \
    --legendLocation best \
    --plotHeight 6 \
    --plotWidth 5 \
    --refPointLabel "" \
    --perGroup \
    --yMax 0.1

plotProfile -m "${matrix_dir}/matrix_MNase_AII_RII_global.gz" \
    -out "${plot_dir}/Profile_matrix_MNase_AII_RII_global.gz_per_sample.pdf" \
    --colors darkcyan orchid purple \
    --regionsLabel "A(II)" "R(II)" "ATAC" \
    --samplesLabel VCaP \
    --legendLocation best \
    --plotHeight 6 \
    --plotWidth 5 \
    --refPointLabel "" \
    --yMax 0.1

plotProfile -m "${matrix_dir}/matrix_MNase_AII_RII_global_merged.gz" \
    -out "${plot_dir}/Profile_matrix_MNase_AII_RII_global_merged.gz_per_group.pdf" \
    --colors darkcyan orchid purple royalblue \
    --regionsLabel "A(II)" "R(II)" "ATACi" "ATACm" \
    --samplesLabel VCaP \
    --legendLocation best \
    --plotHeight 6 \
    --plotWidth 5 \
    --refPointLabel "" \
    --perGroup \
    --yMax 0.1


plotProfile -m "${matrix_dir}/matrix_MNase_AII_RII_global_merged.gz" \
    -out "${plot_dir}/Profile_matrix_MNase_AII_RII_global_merged.gz_per_sample.pdf" \
    --colors darkcyan orchid purple royalblue \
    --regionsLabel "A(II)" "R(II)" "ATACi" "ATACm" \
    --samplesLabel VCaP \
    --legendLocation best \
    --plotHeight 6 \
    --plotWidth 5 \
    --refPointLabel "" \
    --yMax 0.1
