#!/bin/bash
# Figure 8C - both panels, in the paper's house style.
#
# Style follows p300_VCaP_DMSO_Enz_DHT/scripts/manual/plotheatmap_p300.sh,
# Colour: every plotheatmap script in this family uses --colorList "white,<c>",
# never --colorMap (checked: atac darkcyan, foxa1/h3k27ac/p300 purple,
# mnase/nfib indigo). "white,purple" chosen by LP.
#
# The original plotHeatmap command for BRD4 (GSE148358) / RNApol (GSE55062) is
# not in the local tree - only the profile commands are, in re-plot/README.md.
# If an exact match to the published panel matters, check
# paper_plots_AI_RI_and_AII_RII/BRD4_GSE148358/ on the share.
#
# plotHeatmap draws its own profile strip, but gives no control over the line
# colours (it has no --colors option). That is why the teal/orchid profiles in
# the published panels were redrawn locally with
#   re-plot/plot_profile_per_sample_from_deeptools_matrix.py
# and composited over these heatmaps. Treat the strip plotHeatmap draws as a
# throwaway.

module load conda/miniforge3
conda activate deeptools

# Shared profile ceiling so the two panels are directly comparable.
# The published figure tops out at 0.4 BPM; adjust if the rerun differs.
YMAX=0.4

plotHeatmap -m RNApol_AI_RI_GSE55062.gz \
    -out matrix_RNApol_AI_RI_GSE55062_scaled.pdf \
    --colorList "white,purple" \
    --boxAroundHeatmaps no \
    --refPointLabel "A/H" \
    --regionsLabel "A(I)" "R(I)" \
    --samplesLabel "Ctr" "DHT" \
    --heatmapHeight 10 \
    --heatmapWidth 3.2 \
    --yMax ${YMAX}

plotHeatmap -m RNApol_AII_RII_GSE55062.gz \
    -out matrix_RNApol_AII_RII_GSE55062_scaled.pdf \
    --colorList "white,purple" \
    --boxAroundHeatmaps no \
    --refPointLabel "A/H" \
    --regionsLabel "A(II)" "R(II)" \
    --samplesLabel "Ctr" "DHT" \
    --heatmapHeight 10 \
    --heatmapWidth 3.2 \
    --yMax ${YMAX}
