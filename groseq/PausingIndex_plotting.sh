#!/bin/bash
set -euo pipefail

cat > plus_av.sh << EOF
#!/bin/bash
#SBATCH -p short
#SBATCH -c 4 # Number of cores requested
#SBATCH -N 1 # Ensure that all cores are on one machine
#SBATCH -t 0-02:30 # Runtime in minutes
#SBATCH --mem=16G # Memory in GB (see also --mem-per-cpu)
#SBATCH -o output_%j.out # Standard out goes to this file
#SBATCH -e error_%j.err # Standard err goes to this file
module load conda/miniforge3
conda activate wiggletools

wiggletools mean ${PROJECT_ROOT}/GRO-seq/SRR3923617/SRR3923617.plus.bw ${PROJECT_ROOT}/GRO-seq/SRR3923618/SRR3923618.plus.bw  > EtOH_plus.wig
wiggletools mean ${PROJECT_ROOT}/GRO-seq/SRR3923619/SRR3923619.plus.bw ${PROJECT_ROOT}/GRO-seq/SRR3923620/SRR3923620.plus.bw  > DHT_0.5h_plus.wig
wiggletools mean ${PROJECT_ROOT}/GRO-seq/SRR3923621/SRR3923621.plus.bw ${PROJECT_ROOT}/GRO-seq/SRR3923622/SRR3923622.plus.bw  > DHT_2h_plus.wig
EOF
sbatch plus_av.sh

cat > minus_av.sh << EOF
#!/bin/bash
#SBATCH -p short
#SBATCH -c 4 # Number of cores requested
#SBATCH -N 1 # Ensure that all cores are on one machine
#SBATCH -t 0-02:30 # Runtime in minutes
#SBATCH --mem=16G # Memory in GB (see also --mem-per-cpu)
#SBATCH -o output_%j.out # Standard out goes to this file
#SBATCH -e error_%j.err # Standard err goes to this file
module load conda/miniforge3
conda activate wiggletools

wiggletools mean ${PROJECT_ROOT}/GRO-seq/SRR3923617/SRR3923617.minus.bw ${PROJECT_ROOT}/GRO-seq/SRR3923618/SRR3923618.minus.bw  > EtOH_minus.wig
wiggletools mean ${PROJECT_ROOT}/GRO-seq/SRR3923619/SRR3923619.minus.bw ${PROJECT_ROOT}/GRO-seq/SRR3923620/SRR3923620.minus.bw  > DHT_0.5h_minus.wig
wiggletools mean ${PROJECT_ROOT}/GRO-seq/SRR3923621/SRR3923621.minus.bw ${PROJECT_ROOT}/GRO-seq/SRR3923622/SRR3923622.minus.bw  > DHT_2h_minus.wig
EOF
sbatch minus_av.sh


cat > wigToBigWig_plus.sh << EOF
#!/bin/bash
#SBATCH -p short
#SBATCH -c 4 # Number of cores requested
#SBATCH -N 1 # Ensure that all cores are on one machine
#SBATCH -t 0-00:30 # Runtime in minutes
#SBATCH --mem=16G # Memory in GB (see also --mem-per-cpu)
#SBATCH -o output_%j.out # Standard out goes to this file
#SBATCH -e error_%j.err # Standard err goes to this file
module load conda/miniforge3
conda activate wigToBigWig
wigToBigWig EtOH_plus.wig http://hgdownload.soe.ucsc.edu/goldenPath/hg19/bigZips/hg19.chrom.sizes EtOH_plus.wig.bw
wigToBigWig DHT_0.5h_plus.wig http://hgdownload.soe.ucsc.edu/goldenPath/hg19/bigZips/hg19.chrom.sizes DHT_0.5h_plus.wig.bw
wigToBigWig DHT_2h_plus.wig http://hgdownload.soe.ucsc.edu/goldenPath/hg19/bigZips/hg19.chrom.sizes DHT_2h_plus.wig.bw
EOF
sbatch wigToBigWig_plus.sh



cat > wigToBigWig_minus.sh << EOF
#!/bin/bash
#SBATCH -p short
#SBATCH -c 4 # Number of cores requested
#SBATCH -N 1 # Ensure that all cores are on one machine
#SBATCH -t 0-00:30 # Runtime in minutes
#SBATCH --mem=16G # Memory in GB (see also --mem-per-cpu)
#SBATCH -o output_%j.out # Standard out goes to this file
#SBATCH -e error_%j.err # Standard err goes to this file
module load conda/miniforge3
conda activate wigToBigWig
wigToBigWig EtOH_minus.wig http://hgdownload.soe.ucsc.edu/goldenPath/hg19/bigZips/hg19.chrom.sizes EtOH_minus.wig.bw
wigToBigWig DHT_0.5h_minus.wig http://hgdownload.soe.ucsc.edu/goldenPath/hg19/bigZips/hg19.chrom.sizes DHT_0.5h_minus.wig.bw
wigToBigWig DHT_2h_minus.wig http://hgdownload.soe.ucsc.edu/goldenPath/hg19/bigZips/hg19.chrom.sizes DHT_2h_minus.wig.bw
EOF
sbatch wigToBigWig_minus.sh




cat > GRO_AI_RI_plus.sh << EOF
#!/bin/bash
#SBATCH -p short
#SBATCH -c 2 # Number of cores requested
#SBATCH -N 1 # Ensure that all cores are on one machine
#SBATCH -t 0-00:20 # Runtime in minutes
#SBATCH --mem=8G # Memory in GB (see also --mem-per-cpu)
#SBATCH -o output_%j.out # Standard out goes to this file
#SBATCH -e error_%j.err # Standard err goes to this file
# load the required modules for O2
module load conda/miniforge3
conda activate deeptools
computeMatrix scale-regions   -R ${PROJECT_ROOT}/GRO-seq/AI_50kb_plus_genes.bed.txt ${PROJECT_ROOT}/GRO-seq/RI_50kb_plus_genes.bed.txt  -S ${PROJECT_ROOT}/GRO-seq/EtOH_plus.wig.bw ${PROJECT_ROOT}/GRO-seq/DHT_0.5h_plus.wig.bw ${PROJECT_ROOT}/GRO-seq/DHT_2h_plus.wig.bw  --skipZeros -o matrix_GRO_AI_RI_plus.gz      --outFileNameMatrix GRO_AI_RI_plus.gz.tab      --outFileSortedRegions GRO_AI_RI_plus.gz.bed  -m 5000 -b 1000  --missingDataAsZero
EOF
sbatch GRO_AI_RI_plus.sh


plotProfile -m matrix_GRO_AI_RI_plus.gz \
             -out Profile_matrix_GRO_AI_RI_plus.gz.pdf \
             --colors black grey royalblue \
             --regionsLabel "A(I)" "R(I)" \
             --samplesLabel EtOH "DHT 0.5h" "DHT 2h" \
             --legendLocation upper-right \
             --plotHeight 6 \
             --plotWidth 5 \
             --perGroup 

             --yMax 0.2



cat > GRO_AII_RII_plus.sh << EOF
#!/bin/bash
#SBATCH -p short
#SBATCH -c 2 # Number of cores requested
#SBATCH -N 1 # Ensure that all cores are on one machine
#SBATCH -t 0-00:20 # Runtime in minutes
#SBATCH --mem=8G # Memory in GB (see also --mem-per-cpu)
#SBATCH -o output_%j.out # Standard out goes to this file
#SBATCH -e error_%j.err # Standard err goes to this file
# load the required modules for O2
module load conda/miniforge3
conda activate deeptools
computeMatrix scale-regions   -R ${PROJECT_ROOT}/GRO-seq/AII_50kb_plus_genes.bed.txt ${PROJECT_ROOT}/GRO-seq/RII_50kb_plus_genes.bed.txt  -S ${PROJECT_ROOT}/GRO-seq/EtOH_plus.wig.bw ${PROJECT_ROOT}/GRO-seq/DHT_0.5h_plus.wig.bw ${PROJECT_ROOT}/GRO-seq/DHT_2h_plus.wig.bw  --skipZeros -o matrix_GRO_AII_RII_plus.gz      --outFileNameMatrix GRO_AII_RII_plus.gz.tab      --outFileSortedRegions GRO_AII_RII_plus.gz.bed  -m 5000 -b 1000  --missingDataAsZero
EOF
sbatch GRO_AII_RII_plus.sh

plotProfile -m matrix_GRO_AII_RII_plus.gz \
             -out Profile_matrix_GRO_AII_RII_plus.gz.pdf \
             --colors black grey royalblue \
             --regionsLabel "A(II)" "R(II)" \
             --samplesLabel EtOH "DHT 0.5h" "DHT 2h" \
             --legendLocation upper-right \
             --plotHeight 6 \
             --plotWidth 5 \
             --perGroup

cat > GRO_AI_RI_minus.sh << EOF
#!/bin/bash
#SBATCH -p short
#SBATCH -c 2 # Number of cores requested
#SBATCH -N 1 # Ensure that all cores are on one machine
#SBATCH -t 0-00:20 # Runtime in minutes
#SBATCH --mem=8G # Memory in GB (see also --mem-per-cpu)
#SBATCH -o output_%j.out # Standard out goes to this file
#SBATCH -e error_%j.err # Standard err goes to this file
# load the required modules for O2
module load conda/miniforge3
conda activate deeptools
computeMatrix scale-regions   -R ${PROJECT_ROOT}/GRO-seq/AI_50kb_minus_genes.bed.txt ${PROJECT_ROOT}/GRO-seq/RI_50kb_minus_genes.bed.txt  -S ${PROJECT_ROOT}/GRO-seq/EtOH_minus.wig.bw ${PROJECT_ROOT}/GRO-seq/DHT_0.5h_minus.wig.bw ${PROJECT_ROOT}/GRO-seq/DHT_2h_minus.wig.bw  --skipZeros -o matrix_GRO_AI_RI_minus.gz      --outFileNameMatrix GRO_AI_RI_minus.gz.tab      --outFileSortedRegions GRO_AI_RI_minus.gz.bed  -m 5000 -a 1000 --missingDataAsZero
EOF
sbatch GRO_AI_RI_minus.sh


plotProfile -m matrix_GRO_AI_RI_minus.gz \
             -out Profile_matrix_GRO_AI_RI_minus.gz.pdf \
             --colors black grey royalblue \
             --regionsLabel "A(I)" "R(I)" \
             --samplesLabel EtOH "DHT 0.5h" "DHT 2h" \
             --legendLocation upper-right \
             --plotHeight 6 \
             --plotWidth 5 \
             --perGroup 

cat > GRO_AII_RII_minus.sh << EOF
#!/bin/bash
#SBATCH -p short
#SBATCH -c 2 # Number of cores requested
#SBATCH -N 1 # Ensure that all cores are on one machine
#SBATCH -t 0-00:20 # Runtime in minutes
#SBATCH --mem=8G # Memory in GB (see also --mem-per-cpu)
#SBATCH -o output_%j.out # Standard out goes to this file
#SBATCH -e error_%j.err # Standard err goes to this file
# load the required modules for O2
module load conda/miniforge3
conda activate deeptools
computeMatrix scale-regions   -R ${PROJECT_ROOT}/GRO-seq/AI_50kb_minus_genes.bed.txt ${PROJECT_ROOT}/GRO-seq/RI_50kb_minus_genes.bed.txt  -S ${PROJECT_ROOT}/GRO-seq/EtOH_minus.wig.bw ${PROJECT_ROOT}/GRO-seq/DHT_0.5h_minus.wig.bw ${PROJECT_ROOT}/GRO-seq/DHT_2h_minus.wig.bw  --skipZeros -o matrix_GRO_AII_RII_minus.gz      --outFileNameMatrix GRO_AII_RII_minus.gz.tab      --outFileSortedRegions GRO_AII_RII_minus.gz.bed  -m 5000 -a 1000  --missingDataAsZero
EOF
sbatch GRO_AII_RII_minus.sh


plotProfile -m matrix_GRO_AII_RII_minus.gz \
             -out Profile_matrix_GRO_AII_RII_minus.gz.pdf \
             --colors black grey royalblue \
             --regionsLabel "A(II)" "R(II)" \
             --samplesLabel EtOH "DHT 0.5h" "DHT 2h" \
             --legendLocation upper-right \
             --plotHeight 6 \
             --plotWidth 5 \
             --perGroup
