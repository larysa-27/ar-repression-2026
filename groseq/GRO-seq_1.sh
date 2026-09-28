GRO-seq

GSM2235679	VCaP_GROseq_EtOH_rep1				SRX1950163		ftp://ftp.sra.ebi.ac.uk/vol1/fastq/SRR392/007/SRR3923617/SRR3923617.fastq.gz
GSM2235680	VCaP_GROseq_EtOH_rep2				SRX1950164		ftp://ftp.sra.ebi.ac.uk/vol1/fastq/SRR392/008/SRR3923618/SRR3923618.fastq.gz
GSM2235681	VCaP_GROseq_R1881_30min_rep1				SRX1950165		ftp://ftp.sra.ebi.ac.uk/vol1/fastq/SRR392/009/SRR3923619/SRR3923619.fastq.gz
GSM2235682	VCaP_GROseq_R1881_30min_rep2				SRX1950166		ftp://ftp.sra.ebi.ac.uk/vol1/fastq/SRR392/000/SRR3923620/SRR3923620.fastq.gz
GSM2235683	VCaP_GROseq_R1881_2h_rep1				SRX1950167		ftp://ftp.sra.ebi.ac.uk/vol1/fastq/SRR392/001/SRR3923621/SRR3923621.fastq.gz
GSM2235684	VCaP_GROseq_R1881_2h_rep2				SRX1950168		ftp://ftp.sra.ebi.ac.uk/vol1/fastq/SRR392/002/SRR3923622/SRR3923622.fastq.gz
							
PRJNA329137							

cat > PRJNA329137.sh << EOF
#!/bin/bash
#SBATCH -p short
#SBATCH -c 2 # Number of cores requested
#SBATCH -N 1 # Ensure that all cores are on one machine
#SBATCH -t 0-03:00 # Runtime in minutes
#SBATCH --mem=8G # Memory in GB (see also --mem-per-cpu)
#SBATCH -o output_%j.out # Standard out goes to this file
#SBATCH -e error_%j.err # Standard err goes to this file
wget "ftp://ftp.sra.ebi.ac.uk/vol1/fastq/SRR392/007/SRR3923617/SRR3923617.fastq.gz" \
"ftp://ftp.sra.ebi.ac.uk/vol1/fastq/SRR392/008/SRR3923618/SRR3923618.fastq.gz" \
"ftp://ftp.sra.ebi.ac.uk/vol1/fastq/SRR392/009/SRR3923619/SRR3923619.fastq.gz" \
"ftp://ftp.sra.ebi.ac.uk/vol1/fastq/SRR392/000/SRR3923620/SRR3923620.fastq.gz" \
"ftp://ftp.sra.ebi.ac.uk/vol1/fastq/SRR392/001/SRR3923621/SRR3923621.fastq.gz" \
"ftp://ftp.sra.ebi.ac.uk/vol1/fastq/SRR392/002/SRR3923622/SRR3923622.fastq.gz"
EOF
sbatch PRJNA329137.sh


GRO-seq data analysis

module load conda/miniforge3
conda activate DNAmethyl


for i in $(ls *.fastq.gz|awk -F"." '{print $1;}'|uniq); do
mkdir $i
mv $i*fastq.gz $i
done



for i in $(ls -d */ | cut -f1 -d'/'); do
cd $i
cat > fastp.sbatch << EOF
#!/bin/bash
#SBATCH -p short
#SBATCH -c 2 # Number of cores requested
#SBATCH -N 1 # Ensure that all cores are on one machine
#SBATCH -t 0-00:07 # Runtime in minutes
#SBATCH --mem=8G # Memory in GB (see also --mem-per-cpu)
#SBATCH -o output_%j.out # Standard out goes to this file
#SBATCH -e error_%j.err # Standard err goes to this file
module load conda/miniforge3
conda activate DNAmethyl
fastp \
  -i $i'.fastq.gz' -o '$i'.trim.fastq.gz \
  --trim_poly_x --poly_x_min_len 10 \
  -q 20 -l 18 -h '$i'.fastp.html -j '$i'.fastp.json
EOF
sbatch fastp.sbatch
cd ..
done


wget -c ftp://ftp.ensembl.org/pub/grch37/current/fasta/homo_sapiens/dna/Homo_sapiens.GRCh37.dna.primary_assembly.fa.gz
gunzip -c Homo_sapiens.GRCh37.dna.primary_assembly.fa.gz > GRCh37.fa

wget -c ftp://ftp.ensembl.org/pub/grch37/current/gtf/homo_sapiens/Homo_sapiens.GRCh37.87.gtf.gz

zcat Homo_sapiens.GRCh37.87.gtf.gz \
  | awk -F'\t' '$3=="transcript" && ($0 ~ /transcript_biotype "(rRNA|Mt_rRNA|rRNA_pseudogene|tRNA|Mt_tRNA|tRNA_pseudogene)"/ || $0 ~ /transcript_type "(rRNA|Mt_rRNA|rRNA_pseudogene|tRNA|Mt_tRNA|tRNA_pseudogene)"/)' \
  > rrna_trna.GRCh37.gtf


conda activate gffread

gffread rrna_trna.GRCh37.gtf -g GRCh37.fa -w rrna_trna.GRCh37.fa

# 45S/47S rDNA (U13369.1)
curl -L   'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=U13369.1&rettype=fasta&retmode=text'   -o U13369.1.fa

# Combine
cat rrna_trna.GRCh37.fa U13369.1.fa > rrna_trna_plus_rDNA.GRCh37.fa

module load bowtie2/2.5.4

bowtie2-build rrna_trna_plus_rDNA.GRCh37.fa rrna_trna_plus_rDNA.GRCh37

for i in $(ls -d */ | cut -f1 -d'/'); do
cd $i
cat > rRNA_deplition.sbatch << EOF
#!/bin/bash
#SBATCH -p short
#SBATCH -c 4 # Number of cores requested
#SBATCH -N 1 # Ensure that all cores are on one machine
#SBATCH -t 0-00:30 # Runtime in minutes
#SBATCH --mem=16G # Memory in GB (see also --mem-per-cpu)
#SBATCH -o output_%j.out # Standard out goes to this file
#SBATCH -e error_%j.err # Standard err goes to this file
module load bowtie2/2.5.4
bowtie2 -x ${PROJECT_ROOT}/rRNA_tRNA/rrna_trna_plus_rDNA.GRCh37 -U $i'.trim.fastq.gz' --very-sensitive -p 4 --un '$i'.noRRNA.fastq.gz -S /dev/null
EOF
sbatch rRNA_deplition.sbatch
cd ..
done

bowtie2 -x rrna_trna_plus_rDNA.GRCh37 -U sample.trim.fastq.gz \
  --very-sensitive -p 8 --un sample.noRRNA.fastq.gz -S /dev/null





for i in $(ls -d */ | cut -f1 -d'/'); do
cd $i
cat > bowtie2.sbatch << EOF
#!/bin/bash
#SBATCH -p short
#SBATCH -c 4 # Number of cores requested
#SBATCH -N 1 # Ensure that all cores are on one machine
#SBATCH -t 0-01:30 # Runtime in minutes
#SBATCH --mem=16G # Memory in GB (see also --mem-per-cpu)
#SBATCH -o output_%j.out # Standard out goes to this file
#SBATCH -e error_%j.err # Standard err goes to this file
module load bowtie2/2.5.4
bowtie2 -x /n/groups/shared_databases/bowtie2_indexes/hg19 -U $i'.noRRNA.fastq.gz' --very-sensitive -p 4 -S '$i'.sam 2> '$i'.bowtie2.log
EOF
sbatch bowtie2.sbatch
cd ..
done



for i in $(ls -d */ | cut -f1 -d'/'); do
cd $i
cat > samtools.sbatch << EOF
#!/bin/bash
#SBATCH -p short
#SBATCH -c 4 # Number of cores requested
#SBATCH -N 1 # Ensure that all cores are on one machine
#SBATCH -t 0-01:30 # Runtime in minutes
#SBATCH --mem=16G # Memory in GB (see also --mem-per-cpu)
#SBATCH -o output_%j.out # Standard out goes to this file
#SBATCH -e error_%j.err # Standard err goes to this file
module load gcc/14.2.0 samtools/1.21
samtools view -b -@ 4 $i'.sam' | samtools sort -@ 4 -o '$i'.sorted.bam -
samtools index $i'.sorted.bam'
samtools view -b -q 20 -F 4 $i'.sorted.bam' > '$i'.q20.bam
samtools index $i'.q20.bam'

EOF
sbatch samtools.sbatch
cd ..
done



for i in $(ls -d */ | cut -f1 -d'/'); do
cd $i
cat > BW.sbatch << EOF
#!/bin/bash
#SBATCH -p short
#SBATCH -c 2 # Number of cores requested
#SBATCH -N 1 # Ensure that all cores are on one machine
#SBATCH -t 0-02:30 # Runtime in minutes
#SBATCH --mem=8G # Memory in GB (see also --mem-per-cpu)
#SBATCH -o output_%j.out # Standard out goes to this file
#SBATCH -e error_%j.err # Standard err goes to this file
module load conda/miniforge3
conda activate deeptools
bamCoverage -b $i'.q20.bam' -o '$i'.plus.bw --binSize 1 --Offset 1  --samFlagExclude 16 --minMappingQuality 20 --ignoreDuplicates
bamCoverage -b $i'.q20.bam' -o '$i'.minus.bw --binSize 1 --Offset 1  --samFlagInclude 16 --minMappingQuality 20 --ignoreDuplicates
EOF
sbatch BW.sbatch
cd ..
done



# 1) choose one transcript per gene (longest)
awk 'BEGIN{OFS="\t"}
$3=="transcript"{
  g=""; if (match($0,/gene_name "([^"]+)"/,a)) g=a[1]; else if (match($0,/gene_id "([^"]+)"/,a)) g=a[1];
  L=$5-$4+1; if (L>best[g]) { best[g]=L; rec[g]=$0 }
}
END{for(g in rec) print rec[g]}' hg19.refGene.gtf > transcripts.longest.gtf

# 2) make TSS(+20..+120) and gene body (TSS+500→TES), strand-aware
awk 'BEGIN{OFS="\t"; A=20; B=120; OFF=500}
$3=="transcript"{
  chr=$1; s=$4; e=$5; str=$7;
  gene=""; tx=""; if (match($0,/gene_name "([^"]+)"/,a)) gene=a[1]; else if (match($0,/gene_id "([^"]+)"/,a)) gene=a[1];
  if (match($0,/transcript_id "([^"]+)"/,t)) tx=t[1];
  tss=(str=="+")?s:e; tes=(str=="+")?e:s;

  # 1-bp TSS
  print chr, tss-1, tss, gene";"tx, 0, str > "tss_1bp.gene.bed";

  # pause window
  if (str=="+"){ ps=tss+A-1; pe=tss+B } else { ps=tss-B-1; pe=tss-A }
  if (pe>ps && ps>=0) print chr, ps, pe, gene";"tx, 0, str > "tss_plus20_120.gene.bed";

  # gene body
  if (str=="+"){ gs=tss+OFF-1; ge=tes } else { gs=tes-1; ge=tss-OFF }
  if (ge>gs && gs>=0) print chr, gs, ge, gene";"tx, 0, str > "gene_body_from_tss500.gene.bed";
}' transcripts.longest.gtf

# 3) clean & sort (good hygiene)
for f in tss_1bp.gene.bed tss_plus20_120.gene.bed gene_body_from_tss500.gene.bed; do
  awk 'BEGIN{OFS="\t"} $2>=0 && $3>$2' "$f" | bedtools sort -i - > "${f%.bed}.sorted.bed"
done


# Sense-only counts for pause and body (works for + and − in the same file)

for i in $(ls -d */ | cut -f1 -d'/'); do
cd $i
cat > coverage.sbatch << EOF
#!/bin/bash
#SBATCH -p short
#SBATCH -c 8 # Number of cores requested
#SBATCH -N 1 # Ensure that all cores are on one machine
#SBATCH -t 0-04:30 # Runtime in minutes
#SBATCH --mem=32G # Memory in GB (see also --mem-per-cpu)
#SBATCH -o output_%j.out # Standard out goes to this file
#SBATCH -e error_%j.err # Standard err goes to this file
module load bedtools/2.31.0
bedtools coverage -s -counts -a ${PROJECT_ROOT}/GRO-seq/tss_plus20_120.gene.bed -b $i'.q20.bam' > '$i'.promoter.cov.txt
bedtools coverage -s -counts -a ${PROJECT_ROOT}/GRO-seq/gene_body_from_tss500.gene.bed -b $i'.q20.bam' > '$i'.body.cov.txt
EOF
sbatch coverage.sbatch
cd ..
done

for i in $(ls -d */ | cut -f1 -d'/'); do
cd $i
cp $i'.promoter.cov.txt' ${PROJECT_ROOT}/gro_promoter
cd ..
done 


for i in $(ls -d */ | cut -f1 -d'/'); do
cd $i
cp $i'.body.cov.txt' ${PROJECT_ROOT}/gro_body
cd ..
done 


# Merge *.promoter.cov.txt by the first 6 columns; last column is the count
gawk -v OFS='\t' '
BEGIN{
  # derive sample names from filenames
  for (i=1; i<ARGC; i++){
    fn=ARGV[i]
    gsub(/^.*\//,"",fn)
    gsub(/\.promoter\.cov\.txt$/,"",fn)
    sample[i]=fn
  }
}
{
  key=$1"\t"$2"\t"$3"\t"$4"\t"$5"\t"$6
  cnt=$NF
  if(!(key in seen)){ order[++n]=key; seen[key]=1 }
  data[key, FILENAME]=cnt
}
END{
  # header
  header="chr\tstart\tend\tname\tscore\tstrand"
  for (i=1; i<ARGC; i++) header=header"\t"sample[i]
  print header

  # rows in the order we first encountered keys
  for (i=1; i<=n; i++){
    k=order[i]; line=k
    for (j=1; j<ARGC; j++){
      c=data[k, ARGV[j]]
      if (c=="") c=0
      line=line"\t"c
    }
    print line
  }
}' *.promoter.cov.txt > prom_counts_merged.tsv



# Merge *.body.cov.txt by the first 6 columns; last column is the count
gawk -v OFS='\t' '
BEGIN{
  # derive sample names from filenames
  for (i=1; i<ARGC; i++){
    fn=ARGV[i]
    gsub(/^.*\//,"",fn)
    gsub(/\.body\.cov\.txt$/,"",fn)
    sample[i]=fn
  }
}
{
  key=$1"\t"$2"\t"$3"\t"$4"\t"$5"\t"$6
  cnt=$NF
  if(!(key in seen)){ order[++n]=key; seen[key]=1 }
  data[key, FILENAME]=cnt
}
END{
  # header
  header="chr\tstart\tend\tname\tscore\tstrand"
  for (i=1; i<ARGC; i++) header=header"\t"sample[i]
  print header

  # rows in the order we first encountered keys
  for (i=1; i<=n; i++){
    k=order[i]; line=k
    for (j=1; j<ARGC; j++){
      c=data[k, ARGV[j]]
      if (c=="") c=0
      line=line"\t"c
    }
    print line
  }
}' *.body.cov.txt > body_counts_merged.tsv




####Lets try 20-250 Pausing region


awk 'BEGIN{OFS="\t"; A=20; B=250}
$3=="transcript"{
  chr=$1; s=$4; e=$5; st=$7
  gene=""; tx=""
  if (match($0,/gene_name "([^"]+)"/,a)) gene=a[1]; else if (match($0,/gene_id "([^"]+)"/,a)) gene=a[1]
  if (match($0,/transcript_id "([^"]+)"/,t)) tx=t[1]
  tss=(st=="+")?s:e
  if (st=="+"){ ps=tss+A-1; pe=tss+B } else { ps=tss-B-1; pe=tss-A }
  if (pe>ps && ps>=0) print chr, ps, pe, gene";"tx, 0, st
}' transcripts.longest.gtf  > tss_plus20_250.bed




for i in $(ls -d */ | cut -f1 -d'/'); do
cd $i
cat > coverage_20_250.sbatch << EOF
#!/bin/bash
#SBATCH -p short
#SBATCH -c 8 # Number of cores requested
#SBATCH -N 1 # Ensure that all cores are on one machine
#SBATCH -t 0-00:30 # Runtime in minutes
#SBATCH --mem=32G # Memory in GB (see also --mem-per-cpu)
#SBATCH -o output_%j.out # Standard out goes to this file
#SBATCH -e error_%j.err # Standard err goes to this file
module load bedtools/2.31.0
bedtools coverage -s -counts -a ${PROJECT_ROOT}/GRO-seq/tss_plus20_250.bed -b $i'.q20.bam' > '$i'.promoter_20_250.cov.txt
EOF
sbatch coverage_20_250.sbatch
cd ..
done

for i in $(ls -d */ | cut -f1 -d'/'); do
cd $i
cp $i'.promoter_20_250.cov.txt' ${PROJECT_ROOT}/gro_promoter_20_250
cd ..
done 


# Merge *.promoter_20_250.cov.txt by the first 6 columns; last column is the count
gawk -v OFS='\t' '
BEGIN{
  # derive sample names from filenames
  for (i=1; i<ARGC; i++){
    fn=ARGV[i]
    gsub(/^.*\//,"",fn)
    gsub(/\.promoter_20_250\.cov\.txt$/,"",fn)
    sample[i]=fn
  }
}
{
  key=$1"\t"$2"\t"$3"\t"$4"\t"$5"\t"$6
  cnt=$NF
  if(!(key in seen)){ order[++n]=key; seen[key]=1 }
  data[key, FILENAME]=cnt
}
END{
  # header
  header="chr\tstart\tend\tname\tscore\tstrand"
  for (i=1; i<ARGC; i++) header=header"\t"sample[i]
  print header

  # rows in the order we first encountered keys
  for (i=1; i<=n; i++){
    k=order[i]; line=k
    for (j=1; j<ARGC; j++){
      c=data[k, ARGV[j]]
      if (c=="") c=0
      line=line"\t"c
    }
    print line
  }
}' *.promoter_20_250.cov.txt > 




Normalize for the length 231

awk 'BEGIN{OFS="\t"; pc=0.00001}
NR==1{
  # print fixed header with _perbp columns
  printf "%s\t%s\t%s\t%s\t%s\t%s", $1,$2,$3,$4,$5,$6
  for(i=7;i<=NF;i++) printf "\t%s_perbp", $i
  print ""; next
}
{
  L = $3 - $2          # window length from BED
  printf "%s\t%s\t%s\t%s\t%s\t%s", $1,$2,$3,$4,$5,$6
  for(i=7;i<=NF;i++){
    val = ( $i + pc ) / L
    printf "\t%.6f", val
  }
  print ""
}' prom_20_250_counts_merged.tsv > prom_20_250_prom_perbp.tsv



Normalize for the gene body length 
awk 'BEGIN{OFS="\t"; pc=0.00001}
NR==1{
  # header with _perbp columns
  printf "%s\t%s\t%s\t%s\t%s\t%s", $1,$2,$3,$4,$5,$6
  for(i=7;i<=NF;i++) printf "\t%s_perbp", $i
  print ""; next
}
{
  L=$3-$2
  printf "%s\t%s\t%s\t%s\t%s\t%s", $1,$2,$3,$4,$5,$6
  for(i=7;i<=NF;i++){
    val = ( $i + pc ) / L
    printf "\t%.6f", val
  }
  print ""
}' body_counts_merged.tsv > body_perbp.tsv



PI index 
awk 'BEGIN{OFS="\t"}
# pass 1: read promoter per-bp table
FNR==1 && NR==FNR {for(i=7;i<=NF;i++) S[i]=$i; next}
NR==FNR {k=$4; for(i=7;i<=NF;i++) P[k,i]=$i; next}

# pass 2: read body per-bp and output PIs
FNR==1 {printf "gene_tx"; for(i=7;i<=NF;i++) printf "\tPI_%s", S[i]; print ""; next}
{
  k=$4; printf "%s", k;
  for(i=7;i<=NF;i++){
    bd=$i; pd=P[k,i];
    pi=(bd>0 ? pd/bd : "NA");
    printf "\t%.4f", pi;
  }
  print "";
}' prom_20_250_prom_perbp.tsv body_perbp.tsv > pause_index_from_perbp.tsv


AR_repressed_6h_genes_50kb.txt = padj < 0.05, log2FC < 0
# (optional) strip any Windows CR from the list
sed -i 's/\r$//' AR_repressed_6h_genes_50kb.txt

awk 'BEGIN{OFS="\t"}
NR==FNR { want[$1]=++n; order[n]=$1; next }           # read genes.txt
FNR==1 { header=$0; next }                            # save header (2nd file)
{
  split($1,a,";"); gene=a[1];
  if (gene in want) row[gene]=$0                      # keep whole line
}
END{
  print header;                                       # print header once
  for(i=1;i<=n;i++) if (order[i] in row) print row[order[i]];
}' AR_repressed_6h_genes_50kb.txt pause_index_from_perbp.tsv > pause_index_AR_repressed_6h_genes_50kb.txt.tsv


AR_repressed_24h_genes_50kb.txt = padj < 0.05, log2FC < 0
# (optional) strip any Windows CR from the list
sed -i 's/\r$//' AR_repressed_24h_genes_50kb.txt

awk 'BEGIN{OFS="\t"}
NR==FNR { want[$1]=++n; order[n]=$1; next }           # read genes.txt
FNR==1 { header=$0; next }                            # save header (2nd file)
{
  split($1,a,";"); gene=a[1];
  if (gene in want) row[gene]=$0                      # keep whole line
}
END{
  print header;                                       # print header once
  for(i=1;i<=n;i++) if (order[i] in row) print row[order[i]];
}' AR_repressed_24h_genes_50kb.txt pause_index_from_perbp.tsv > pause_index_AR_repressed_24h_genes_50kb.txt.tsv


AR_activated_6h_genes_50kb.txt = padj < 0.05, log2FC > 0
# (optional) strip any Windows CR from the list
sed -i 's/\r$//' AR_activated_6h_genes_50kb.txt

awk 'BEGIN{OFS="\t"}
NR==FNR { want[$1]=++n; order[n]=$1; next }           # read genes.txt
FNR==1 { header=$0; next }                            # save header (2nd file)
{
  split($1,a,";"); gene=a[1];
  if (gene in want) row[gene]=$0                      # keep whole line
}
END{
  print header;                                       # print header once
  for(i=1;i<=n;i++) if (order[i] in row) print row[order[i]];
}' AR_activated_6h_genes_50kb.txt pause_index_from_perbp.tsv > pause_index_AR_activated_6h_genes_50kb.txt.tsv



AR_activated_24h_genes_50kb.txt = padj < 0.05, log2FC > 0
# (optional) strip any Windows CR from the list
sed -i 's/\r$//' AR_activated_24h_genes_50kb.txt

awk 'BEGIN{OFS="\t"}
NR==FNR { want[$1]=++n; order[n]=$1; next }           # read genes.txt
FNR==1 { header=$0; next }                            # save header (2nd file)
{
  split($1,a,";"); gene=a[1];
  if (gene in want) row[gene]=$0                      # keep whole line
}
END{
  print header;                                       # print header once
  for(i=1;i<=n;i++) if (order[i] in row) print row[order[i]];
}' AR_activated_24h_genes_50kb.txt pause_index_from_perbp.tsv > pause_index_AR_activated_24h_genes_50kb.txt.tsv




#2 Build a fixed body BED (sense-aware), filtering too-short and too-long genes
#Keeps only genes whose total length ≥ 10,500 bp (so the fixed window fits) and ≤ 1,000,000 bp (you can change this).
#Produces exact 10,000 bp windows on the sense strand: [TSS+500, TSS+5,500) for “+”; [TSS−5,500, TSS−500) for “−”.
# inputs: transcripts.longest.gtf (already made)
awk 'BEGIN{
  OFS="\t";
  OFFSET=500;                 # start 500 bp after TSS
  WINDOW=5000;               # 5 kb window
  MIN_GENE_LEN=OFFSET+WINDOW; # must fit the window
  MAX_GENE_LEN=1000000;       # filter out ultra-long genes (tweak as you like)
}
$3=="transcript"{
  chr=$1; s=$4; e=$5; st=$7;

  # parse IDs
  gene=""; tx="";
  if (match($0,/gene_name "([^"]+)"/,a)) gene=a[1]; else if (match($0,/gene_id "([^"]+)"/,a)) gene=a[1];
  if (match($0,/transcript_id "([^"]+)"/,t)) tx=t[1];

  glen = e - s + 1;
  if (glen < MIN_GENE_LEN || glen > MAX_GENE_LEN) next;

  # TSS in 1-based; convert to 0-based for BED math
  tss = (st=="+") ? s : e;
  tss0 = tss - 1;

  if (st=="+"){
    bs = tss0 + OFFSET;
    be = bs + WINDOW;
  } else {
    be = tss0 - OFFSET;   # exclusive end
    bs = be - WINDOW;     # 10 kb upstream (toward smaller coords)
  }

  if (bs >= 0 && be > bs)
    print chr, bs, be, gene";"tx, 0, st;
}' transcripts.longest.gtf \
| bedtools sort -i - > gene_body_fixed_500_5k.gene.sorted.bed

# sanity: should print a single number "5000"
awk 'NR>1{print $3-$2}' gene_body_fixed_500_5k.gene.sorted.bed | sort -u

#3 Recount on the fixed body window and merge
for i in $(ls -d */ | cut -f1 -d'/'); do
cd $i
cat > coverage_fixed_500_5k.sbatch << EOF
#!/bin/bash
#SBATCH -p short
#SBATCH -c 8 # Number of cores requested
#SBATCH -N 1 # Ensure that all cores are on one machine
#SBATCH -t 0-00:10 # Runtime in minutes
#SBATCH --mem=32G # Memory in GB (see also --mem-per-cpu)
#SBATCH -o output_%j.out # Standard out goes to this file
#SBATCH -e error_%j.err # Standard err goes to this file
module load bedtools/2.31.0

bedtools coverage -s -counts -a ${PROJECT_ROOT}/GRO-seq/gene_body_fixed_500_5k.gene.sorted.bed -b $i'.q20.bam' > '$i'.body_fixed_500_5k_counts_merged.txt
EOF
sbatch coverage_fixed_500_5k.sbatch
cd ..
done


for i in $(ls -d */ | cut -f1 -d'/'); do
cd $i
cp $i'.body_fixed_500_5k_counts_merged.txt' ${PROJECT_ROOT}/gro_body_fixed_500_5k
cd ..
done 



#4 merge all body5k coverages into one table (robust to order/missing keys)
gawk -v OFS='\t' '
BEGIN{
  for(i=1;i<ARGC;i++){fn=ARGV[i]; gsub(/^.*\//,"",fn); gsub(/\.body_fixed_500_5k_counts_merged\.txt$/,"",fn); samp[i]=fn}
}
{
  key=$1"\t"$2"\t"$3"\t"$4"\t"$5"\t"$6;
  cnt=$NF;
  if(!(key in seen)){ order[++n]=key; seen[key]=1 }
  data[key,FILENAME]=cnt
}
END{
  # header
  printf "chr\tstart\tend\tname\tscore\tstrand";
  for(i=1;i<ARGC;i++) printf "\t%s", samp[i];
  print "";
  # rows
  for(i=1;i<=n;i++){
    k=order[i]; printf "%s", k;
    for(j=1;j<ARGC;j++){ c=data[k,ARGV[j]]; if(c=="") c=0; printf "\t%s", c }
    print ""
  }
}' *.body_fixed_500_5k_counts_merged.txt > body_fixed_500_5k_counts_merged.tsv


#5 Convert fixed-body counts to per-bp (5,000 bp) with a tiny pseudocount

awk 'BEGIN{OFS="\t"; pc=0.00001; L=5000}
NR==1{
  printf "%s\t%s\t%s\t%s\t%s\t%s", $1,$2,$3,$4,$5,$6;
  for(i=7;i<=NF;i++) printf "\t%s_perbp",$i;
  print ""; next
}
{
  printf "%s\t%s\t%s\t%s\t%s\t%s", $1,$2,$3,$4,$5,$6;
  for(i=7;i<=NF;i++){ val = ( $i + pc ) / L; printf "\t%.6f", val }
  print ""
}' body_fixed_500_5k_counts_merged.tsv > body_fixed_500_5k_perbp.tsv

#7 Recompute PI (promoter 20–250 per-bp / fixed-body per-bp), keeping sample names
(Uses your existing prom_20_250_prom_perbp.tsv.)

awk 'BEGIN{OFS="\t"}
# pass 1: promoter per-bp -> store by gene key and keep sample names
FNR==1 && NR==FNR { for(i=7;i<=NF;i++) S[i]=$i; next }
NR==FNR { key=$4; for(i=7;i<=NF;i++) P[key,i]=$i; next }

# pass 2: body (fixed 5k) per-bp -> output PIs
FNR==1 {
  printf "gene_tx";
  for(i=7;i<=NF;i++) printf "\tPI_%s", S[i];
  print ""; next
}
{
  key=$4; printf "%s", key;
  for(i=7;i<=NF;i++){
    bd=$i; pd=P[key,i]; pi=(bd>0? pd/bd : "NA");
    printf "\t%.4f", pi
  }
  print ""
}' prom_20_250_prom_perbp.tsv body_fixed_500_5k_perbp.tsv > pause_index_fixedBody_500_5k.tsv





#############################

#8 Calculate Pausing Index per each set of AI (AR_activated_6h_genes_50kb.txt), AII (AR_activated_24h_genes_50kb.txt), RI (AR_repressed_6h_genes_50kb.txt), RII (AR_repressed_24h_genes_50kb.txt) genes withing 50kb from TSS
#AR_repressed_6h_genes_50kb.txt = padj < 0.05, log2FC < 0
# (optional) strip any Windows CR from the list
sed -i 's/\r$//' AR_repressed_6h_genes_50kb.txt

awk 'BEGIN{OFS="\t"}
NR==FNR { want[$1]=++n; order[n]=$1; next }           # read genes.txt
FNR==1 { header=$0; next }                            # save header (2nd file)
{
  split($1,a,";"); gene=a[1];
  if (gene in want) row[gene]=$0                      # keep whole line
}
END{
  print header;                                       # print header once
  for(i=1;i<=n;i++) if (order[i] in row) print row[order[i]];
}' AR_repressed_6h_genes_50kb.txt pause_index_fixedBody_500_5k.tsv > pause_index_fixedBody_500_5k.tsv_AR_repressed_6h_genes_50kb.txt.tsv


#AR_repressed_24h_genes_50kb.txt = padj < 0.05, log2FC < 0
# (optional) strip any Windows CR from the list
sed -i 's/\r$//' AR_repressed_24h_genes_50kb.txt

awk 'BEGIN{OFS="\t"}
NR==FNR { want[$1]=++n; order[n]=$1; next }           # read genes.txt
FNR==1 { header=$0; next }                            # save header (2nd file)
{
  split($1,a,";"); gene=a[1];
  if (gene in want) row[gene]=$0                      # keep whole line
}
END{
  print header;                                       # print header once
  for(i=1;i<=n;i++) if (order[i] in row) print row[order[i]];
}' AR_repressed_24h_genes_50kb.txt pause_index_fixedBody_500_5k.tsv > pause_index_fixedBody_500_5k.tsv_AR_repressed_24h_genes_50kb.txt.tsv


#AR_activated_6h_genes_50kb.txt = padj < 0.05, log2FC > 0
# (optional) strip any Windows CR from the list
sed -i 's/\r$//' AR_activated_6h_genes_50kb.txt

awk 'BEGIN{OFS="\t"}
NR==FNR { want[$1]=++n; order[n]=$1; next }           # read genes.txt
FNR==1 { header=$0; next }                            # save header (2nd file)
{
  split($1,a,";"); gene=a[1];
  if (gene in want) row[gene]=$0                      # keep whole line
}
END{
  print header;                                       # print header once
  for(i=1;i<=n;i++) if (order[i] in row) print row[order[i]];
}' AR_activated_6h_genes_50kb.txt pause_index_fixedBody_500_5k.tsv > pause_index_fixedBody_500_5k.tsvAR_activated_6h_genes_50kb.txt.tsv



#AR_activated_24h_genes_50kb.txt = padj < 0.05, log2FC > 0
# (optional) strip any Windows CR from the list
sed -i 's/\r$//' AR_activated_24h_genes_50kb.txt

awk 'BEGIN{OFS="\t"}
NR==FNR { want[$1]=++n; order[n]=$1; next }           # read genes.txt
FNR==1 { header=$0; next }                            # save header (2nd file)
{
  split($1,a,";"); gene=a[1];
  if (gene in want) row[gene]=$0                      # keep whole line
}
END{
  print header;                                       # print header once
  for(i=1;i<=n;i++) if (order[i] in row) print row[order[i]];
}' AR_activated_24h_genes_50kb.txt pause_index_fixedBody_500_5k.tsv > pause_index_fixedBody_500_5k.tsv_AR_activated_24h_genes_50kb.txt.tsv





###########################
# subsetting for plotting 
I will use filtered gene lists padj < 0.05, FC > 0 or FC < 0


# keep order of genes.txt; output: chr  start  end  strand  gene   (GTF 1-based coords)
awk 'BEGIN{OFS="\t"}
NR==FNR{ if(!(seen[$1]++)) order[++n]=$1; want[$1]=1; next }
$3=="transcript"{
  g="";
  if (match($0,/gene_name "([^"]+)"/,a)) g=a[1];
  else if (match($0,/gene_id "([^"]+)"/,a)) g=a[1];
  if (!(g in want)) next;
  len=$5-$4+1;
  if (len>best[g]) {best[g]=len; rec[g]=$1"\t"$4"\t"$5"\t"$7"\t"g}
}
END{
  print "chr","start","end","strand","gene";
  for(i=1;i<=n;i++){ g=order[i]; if(g in rec) print rec[g]; else miss[++m]=g }
  if(m) for(i=1;i<=m;i++) print miss[i] > "genes_not_found.txt"
}' AR_repressed_6h_genes_50kb.txt hg19.refGene.gtf > AR_repressed_6h_genes_50kb_longest_transcript.tsv


awk 'BEGIN{OFS="\t"}
NR==FNR{ if(!(seen[$1]++)) order[++n]=$1; want[$1]=1; next }
$3=="transcript"{
  g="";
  if (match($0,/gene_name "([^"]+)"/,a)) g=a[1];
  else if (match($0,/gene_id "([^"]+)"/,a)) g=a[1];
  if (!(g in want)) next;
  len=$5-$4+1;
  if (len>best[g]) {best[g]=len; rec[g]=$1"\t"$4"\t"$5"\t"$7"\t"g}
}
END{
  print "chr","start","end","strand","gene";
  for(i=1;i<=n;i++){ g=order[i]; if(g in rec) print rec[g]; else miss[++m]=g }
  if(m) for(i=1;i<=m;i++) print miss[i] > "genes_not_found.txt"
}' AR_repressed_24h_genes_50kb.txt hg19.refGene.gtf > AR_repressed_24h_genes_50kb_longest_transcript.tsv


awk 'BEGIN{OFS="\t"}
NR==FNR{ if(!(seen[$1]++)) order[++n]=$1; want[$1]=1; next }
$3=="transcript"{
  g="";
  if (match($0,/gene_name "([^"]+)"/,a)) g=a[1];
  else if (match($0,/gene_id "([^"]+)"/,a)) g=a[1];
  if (!(g in want)) next;
  len=$5-$4+1;
  if (len>best[g]) {best[g]=len; rec[g]=$1"\t"$4"\t"$5"\t"$7"\t"g}
}
END{
  print "chr","start","end","strand","gene";
  for(i=1;i<=n;i++){ g=order[i]; if(g in rec) print rec[g]; else miss[++m]=g }
  if(m) for(i=1;i<=m;i++) print miss[i] > "genes_not_found.txt"
}' AR_activated_6h_genes_50kb.txt hg19.refGene.gtf > AR_activated_6h_genes_50kb_longest_transcript.tsv


awk 'BEGIN{OFS="\t"}
NR==FNR{ if(!(seen[$1]++)) order[++n]=$1; want[$1]=1; next }
$3=="transcript"{
  g="";
  if (match($0,/gene_name "([^"]+)"/,a)) g=a[1];
  else if (match($0,/gene_id "([^"]+)"/,a)) g=a[1];
  if (!(g in want)) next;
  len=$5-$4+1;
  if (len>best[g]) {best[g]=len; rec[g]=$1"\t"$4"\t"$5"\t"$7"\t"g}
}
END{
  print "chr","start","end","strand","gene";
  for(i=1;i<=n;i++){ g=order[i]; if(g in rec) print rec[g]; else miss[++m]=g }
  if(m) for(i=1;i<=m;i++) print miss[i] > "genes_not_found.txt"
}' AR_activated_24h_genes_50kb.txt hg19.refGene.gtf > AR_activated_24h_genes_50kb_longest_transcript.tsv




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
