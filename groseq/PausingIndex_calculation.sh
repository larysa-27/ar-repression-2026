#!/bin/bash
set -euo pipefail

# 1) choose one transcript per gene (longest)
awk 'BEGIN{OFS="\t"}
$3=="transcript"{
  g=""; if (match($0,/gene_name "([^"]+)"/,a)) g=a[1]; else if (match($0,/gene_id "([^"]+)"/,a)) g=a[1];
  L=$5-$4+1; if (L>best[g]) { best[g]=L; rec[g]=$0 }
}
END{for(g in rec) print rec[g]}' hg19.refGene.gtf > transcripts.longest.gtf

# 2) Build a fixed body BED (sense-aware), filtering too-short and too-long genes
# Keeps only genes whose total length >= 5,500 bp (so the fixed window fits) and <= 1,000,000 bp.
# Produces exact 5,000 bp windows on the sense strand:
#   [+] [TSS+500, TSS+5500)
#   [-] [TSS-5500, TSS-500)
# inputs: transcripts.longest.gtf (already made)
awk 'BEGIN{
  OFS="\t";
  OFFSET=500;                  # start 500 bp after TSS
  WINDOW=5000;                 # 5 kb window
  MIN_GENE_LEN=OFFSET+WINDOW;  # must fit the window
  MAX_GENE_LEN=1000000;        # filter out ultra-long genes (tweak as you like)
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
    bs = be - WINDOW;     # 5 kb upstream on the sense strand
  }

  if (bs >= 0 && be > bs)
    print chr, bs, be, gene";"tx, 0, st;
}' transcripts.longest.gtf \
| bedtools sort -i - > gene_body_fixed_500_5k.gene.sorted.bed

# sanity: should print a single number "5000"
awk '{print $3-$2}' gene_body_fixed_500_5k.gene.sorted.bed | sort -u

# 3) Recount on the fixed body window
# Submits one coverage job per sample directory.
# Expected input in each sample directory: <sample>.q20.bam
for dir in */; do
  i="${dir%/}"
  [ "${i}" = "scripts" ] && continue
  [ -f "${i}/${i}.q20.bam" ] || continue
  cd "${i}"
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

bedtools coverage -s -counts -a ../gene_body_fixed_500_5k.gene.sorted.bed -b ${i}.q20.bam > ${i}.body_fixed_500_5k_counts.txt
EOF
  sbatch coverage_fixed_500_5k.sbatch
  cd ..
done


# 4) merge all body5k coverages into one table (robust to order/missing keys)
# Reads per-sample outputs directly from the sample directories.
gawk -v OFS='\t' '
BEGIN{
  for(i=1;i<ARGC;i++){
    fn=ARGV[i]
    gsub(/^.*\//,"",fn)
    gsub(/\.body_fixed_500_5k_counts\.txt$/,"",fn)
    samp[i]=fn
  }
}
{
  key=$1"\t"$2"\t"$3"\t"$4"\t"$5"\t"$6
  cnt=$NF
  if(!(key in seen)){ order[++n]=key; seen[key]=1 }
  data[key,FILENAME]=cnt
}
END{
  # header
  printf "chr\tstart\tend\tname\tscore\tstrand"
  for(i=1;i<ARGC;i++) printf "\t%s", samp[i]
  print ""

  # rows
  for(i=1;i<=n;i++){
    k=order[i]
    printf "%s", k
    for(j=1;j<ARGC;j++){
      c=data[k,ARGV[j]]
      if(c=="") c=0
      printf "\t%s", c
    }
    print ""
  }
}' */*.body_fixed_500_5k_counts.txt > body_fixed_500_5k_counts_merged.tsv


# 5) Convert fixed-body counts to per-bp (5,000 bp) with a tiny pseudocount
awk 'BEGIN{OFS="\t"; pc=0.00001; L=5000}
NR==1{
  printf "%s\t%s\t%s\t%s\t%s\t%s", $1,$2,$3,$4,$5,$6
  for(i=7;i<=NF;i++) printf "\t%s_perbp",$i
  print ""; next
}
{
  printf "%s\t%s\t%s\t%s\t%s\t%s", $1,$2,$3,$4,$5,$6
  for(i=7;i<=NF;i++){ val = ( $i + pc ) / L; printf "\t%.6f", val }
  print ""
}' body_fixed_500_5k_counts_merged.tsv > body_fixed_500_5k_perbp.tsv

# 6) Identify 20-250 pausing region
awk 'BEGIN{OFS="\t"; A=20; B=250}
$3=="transcript"{
  chr=$1; s=$4; e=$5; st=$7
  gene=""; tx=""
  if (match($0,/gene_name "([^"]+)"/,a)) gene=a[1]; else if (match($0,/gene_id "([^"]+)"/,a)) gene=a[1]
  if (match($0,/transcript_id "([^"]+)"/,t)) tx=t[1]
  tss=(st=="+")?s:e
  if (st=="+"){ ps=tss+A-1; pe=tss+B } else { ps=tss-B-1; pe=tss-A }
  if (pe>ps && ps>=0) print chr, ps, pe, gene";"tx, 0, st
}' transcripts.longest.gtf > tss_plus20_250.bed

# 7) Recount on the 20-250 pausing window
# Submits one coverage job per sample directory.
# Expected input in each sample directory: <sample>.q20.bam
for dir in */; do
  i="${dir%/}"
  [ "${i}" = "scripts" ] && continue
  [ -f "${i}/${i}.q20.bam" ] || continue
  cd "${i}"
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

bedtools coverage -s -counts -a ../tss_plus20_250.bed -b ${i}.q20.bam > ${i}.promoter_20_250.cov.txt
EOF
  sbatch coverage_20_250.sbatch
  cd ..
done


# 8) Merge promoter_20_250 coverage files by the first 6 columns; last column is the count
# Reads per-sample outputs directly from the sample directories.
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
}' */*.promoter_20_250.cov.txt > prom_20_250_counts_merged.tsv


# 9) Normalize promoter counts by window length
# For the 20-250 window, the BED length should be 231 bp.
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

# 10) Recompute PI (promoter 20-250 per-bp / fixed-body per-bp), keeping sample names
# Uses existing prom_20_250_prom_perbp.tsv.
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
