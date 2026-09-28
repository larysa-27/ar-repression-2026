#!/bin/bash
set -euo pipefail

# 8) Calculate Pausing Index per each set of AI (AR_activated_6h_genes_50kb.txt), AII (AR_activated_24h_genes_50kb.txt),
# RI (AR_repressed_6h_genes_50kb.txt), RII (AR_repressed_24h_genes_50kb.txt) genes withing 50kb from TSS

# AR_repressed_6h_genes_50kb.txt = padj < 0.05, log2FC < 0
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


# AR_repressed_24h_genes_50kb.txt = padj < 0.05, log2FC < 0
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


# AR_activated_6h_genes_50kb.txt = padj < 0.05, log2FC > 0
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
}' AR_activated_6h_genes_50kb.txt pause_index_fixedBody_500_5k.tsv > pause_index_fixedBody_500_5k.tsv_AR_activated_6h_genes_50kb.txt.tsv


# AR_activated_24h_genes_50kb.txt = padj < 0.05, log2FC > 0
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


# subsetting for plotting
# I will use filtered gene lists padj < 0.05, FC > 0 or FC < 0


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
