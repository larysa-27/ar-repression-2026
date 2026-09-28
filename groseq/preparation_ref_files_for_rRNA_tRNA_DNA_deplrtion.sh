#!/bin/bash
set -euo pipefail

# Prepare reference files for rRNA/tRNA/rDNA depletion.

GENOME_FA_GZ="Homo_sapiens.GRCh37.dna.primary_assembly.fa.gz"
GENOME_FA="GRCh37.fa"
GTF_GZ="Homo_sapiens.GRCh37.87.gtf.gz"
RRNA_TRNA_GTF="rrna_trna.GRCh37.gtf"
RRNA_TRNA_FA="rrna_trna.GRCh37.fa"
RDNA_FA="U13369.1.fa"
COMBINED_FA="rrna_trna_plus_rDNA.GRCh37.fa"
INDEX_PREFIX="rrna_trna_plus_rDNA.GRCh37"

wget -c "ftp://ftp.ensembl.org/pub/grch37/current/fasta/homo_sapiens/dna/${GENOME_FA_GZ}"
gunzip -c "${GENOME_FA_GZ}" > "${GENOME_FA}"

wget -c "ftp://ftp.ensembl.org/pub/grch37/current/gtf/homo_sapiens/${GTF_GZ}"

zcat "${GTF_GZ}" \
  | awk -F'\t' '$3=="transcript" && ($0 ~ /transcript_biotype "(rRNA|Mt_rRNA|rRNA_pseudogene|tRNA|Mt_tRNA|tRNA_pseudogene)"/ || $0 ~ /transcript_type "(rRNA|Mt_rRNA|rRNA_pseudogene|tRNA|Mt_tRNA|tRNA_pseudogene)"/)' \
  > "${RRNA_TRNA_GTF}"

module load conda/miniforge3
conda activate gffread

gffread "${RRNA_TRNA_GTF}" -g "${GENOME_FA}" -w "${RRNA_TRNA_FA}"

# 45S/47S rDNA (U13369.1)
curl -L \
  'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=U13369.1&rettype=fasta&retmode=text' \
  -o "${RDNA_FA}"

cat "${RRNA_TRNA_FA}" "${RDNA_FA}" > "${COMBINED_FA}"

module load bowtie2/2.5.4
bowtie2-build "${COMBINED_FA}" "${INDEX_PREFIX}"
