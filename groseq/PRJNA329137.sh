#!/bin/bash
#SBATCH -p short
#SBATCH -c 2
#SBATCH -N 1
#SBATCH -t 0-03:00
#SBATCH --mem=8G
#SBATCH -o output_%j.out
#SBATCH -e error_%j.err

wget "ftp://ftp.sra.ebi.ac.uk/vol1/fastq/SRR392/007/SRR3923617/SRR3923617.fastq.gz" \
  "ftp://ftp.sra.ebi.ac.uk/vol1/fastq/SRR392/008/SRR3923618/SRR3923618.fastq.gz" \
  "ftp://ftp.sra.ebi.ac.uk/vol1/fastq/SRR392/009/SRR3923619/SRR3923619.fastq.gz" \
  "ftp://ftp.sra.ebi.ac.uk/vol1/fastq/SRR392/000/SRR3923620/SRR3923620.fastq.gz" \
  "ftp://ftp.sra.ebi.ac.uk/vol1/fastq/SRR392/001/SRR3923621/SRR3923621.fastq.gz" \
  "ftp://ftp.sra.ebi.ac.uk/vol1/fastq/SRR392/002/SRR3923622/SRR3923622.fastq.gz"
