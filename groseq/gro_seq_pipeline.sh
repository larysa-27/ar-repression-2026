#!/bin/bash
#SBATCH -p short
#SBATCH -c 1
#SBATCH -N 1
#SBATCH -t 0-00:30
#SBATCH --mem=2G
#SBATCH -o gro_seq_pipeline_%j.out
#SBATCH -e gro_seq_pipeline_%j.err

set -euo pipefail

# GRO-seq pipeline driver.
# Expected starting point:
#   - run from a directory containing *.fastq.gz files
#   - each FASTQ is named <sample>.fastq.gz
#
# The script will:
#   1. create one directory per sample and move FASTQs into place
#   2. submit fastp
#   3. submit rRNA/tRNA/rDNA depletion
#   4. submit hg19 alignment
#   5. submit BAM processing
#   6. submit strand-specific bigWig generation

PARTITION="${PARTITION:-short}"
FASTP_THREADS="${FASTP_THREADS:-2}"
FASTP_MEM="${FASTP_MEM:-8G}"
FASTP_TIME="${FASTP_TIME:-0-00:15}"

DEPL_THREADS="${DEPL_THREADS:-4}"
DEPL_MEM="${DEPL_MEM:-16G}"
DEPL_TIME="${DEPL_TIME:-0-00:30}"
RRNA_INDEX="${RRNA_INDEX:-${PROJECT_ROOT}/rRNA_tRNA/rrna_trna_plus_rDNA.GRCh37}"

ALIGN_THREADS="${ALIGN_THREADS:-4}"
ALIGN_MEM="${ALIGN_MEM:-16G}"
ALIGN_TIME="${ALIGN_TIME:-0-01:30}"
GENOME_INDEX="${GENOME_INDEX:-/n/groups/shared_databases/bowtie2_indexes/hg19}"

SAMTOOLS_THREADS="${SAMTOOLS_THREADS:-4}"
SAMTOOLS_MEM="${SAMTOOLS_MEM:-16G}"
SAMTOOLS_TIME="${SAMTOOLS_TIME:-0-01:30}"

BW_THREADS="${BW_THREADS:-2}"
BW_MEM="${BW_MEM:-8G}"
BW_TIME="${BW_TIME:-0-02:30}"

shopt -s nullglob

submit_job() {
  local sample="$1"
  local stage="$2"
  local dependency="${3:-}"
  local cmd=()

  cmd=(sbatch --parsable)
  if [[ -n "${dependency}" ]]; then
    cmd+=(--dependency="afterok:${dependency}")
  fi
  cmd+=("${sample}/${stage}")

  "${cmd[@]}"
}

initialize_sample_dirs() {
  local fastqs=(*.fastq.gz)
  local sample

  if [[ ${#fastqs[@]} -eq 0 ]]; then
    echo "No *.fastq.gz files found in $(pwd)" >&2
    exit 1
  fi

  for fastq in "${fastqs[@]}"; do
    sample="${fastq%.fastq.gz}"
    mkdir -p "${sample}"
    mv -n "${fastq}" "${sample}/${sample}.fastq.gz"
  done
}

write_fastp_job() {
  local sample="$1"
  cat > "${sample}/fastp.sbatch" <<EOF
#!/bin/bash
#SBATCH -p ${PARTITION}
#SBATCH -c ${FASTP_THREADS}
#SBATCH -N 1
#SBATCH -t ${FASTP_TIME}
#SBATCH --mem=${FASTP_MEM}
#SBATCH -o ${sample}/fastp_%j.out
#SBATCH -e ${sample}/fastp_%j.err

set -euo pipefail
module load conda/miniforge3
source "\$(conda info --base)/etc/profile.d/conda.sh"
conda activate DNAmethyl

fastp \
  -i "${sample}/${sample}.fastq.gz" \
  -o "${sample}/${sample}.trim.fastq.gz" \
  --trim_poly_x \
  --poly_x_min_len 10 \
  -q 20 \
  -l 18 \
  -h "${sample}/${sample}.fastp.html" \
  -j "${sample}/${sample}.fastp.json"
EOF
}

write_depletion_job() {
  local sample="$1"
  cat > "${sample}/rRNA_depletion.sbatch" <<EOF
#!/bin/bash
#SBATCH -p ${PARTITION}
#SBATCH -c ${DEPL_THREADS}
#SBATCH -N 1
#SBATCH -t ${DEPL_TIME}
#SBATCH --mem=${DEPL_MEM}
#SBATCH -o ${sample}/depletion_%j.out
#SBATCH -e ${sample}/depletion_%j.err

set -euo pipefail
module load bowtie2/2.5.4

bowtie2 \
  -x "${RRNA_INDEX}" \
  -U "${sample}/${sample}.trim.fastq.gz" \
  --very-sensitive \
  -p ${DEPL_THREADS} \
  --un "${sample}/${sample}.noRRNA.fastq.gz" \
  -S /dev/null
EOF
}

write_alignment_job() {
  local sample="$1"
  cat > "${sample}/bowtie2.sbatch" <<EOF
#!/bin/bash
#SBATCH -p ${PARTITION}
#SBATCH -c ${ALIGN_THREADS}
#SBATCH -N 1
#SBATCH -t ${ALIGN_TIME}
#SBATCH --mem=${ALIGN_MEM}
#SBATCH -o ${sample}/align_%j.out
#SBATCH -e ${sample}/align_%j.err

set -euo pipefail
module load bowtie2/2.5.4

bowtie2 \
  -x "${GENOME_INDEX}" \
  -U "${sample}/${sample}.noRRNA.fastq.gz" \
  --very-sensitive \
  -p ${ALIGN_THREADS} \
  -S "${sample}/${sample}.sam" \
  2> "${sample}/${sample}.bowtie2.log"
EOF
}

write_samtools_job() {
  local sample="$1"
  cat > "${sample}/samtools.sbatch" <<EOF
#!/bin/bash
#SBATCH -p ${PARTITION}
#SBATCH -c ${SAMTOOLS_THREADS}
#SBATCH -N 1
#SBATCH -t ${SAMTOOLS_TIME}
#SBATCH --mem=${SAMTOOLS_MEM}
#SBATCH -o ${sample}/samtools_%j.out
#SBATCH -e ${sample}/samtools_%j.err

set -euo pipefail
module load gcc/14.2.0 samtools/1.21

samtools view -b -@ ${SAMTOOLS_THREADS} "${sample}/${sample}.sam" \
  | samtools sort -@ ${SAMTOOLS_THREADS} -o "${sample}/${sample}.sorted.bam" -

samtools index "${sample}/${sample}.sorted.bam"
samtools view -b -q 20 -F 4 "${sample}/${sample}.sorted.bam" > "${sample}/${sample}.q20.bam"
samtools index "${sample}/${sample}.q20.bam"
EOF
}

write_bigwig_job() {
  local sample="$1"
  cat > "${sample}/bigwig.sbatch" <<EOF
#!/bin/bash
#SBATCH -p ${PARTITION}
#SBATCH -c ${BW_THREADS}
#SBATCH -N 1
#SBATCH -t ${BW_TIME}
#SBATCH --mem=${BW_MEM}
#SBATCH -o ${sample}/bigwig_%j.out
#SBATCH -e ${sample}/bigwig_%j.err

set -euo pipefail
module load conda/miniforge3
source "\$(conda info --base)/etc/profile.d/conda.sh"
conda activate deeptools

bamCoverage \
  -b "${sample}/${sample}.q20.bam" \
  -o "${sample}/${sample}.plus.bw" \
  --binSize 1 \
  --Offset 1 \
  --samFlagExclude 16 \
  --minMappingQuality 20 \
  --ignoreDuplicates

bamCoverage \
  -b "${sample}/${sample}.q20.bam" \
  -o "${sample}/${sample}.minus.bw" \
  --binSize 1 \
  --Offset 1 \
  --samFlagInclude 16 \
  --minMappingQuality 20 \
  --ignoreDuplicates
EOF
}

main() {
  local sample
  local fastp_job
  local depl_job
  local align_job
  local samtools_job
  local bw_job

  initialize_sample_dirs

  for dir in */; do
    sample="${dir%/}"
    [[ "${sample}" == "scripts" ]] && continue

    if [[ ! -f "${sample}/${sample}.fastq.gz" ]]; then
      echo "Skipping ${sample}: missing ${sample}/${sample}.fastq.gz" >&2
      continue
    fi

    write_fastp_job "${sample}"
    write_depletion_job "${sample}"
    write_alignment_job "${sample}"
    write_samtools_job "${sample}"
    write_bigwig_job "${sample}"

    fastp_job="$(submit_job "${sample}" "fastp.sbatch")"
    depl_job="$(submit_job "${sample}" "rRNA_depletion.sbatch" "${fastp_job}")"
    align_job="$(submit_job "${sample}" "bowtie2.sbatch" "${depl_job}")"
    samtools_job="$(submit_job "${sample}" "samtools.sbatch" "${align_job}")"
    bw_job="$(submit_job "${sample}" "bigwig.sbatch" "${samtools_job}")"

    printf "%s\tfastp:%s\tdepletion:%s\talign:%s\tsamtools:%s\tbigwig:%s\n" \
      "${sample}" "${fastp_job}" "${depl_job}" "${align_job}" "${samtools_job}" "${bw_job}"
  done
}

main "$@"
