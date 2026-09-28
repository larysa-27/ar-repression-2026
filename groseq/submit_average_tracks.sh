#!/bin/bash

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
INPUT_DIR="${INPUT_DIR:-${PROJECT_ROOT}/re-plot/GRO}"
OUTPUT_DIR="${1:-${INPUT_DIR}/averaged_tracks}"
CHROM_SIZES="${CHROM_SIZES:-${OUTPUT_DIR}/hg19.chrom.sizes}"
CHROM_SIZES_URL="http://hgdownload.soe.ucsc.edu/goldenPath/hg19/bigZips/hg19.chrom.sizes"

mkdir -p "${OUTPUT_DIR}"

if [[ ! -d "${INPUT_DIR}" ]]; then
  echo "Input directory not found: ${INPUT_DIR}" >&2
  exit 1
fi

if [[ ! -s "${CHROM_SIZES}" ]]; then
  if command -v curl >/dev/null 2>&1; then
    echo "Downloading hg19 chrom sizes to ${CHROM_SIZES}"
    curl -fsSL "${CHROM_SIZES_URL}" -o "${CHROM_SIZES}"
  elif command -v wget >/dev/null 2>&1; then
    echo "Downloading hg19 chrom sizes to ${CHROM_SIZES}"
    wget -qO "${CHROM_SIZES}" "${CHROM_SIZES_URL}"
  else
    echo "Missing ${CHROM_SIZES} and neither curl nor wget is available." >&2
    exit 1
  fi
fi

plus_job_id="$(
  sbatch --parsable \
    --chdir="${OUTPUT_DIR}" \
    --export=ALL,OUTPUT_DIR="${OUTPUT_DIR}",INPUT_DIR="${INPUT_DIR}" \
    "${SCRIPT_DIR}/average_plus.sh"
)"

minus_job_id="$(
  sbatch --parsable \
    --chdir="${OUTPUT_DIR}" \
    --export=ALL,OUTPUT_DIR="${OUTPUT_DIR}",INPUT_DIR="${INPUT_DIR}" \
    "${SCRIPT_DIR}/average_minus.sh"
)"

plus_bw_job_id="$(
  sbatch --parsable \
    --dependency=afterok:"${plus_job_id}" \
    --chdir="${OUTPUT_DIR}" \
    --export=ALL,OUTPUT_DIR="${OUTPUT_DIR}",CHROM_SIZES="${CHROM_SIZES}" \
    "${SCRIPT_DIR}/wig_to_bigwig_plus.sh"
)"

minus_bw_job_id="$(
  sbatch --parsable \
    --dependency=afterok:"${minus_job_id}" \
    --chdir="${OUTPUT_DIR}" \
    --export=ALL,OUTPUT_DIR="${OUTPUT_DIR}",CHROM_SIZES="${CHROM_SIZES}" \
    "${SCRIPT_DIR}/wig_to_bigwig_minus.sh"
)"

cat <<EOF
Submitted jobs:
  plus average:        ${plus_job_id}
  minus average:       ${minus_job_id}
  plus wigToBigWig:    ${plus_bw_job_id}
  minus wigToBigWig:   ${minus_bw_job_id}

Output directory:
  ${OUTPUT_DIR}
Input directory:
  ${INPUT_DIR}
EOF
