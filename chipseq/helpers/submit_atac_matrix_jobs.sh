#!/bin/bash

set -euo pipefail

if [[ $# -lt 1 || $# -gt 3 ]]; then
    echo "Usage: $0 <job_manifest.tsv> [control_bw] [treatment_bw]" >&2
    exit 1
fi

job_manifest=$1
control_bw=${2:-${PROJECT_ROOT}/ATAC_bw/ATAC_VCaP-D_Control.wig.bw}
treatment_bw=${3:-${PROJECT_ROOT}/ATAC_bw/ATAC_VCaP-D_96hr_Enza.wig.bw}
output_dir="results/atac/matrices"
log_dir="results/atac/logs"

script_dir=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
slurm_script="$script_dir/../slurm/atac_compute_matrix.sh"
mkdir -p "$output_dir"
mkdir -p "$log_dir"

while IFS=$'\t' read -r job_name regions output_prefix; do
    if [[ $job_name == "job_name" ]]; then
        continue
    fi

    sbatch \
        --job-name="$job_name" \
        --output="${log_dir}/%x_%j.out" \
        --error="${log_dir}/%x_%j.err" \
        "$slurm_script" \
        "$output_dir" \
        "$output_prefix" \
        "$regions" \
        "$control_bw" \
        "$treatment_bw"
done < "$job_manifest"
