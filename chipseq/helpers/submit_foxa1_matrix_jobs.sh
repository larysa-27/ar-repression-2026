#!/bin/bash

set -euo pipefail

if [[ $# -lt 1 || $# -gt 2 ]]; then
    echo "Usage: $0 <job_manifest.tsv> [foxa1_bw]" >&2
    exit 1
fi

job_manifest=$1
foxa1_bw=${2:-${PROJECT_ROOT}/FOXA1_2022_bw/FOXA1_VCaP.wig.bw}
output_dir="results/foxa1/matrices"
log_dir="results/foxa1/logs"

script_dir=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
slurm_script="$script_dir/../slurm/foxa1_compute_matrix.sh"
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
        "$foxa1_bw"
done < "$job_manifest"
