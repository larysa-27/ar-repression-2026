#!/bin/bash

set -euo pipefail

if [[ $# -lt 1 || $# -gt 2 ]]; then
    echo "Usage: $0 <job_manifest.tsv> [p300_bw]" >&2
    exit 1
fi

job_manifest=$1
p300_bw=${2:-${PROJECT_ROOT}/p300_GSM8064580/GSM8064580_VCaP_P300.bw}
output_dir="results/p300/matrices"
log_dir="results/p300/logs"

script_dir=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
slurm_script="$script_dir/../slurm/p300_compute_matrix.sh"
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
        "$p300_bw"
done < "$job_manifest"
