#!/bin/bash

set -euo pipefail

if [[ $# -lt 1 || $# -gt 3 ]]; then
    echo "Usage: $0 <job_manifest.tsv> [dht_bw] [enza_bw]" >&2
    exit 1
fi

job_manifest=$1
dht_bw=${2:-input/FL_DHT_VCaP.wig.bw}
enza_bw=${3:-input/FL_Enza_VCaP.wig.bw}
output_dir="results/ar_vcap_3regions/matrices"
log_dir="results/ar_vcap_3regions/logs"

script_dir=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
slurm_script="$script_dir/../slurm/ar_vcap_compute_matrix.sh"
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
        "$dht_bw" \
        "$enza_bw"
done < "$job_manifest"
