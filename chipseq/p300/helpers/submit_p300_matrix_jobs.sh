#!/bin/bash

set -euo pipefail

if [[ $# -lt 1 || $# -gt 4 ]]; then
    echo "Usage: $0 <job_manifest.tsv> [dmso_bw] [enz_bw] [dht_bw]" >&2
    exit 1
fi

job_manifest=$1
dmso_bw=${2:-results/tracks/p300_VCaP_DMSO.wig.bw}
enz_bw=${3:-results/tracks/p300_VCaP_Enz.wig.bw}
dht_bw=${4:-results/tracks/p300_VCaP_DHT.wig.bw}
output_dir="results/matrices"
log_dir="results/logs"

script_dir=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
slurm_script="$script_dir/../slurm/p300_compute_matrix.sh"
mkdir -p "$output_dir" "$log_dir"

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
        "$dmso_bw" \
        "$enz_bw" \
        "$dht_bw"
done < "$job_manifest"
