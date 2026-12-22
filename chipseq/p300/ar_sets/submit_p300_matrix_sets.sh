#!/bin/bash
# Submit computeMatrix jobs for the DA / NDA / DR / NDR region sets.
# Run from ${PROJECT_ROOT}/p300_VCaP_DMSO_Enz_DHT
#
#   bash scripts/helpers/submit_p300_matrix_sets.sh [averaged_bw_dir]
#
# The directory must hold the three averaged p300 bigWigs (DMSO, Enz, DHT),
# i.e. results/tracks after scripts/helpers/average_p300_bw.sh has run.

set -euo pipefail

bw_dir=${1:-results/tracks}
manifest="config/p300_matrix_jobs_sets.tsv"
output_dir="results/matrices"
log_dir="results/logs"

pick () {   # pick <pattern>  -> single matching bigWig
    local hits
    mapfile -t hits < <(find "$bw_dir" -maxdepth 1 -name "*${1}*.bw" | sort)
    if [[ ${#hits[@]} -ne 1 ]]; then
        echo "ERROR: expected 1 bigWig matching '${1}' in ${bw_dir}, found ${#hits[@]}:" >&2
        printf '  %s\n' "${hits[@]:-(none)}" >&2
        exit 1
    fi
    echo "${hits[0]}"
}

dmso_bw=$(pick DMSO); enz_bw=$(pick Enz); dht_bw=$(pick DHT)
echo "DMSO : $dmso_bw"
echo "Enz  : $enz_bw"
echo "DHT  : $dht_bw"

script_dir=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
slurm_script="$script_dir/../slurm/p300_compute_matrix.sh"
mkdir -p "$output_dir" "$log_dir"

while IFS=$'\t' read -r job_name regions output_prefix; do
    [[ $job_name == "job_name" ]] && continue
    sbatch --job-name="$job_name" \
        --output="${log_dir}/%x_%j.out" --error="${log_dir}/%x_%j.err" \
        "$slurm_script" "$output_dir" "$output_prefix" "$regions" \
        "$dmso_bw" "$enz_bw" "$dht_bw"
done < "$manifest"
