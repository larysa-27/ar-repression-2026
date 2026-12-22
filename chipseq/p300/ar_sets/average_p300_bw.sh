#!/bin/bash
# Re-average the triplicate p300 bigWigs into one track per treatment.
# Run from ${PROJECT_ROOT}/p300_VCaP_DMSO_Enz_DHT
#
#   bash scripts/helpers/average_p300_bw.sh [replicate_bw_dir] [chrom_sizes]
#
# replicate_bw_dir  directory holding the 9 replicate bigWigs   (default: BW)
# chrom_sizes       hg19 chrom.sizes file or URL                (default: UCSC URL)
#
# Writes config/p300_average_samples_auto.tsv, then submits
# scripts/slurm/p300_average_bw.sh, which produces
#   results/tracks/p300_VCaP_{DMSO,Enz,DHT}.wig.bw

set -euo pipefail

bw_dir=${1:-BW}
chrom_sizes=${2:-http://hgdownload.soe.ucsc.edu/goldenPath/hg19/bigZips/hg19.chrom.sizes}
manifest="config/p300_average_samples_auto.tsv"
out_dir="results/tracks"

rep () {   # rep <treatment> <replicate number>  -> single matching bigWig
    local hits
    mapfile -t hits < <(find "$bw_dir" -maxdepth 1 -name "*${1}_${2}*.bw" | sort)
    if [[ ${#hits[@]} -ne 1 ]]; then
        echo "ERROR: expected 1 bigWig for ${1} replicate ${2} in ${bw_dir}, found ${#hits[@]}:" >&2
        printf '  %s\n' "${hits[@]:-(none)}" >&2
        exit 1
    fi
    echo "${hits[0]}"
}

mkdir -p config "$out_dir"
printf 'sample_name\toutput_prefix\treplicate_bw_1\treplicate_bw_2\treplicate_bw_3\n' > "$manifest"
for t in DMSO Enz DHT; do
    printf '%s\tp300_VCaP_%s\t%s\t%s\t%s\n' \
        "$t" "$t" "$(rep "$t" 1)" "$(rep "$t" 2)" "$(rep "$t" 3)" >> "$manifest"
done

echo "manifest:"; column -t "$manifest"; echo

sbatch --job-name=p300_average \
    --output="results/logs/%x_%j.out" --error="results/logs/%x_%j.err" \
    scripts/slurm/p300_average_bw.sh "$manifest" "$chrom_sizes" "$out_dir"
