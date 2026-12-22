#!/bin/bash

set -euo pipefail

project_root=$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)
bam_dir="${project_root}/BAM"
output_root="${project_root}/BAM_liquidator"

bed_files=(
    "Rstrict_withAR_6h_w1kb.bed"
    "Rstrict_noAR_6h_w1kb.bed"
    "Rstrict_withAR_24h_w1kb.bed"
    "Rstrict_noAR_24h_w1kb.bed"
    "Astrict_withAR_6h_w1kb.bed"
    "Astrict_noAR_6h_w1kb.bed"
    "Astrict_withAR_24h_w1kb.bed"
    "Astrict_noAR_24h_w1kb.bed"
)

bam_files=(
    "VC_p300_DMSO_1_sorted_marked_bl_mapped.q30.bam"
    "VC_p300_DMSO_2_sorted_marked_bl_mapped.q30.bam"
    "VC_p300_DMSO_3_sorted_marked_bl_mapped.q30.bam"
    "VC_p300_Enz_1_sorted_marked_bl_mapped.q30.bam"
    "VC_p300_Enz_2_sorted_marked_bl_mapped.q30.bam"
    "VC_p300_Enz_3_sorted_marked_bl_mapped.q30.bam"
    "VC_p300_DHT_1_sorted_marked_bl_mapped.q30.bam"
    "VC_p300_DHT_2_sorted_marked_bl_mapped.q30.bam"
    "VC_p300_DHT_3_sorted_marked_bl_mapped.q30.bam"
)

mkdir -p "$output_root"

for bed_file in "${bed_files[@]}"; do
    bed_name=${bed_file%.bed}
    bed_path="${bam_dir}/${bed_file}"

    if [[ ! -f "$bed_path" ]]; then
        echo "Missing BED: $bed_path" >&2
        exit 1
    fi

    for bam_file in "${bam_files[@]}"; do
        bam_path="${bam_dir}/${bam_file}"
        bai_path="${bam_path}.bai"
        sample_name=${bam_file%.bam}
        out_dir="${output_root}/${bed_name}/${sample_name}"

        if [[ ! -f "$bam_path" ]]; then
            echo "Missing BAM: $bam_path" >&2
            exit 1
        fi

        if [[ ! -f "$bai_path" ]]; then
            echo "Missing BAM index: $bai_path" >&2
            exit 1
        fi

        mkdir -p "$out_dir"

        echo "Running ${sample_name} on ${bed_name}"
        docker run --rm --user "$(id -u):$(id -g)" \
            --platform linux/amd64 \
            -v "${bam_dir}:/input:ro" \
            -v "${out_dir}:/output" \
            bioliquidator/bamliquidator \
            "/input/${bam_file}" \
            -r "/input/${bed_file}" \
            -o /output \
            -f
    done
done
