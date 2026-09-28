#!/bin/bash

set -euo pipefail

if [[ $# -lt 4 ]]; then
  echo "Usage: $0 <bigwig> <region chr:start-end> <ucsc_refFlat_export.csv> <output_prefix>" >&2
  exit 1
fi

BIGWIG="$1"
REGION="$2"
REFFLAT_CSV="$3"
OUTPUT_PREFIX="$4"

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PLOT_SCRIPT="${SCRIPT_DIR}/plot_single_locus_pygenometracks.sh"

if [[ ! -f "${PLOT_SCRIPT}" ]]; then
  echo "Could not find plotting script: ${PLOT_SCRIPT}" >&2
  exit 1
fi

CHR="${REGION%%:*}"
START_END="${REGION#*:}"
START="${START_END%-*}"
END="${START_END#*-}"

BED12_ALL="${OUTPUT_PREFIX}.gene_symbols.bed"
BED12_REGION="${OUTPUT_PREFIX}.genes_in_region.bed"
GENE_LIST="${OUTPUT_PREFIX}.gene_names.txt"

python3 - <<PY
import csv

refflat_csv = r"${REFFLAT_CSV}"
bed12_all = r"${BED12_ALL}"

with open(refflat_csv, newline="") as infile, open(bed12_all, "w") as out:
    reader = csv.reader(infile)
    header = next(reader, None)
    for row in reader:
        if not row:
            continue
        gene_name = row[0]
        chrom = row[2]
        strand = row[3]
        tx_start = int(row[4])
        tx_end = int(row[5])
        cds_start = int(row[6])
        cds_end = int(row[7])
        exon_count = int(row[8])
        exon_starts = [int(x) for x in row[9].rstrip(",").split(",") if x]
        exon_ends = [int(x) for x in row[10].rstrip(",").split(",") if x]

        if len(exon_starts) != exon_count or len(exon_ends) != exon_count:
            continue

        block_sizes = ",".join(str(end - start) for start, end in zip(exon_starts, exon_ends)) + ","
        block_starts = ",".join(str(start - tx_start) for start in exon_starts) + ","

        fields = [
            chrom,
            str(tx_start),
            str(tx_end),
            gene_name,
            "0",
            strand,
            str(cds_start),
            str(cds_end),
            "0",
            str(exon_count),
            block_sizes,
            block_starts,
        ]
        out.write("\\t".join(fields) + "\\n")
PY

awk -v chr="${CHR}" -v start="${START}" -v end="${END}" \
  '$1==chr && $2<end && $3>start' "${BED12_ALL}" > "${BED12_REGION}"

if [[ ! -s "${BED12_REGION}" ]]; then
  echo "No genes overlap ${REGION}" >&2
  exit 1
fi

cut -f4 "${BED12_REGION}" | sort -u > "${GENE_LIST}"

echo "Genes in ${REGION}:"
cat "${GENE_LIST}"

bash "${PLOT_SCRIPT}" \
  "${BIGWIG}" \
  "${REGION}" \
  "${BED12_REGION}" \
  "${OUTPUT_PREFIX}"

echo "Wrote ${BED12_REGION}"
echo "Wrote ${GENE_LIST}"
