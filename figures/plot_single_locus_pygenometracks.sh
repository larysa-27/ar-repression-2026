#!/bin/bash

set -euo pipefail

if [[ $# -lt 4 ]]; then
  echo "Usage: $0 <bigwig> <region chr:start-end> <hg19_gene_annotation_bed12_or_gtf> <output_prefix>" >&2
  exit 1
fi

BIGWIG="$1"
REGION="$2"
GENE_ANNOTATION="$3"
OUTPUT_PREFIX="$4"

CONFIG_FILE="${OUTPUT_PREFIX}.tracks.ini"
PNG_OUT="${OUTPUT_PREFIX}.png"
PDF_OUT="${OUTPUT_PREFIX}.pdf"

cat > "${CONFIG_FILE}" <<EOF
[signal]
file = ${BIGWIG}
title =
height = 3
color = #355C7D
file_type = bigwig
nans_to_zeros = true
summary_method = mean

[genes]
file = ${GENE_ANNOTATION}
title =
height = 2
fontsize = 10
gene_rows = 6
labels = true
style = UCSC
file_type = bed

[spacer]
height = 0.15
EOF

pyGenomeTracks \
  --tracks "${CONFIG_FILE}" \
  --region "${REGION}" \
  --dpi 300 \
  --fontSize 11 \
  --trackLabelFraction 0.08 \
  --width 8 \
  --outFileName "${PNG_OUT}"

pyGenomeTracks \
  --tracks "${CONFIG_FILE}" \
  --region "${REGION}" \
  --dpi 300 \
  --fontSize 11 \
  --trackLabelFraction 0.08 \
  --width 8 \
  --outFileName "${PDF_OUT}"

echo "Wrote ${PNG_OUT}"
echo "Wrote ${PDF_OUT}"
