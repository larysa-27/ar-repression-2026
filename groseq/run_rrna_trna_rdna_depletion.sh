#!/bin/bash
set -euo pipefail

# Submit one SLURM depletion job per sample directory.
# Expected per-sample input: <sample>/<sample>.trim.fastq.gz
# Expected index prefix: rrna_trna_plus_rDNA.GRCh37

INDEX_PREFIX="${INDEX_PREFIX:-${PROJECT_ROOT}/rRNA_tRNA/rrna_trna_plus_rDNA.GRCh37}"
THREADS="${THREADS:-4}"
PARTITION="${PARTITION:-short}"
MEMORY="${MEMORY:-16G}"
TIME_LIMIT="${TIME_LIMIT:-0-00:30}"

shopt -s nullglob

for dir in */; do
  sample="${dir%/}"
  input_fastq="${sample}/${sample}.trim.fastq.gz"
  job_script="${sample}/rRNA_depletion.sbatch"

  if [[ ! -f "${input_fastq}" ]]; then
    echo "Skipping ${sample}: missing ${input_fastq}" >&2
    continue
  fi

  cat > "${job_script}" <<EOF
#!/bin/bash
#SBATCH -p ${PARTITION}
#SBATCH -c ${THREADS}
#SBATCH -N 1
#SBATCH -t ${TIME_LIMIT}
#SBATCH --mem=${MEMORY}
#SBATCH -o ${sample}/output_%j.out
#SBATCH -e ${sample}/error_%j.err

set -euo pipefail
module load bowtie2/2.5.4

bowtie2 \
  -x "${INDEX_PREFIX}" \
  -U "${input_fastq}" \
  --very-sensitive \
  -p ${THREADS} \
  --un "${sample}/${sample}.noRRNA.fastq.gz" \
  -S /dev/null
EOF

  sbatch "${job_script}"
done
