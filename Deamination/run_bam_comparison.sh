#!/bin/bash
# Run bam_deamination_comparison.py for each sample in a DAF-QC-SMK results
# directory. Writes results/<sample>/qc/reads/<sample>.bam_deamination_comparison.tbl.gz
#
# Usage: ./run_bam_comparison.sh <results_dir> <sample> [<sample> ...]
set -euo pipefail

if [[ $# -lt 2 ]]; then
  echo "Usage: $0 <results_dir> <sample> [<sample> ...]" >&2
  exit 1
fi

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
RESULTS_DIR="$1"
shift

for sample in "$@"; do
  reads_dir="${RESULTS_DIR}/${sample}/qc/reads"
  bam="${RESULTS_DIR}/${sample}/align/${sample}.mapped.reads.bam"

  # DAF-QC-SMK writes the per-read metrics table either plain or gzipped.
  metrics="${reads_dir}/${sample}.detailed_seq_metrics.reads.tbl"
  [[ -f "${metrics}" ]] || metrics="${metrics}.gz"

  if [[ ! -f "${bam}" || ! -f "${metrics}" ]]; then
    echo "Missing BAM or metrics table for ${sample}" >&2
    exit 1
  fi

  echo "Processing ${sample}..."
  python "${SCRIPT_DIR}/bam_deamination_comparison.py" \
    --bam "${bam}" \
    --metrics-table "${metrics}" \
    --output "${reads_dir}/${sample}.bam_deamination_comparison.tbl.gz"
done
