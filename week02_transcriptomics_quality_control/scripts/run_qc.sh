```bash
#!/usr/bin/env bash
set -euo pipefail

DATA_DIR="${1:-.}"
OUT_DIR="${2:-.}"
THREADS="${3:-4}"

mkdir -p "${OUT_DIR}/fastqc_reports" "${OUT_DIR}/multiqc_report"
fastqc -t "$THREADS" --outdir "${OUT_DIR}/fastqc_reports" "${DATA_DIR}"/*.fastq.gz
multiqc "${OUT_DIR}/fastqc_reports" -o "${OUT_DIR}/multiqc_report"