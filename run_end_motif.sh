#!/usr/bin/env bash
set -euo pipefail

# Edit these variables before running.
PIPELINE_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
FASTA="/path/to/reference.fa"
OUTDIR="/path/to/motif_out"

# Choose one input mode:
BAM_LIST="/path/to/bam_list.tsv"
# BAM_ROOT="/path/to/bam_root"

K=4
MIN_MAPQ=15
MAX_NM=3
WORKERS="auto"
REFERENCE_BACKEND="auto"
EXTRA_ARGS="--skip-existing"

# Optional single-end TSS coverage. Leave empty to disable.
TSS_BED=""
TSS_WINDOW=1000
TSS_MID_START=-150
TSS_MID_END=50

cmd=(
  python "${PIPELINE_DIR}/end_motif_batch.py"
  --fasta "${FASTA}"
  --outdir "${OUTDIR}"
  --k "${K}"
  --min-mapq "${MIN_MAPQ}"
  --max-nm "${MAX_NM}"
  --workers "${WORKERS}"
  --reference-backend "${REFERENCE_BACKEND}"
  --merge-out "${OUTDIR}/motif.merge.tsv"
)

if [[ -n "${BAM_LIST}" && "${BAM_LIST}" != "/path/to/bam_list.tsv" ]]; then
  cmd+=(--bam-list "${BAM_LIST}")
elif [[ -n "${BAM_ROOT:-}" && "${BAM_ROOT}" != "/path/to/bam_root" ]]; then
  cmd+=(--bam-root "${BAM_ROOT}")
else
  echo "[ERROR] Set BAM_LIST or BAM_ROOT in run_end_motif.sh" >&2
  exit 1
fi

if [[ -n "${TSS_BED}" ]]; then
  cmd+=(
    --tss-bed "${TSS_BED}"
    --tss-window "${TSS_WINDOW}"
    --tss-mid-start "${TSS_MID_START}"
    --tss-mid-end "${TSS_MID_END}"
  )
fi

if [[ -n "${EXTRA_ARGS}" ]]; then
  # shellcheck disable=SC2206
  extra_array=(${EXTRA_ARGS})
  cmd+=("${extra_array[@]}")
fi

printf '[INFO] Running command:\n%s\n' "${cmd[*]}"
"${cmd[@]}"
