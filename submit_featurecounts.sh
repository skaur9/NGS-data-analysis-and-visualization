#!/bin/bash
## Slurm submission wrapper for the two-stage BAM -> counts pipeline
## Stage 1 (qc) infers strandedness; stage 2 (counts) runs featureCounts.
## Author: Simranjeet Kaur

#SBATCH --job-name=featurecounts
#SBATCH --cpus-per-task=16
#SBATCH --mem=32G
#SBATCH --time=24:00:00
#SBATCH --output=logs/%x_%j.out
#SBATCH --error=logs/%x_%j.err
#
#   mkdir -p logs
#   sbatch --job-name=fc_qc     submit_featurecounts.sh qc
#   # read qc/qc_report.md, then
#   sbatch --job-name=fc_counts submit_featurecounts.sh counts
#
# Chained (stage 2 self-aborts if the strand call was not confident):
#   JID=$(sbatch --parsable --job-name=fc_qc submit_featurecounts.sh qc)
#   sbatch --dependency=afterok:$JID --job-name=fc_counts submit_featurecounts.sh counts
#
# CLI flags beat the #SBATCH block above, so a light QC run can be trimmed:
#   sbatch --job-name=fc_qc --time=06:00:00 --mem=16G submit_featurecounts.sh qc
#
# Runs outside Slurm too: ./submit_featurecounts.sh qc
set -euo pipefail

cd "${SLURM_SUBMIT_DIR:-$PWD}"

STAGE="${1:-${MODE:-qc}}"

# Give the tools exactly the cores Slurm allocated
export THREADS="${SLURM_CPUS_PER_TASK:-8}"

# Optional: override config without editing the stage scripts
# export PROJECT_DIR=/hpcfs/groups/phoenix-hpc-mstir/dawson.r/EGAD_RNA
# export GTF_FILE=$PROJECT_DIR/reference/GRCh38.107.reordered.gtf
# export BAM_GLOB="$PROJECT_DIR/bams/*/*.bam"   # see lib_samples.sh

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

echo "=== ${STAGE} | job ${SLURM_JOB_ID:-NA} | $(hostname) | threads ${THREADS}"
date
case "$STAGE" in
  qc)     "${SCRIPT_DIR}/bam_qc.sh" ;;
  counts) "${SCRIPT_DIR}/run_featurecount.sh" ;;
  *) echo "usage: sbatch submit_featurecounts.sh {qc|counts}" >&2; exit 1 ;;
esac
date
echo "=== done"
