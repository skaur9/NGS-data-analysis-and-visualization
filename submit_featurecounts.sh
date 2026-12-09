## Bach script for running featurecount in two modes
## Author: Simranjeet Kaur

#!/bin/bash
#SBATCH --job-name=featurecounts
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=04:00:00
#SBATCH --output=logs/fc_%x_%j.out
#SBATCH --error=logs/fc_%x_%j.err
#
# Submit:
#   mkdir -p logs
#   sbatch --job-name=fc_probe  --time=00:30:00 --mem=8G submit_featurecounts.sh probe
#   sbatch --job-name=fc_matrix                          submit_featurecounts.sh matrix
#
# The #SBATCH block above is sized for `matrix`; the probe run overrides
# time/mem on the command line (CLI flags beat in-file directives).
set -euo pipefail

MODE="${1:-matrix}"

# Give featureCounts exactly the cores Slurm allocated
export THREADS="${SLURM_CPUS_PER_TASK:-8}"

# Optional: override any config without editing run_featurecounts.sh
# export STRAND=2
# export INPUT_DIR=/path/to/star_alignment
# export OUTPUT_DIR=/path/to/featurecounts_out

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

echo "=== $MODE | job ${SLURM_JOB_ID:-NA} | $(hostname) | threads $THREADS"
date
"${SCRIPT_DIR}/run_featurecounts.sh" "$MODE"
date
echo "=== done"
