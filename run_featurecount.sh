#!/bin/bash
## Stage 2: featureCounts gene-level counting from BAMs
## Strandedness and layout come from bam_qc.sh - run that first.
## Author: Simranjeet Kaur

#   ./run_featurecount.sh
#
# Override the QC call only if you know better:
#   STRAND=0 FORCE=1 ./run_featurecount.sh
set -euo pipefail


# ---------------------------------------------------------------- config
PROJECT_DIR="${PROJECT_DIR:-/hpcfs/groups/phoenix-hpc-mstir/dawson.r/EGAD_RNA}"
INPUT_DIR="${INPUT_DIR:-${PROJECT_DIR}/bams}"
OUTPUT_DIR="${OUTPUT_DIR:-${PROJECT_DIR}/counts}"
GTF_FILE="${GTF_FILE:-${PROJECT_DIR}/reference/GRCh38.107.reordered.gtf}"

QC_DIR="${QC_DIR:-${OUTPUT_DIR}/qc}"
OUTPUT_COUNTS="${OUTPUT_COUNTS:-${OUTPUT_DIR}/gene_counts.txt}"
COUNTS_MATRIX="${COUNTS_MATRIX:-${OUTPUT_DIR}/counts_matrix.tsv}"
THREADS="${THREADS:-${SLURM_CPUS_PER_TASK:-8}}"

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# shellcheck source=lib_samples.sh
source "${SCRIPT_DIR}/lib_samples.sh"

mkdir -p "$OUTPUT_DIR"

# ---------------------------------------------------------------- idempotence
if [ -s "${OUTPUT_COUNTS}" ] && [ "${FORCE:-0}" != "1" ]; then
  echo "Counts file already exists at ${OUTPUT_COUNTS}, skipping." >&2
  exit 0
fi

# ---------------------------------------------------------------- modules
module load subread/2.0.6
module load multiqc/1.21

# ---------------------------------------------------------------- QC gate
CONF="${QC_DIR}/strandedness.conf"
if [ -f "$CONF" ]; then
  # shellcheck disable=SC1090
  source "$CONF"
  echo "Loaded QC call from ${CONF}: STRAND=${STRAND:-unset} PAIRED=${PAIRED:-unset}"
elif [ "${FORCE:-0}" != "1" ]; then
  echo "ERROR: ${CONF} not found. Run ./bam_qc.sh first," >&2
  echo "       or set STRAND/PAIRED yourself and rerun with FORCE=1." >&2
  exit 1
fi

if [ "${QC_CONFIDENT:-false}" != "true" ] && [ "${FORCE:-0}" != "1" ]; then
  echo "ERROR: QC did not produce a confident strand call." >&2
  echo "       See ${QC_DIR}/qc_report.md, then rerun with FORCE=1 once resolved." >&2
  exit 1
fi

: "${STRAND:?no STRAND available - set it explicitly with FORCE=1}"
: "${PAIRED:?no PAIRED available - set it explicitly with FORCE=1}"
[ "$PAIRED" != "MIXED" ] || { echo "ERROR: mixed PE/SE cohort - split the run." >&2; exit 1; }

PE_FLAGS=()
[ "$PAIRED" = "true" ] && PE_FLAGS=(-p --countReadPairs)

# ---------------------------------------------------------------- discover
discover_bams
echo "Counting with: -s ${STRAND}  paired=${PAIRED}  threads=${THREADS}"

# Stage 1 and stage 2 must see the same cohort; the glob could have moved on.
if [ -s "${QC_DIR}/qc_strandedness.tsv" ]; then
  qc_n=$(($(wc -l < "${QC_DIR}/qc_strandedness.tsv") - 1))
  if [ "$qc_n" -ne "${#SAMPLES[@]}" ]; then
    echo "WARNING: QC saw ${qc_n} samples, counting ${#SAMPLES[@]}." >&2
    echo "         Rerun bam_qc.sh with FORCE=1 if BAMs were added or removed." >&2
  fi
fi

# ---------------------------------------------------------------- count
featureCounts \
  -T "$THREADS" \
  ${PE_FLAGS[@]+"${PE_FLAGS[@]}"} \
  -t exon -g gene_id \
  -s "$STRAND" \
  -a "$GTF_FILE" \
  -o "$OUTPUT_COUNTS" \
  "${BAMS[@]}"

# ---------------------------------------------------------------- tidy outputs
# featureCounts headers its count columns with full BAM paths; swap in sample names.
{ printf 'gene_id'
  printf '\t%s' "${SAMPLES[@]}"
  printf '\n'
  tail -n +3 "$OUTPUT_COUNTS" | cut -f1,7-
} > "$COUNTS_MATRIX"

tail -n +3 "$OUTPUT_COUNTS" | cut -f1,6 \
  | sed '1i gene_id\tlength' > "${OUTPUT_DIR}/gene_lengths.tsv"

cat > "${OUTPUT_DIR}/counting_parameters.txt" <<EOF
date          $(date -Is)
featureCounts $(featureCounts -v 2>&1 | grep -o 'v[0-9.]*' | head -1)
gtf           ${GTF_FILE}
strand        -s ${STRAND}   (from ${CONF})
paired        ${PAIRED}
feature/group exon / gene_id
bam_glob      ${BAM_GLOB}
naming        ${SAMPLE_SCHEME:-NA}
samples       ${#SAMPLES[@]}
forced        ${FORCE:-0}
EOF

# ---------------------------------------------------------------- final MultiQC
multiqc --force --quiet \
  --outdir "${OUTPUT_DIR}/multiqc_final" \
  --title "RNA-seq: BAM QC + featureCounts" \
  "${QC_DIR}/samtools" "${QC_DIR}/rseqc" "${OUTPUT_DIR}"

echo
echo "Counts:  ${COUNTS_MATRIX}"
echo "Params:  ${OUTPUT_DIR}/counting_parameters.txt"
echo "MultiQC: ${OUTPUT_DIR}/multiqc_final/multiqc_report.html"
column -t "${OUTPUT_COUNTS}.summary" | head -20
