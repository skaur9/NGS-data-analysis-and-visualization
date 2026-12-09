#!/bin/bash
## Stage 1: BAM QC -> strandedness call -> MultiQC + flag report
## Discovers BAMs by glob; writes qc/strandedness.conf for stage 2.
## Author: Simranjeet Kaur

#   ./bam_qc.sh
#
# Produces, under ${QC_DIR}:
#   strandedness.conf      machine-readable call, consumed by run_featurecount.sh
#   qc_report.md           strand call + flags + per-sample table
#   qc_strandedness.tsv    same, tabular
#   multiqc/multiqc_report.html
#
# Exits non-zero if the strand call is not confident - do not count until resolved.
set -euo pipefail


# ---------------------------------------------------------------- config
PROJECT_DIR="${PROJECT_DIR:-/*************}"
INPUT_DIR="${INPUT_DIR:-${PROJECT_DIR}/bams}"
OUTPUT_DIR="${OUTPUT_DIR:-${PROJECT_DIR}/counts}"
GTF_FILE="${GTF_FILE:-${PROJECT_DIR}/reference/GRCh38.107.reordered.gtf}"

QC_DIR="${QC_DIR:-${OUTPUT_DIR}/qc}"
LOG_DIR="${LOG_DIR:-${PROJECT_DIR}/logs}"
THREADS="${THREADS:-${SLURM_CPUS_PER_TASK:-8}}"
SAMPLE_N="${SAMPLE_N:-400000}"   # reads sampled per BAM for infer_experiment

# BAM discovery - see lib_samples.sh for BAM_GLOB / SAMPLE_FROM / BAM_EXCLUDE_RE
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# shellcheck source=lib_samples.sh
source "${SCRIPT_DIR}/lib_samples.sh"

mkdir -p "${QC_DIR}"/{rseqc,samtools,multiqc,logs} "${LOG_DIR}"

# ---------------------------------------------------------------- idempotence
if [ -s "${QC_DIR}/strandedness.conf" ] && [ "${FORCE:-0}" != "1" ]; then
  echo "QC already done: ${QC_DIR}/strandedness.conf exists. FORCE=1 to redo." >&2
  exit 0
fi

# ---------------------------------------------------------------- modules
module load samtools/1.19
module load rseqc/5.0.3
module load multiqc/1.21

# ---------------------------------------------------------------- discover
discover_bams
printf '  %s\n' "${SAMPLES[@]}" | head -5
[ "${#SAMPLES[@]}" -le 5 ] || echo "  ... and $(( ${#SAMPLES[@]} - 5 )) more"

echo "### Indexing"
for b in "${BAMS[@]}"; do
  [ -f "${b}.bai" ] || [ -f "${b%.bam}.bai" ] || {
    echo "  indexing $(basename "$b")"; samtools index -@ "$THREADS" "$b"; }
done

# ---------------------------------------------------------------- BED12 for RSeQC
BED12="${QC_DIR}/$(basename "${GTF_FILE%.gtf}").bed12"
if [ ! -s "$BED12" ]; then
  echo "### Building BED12 from GTF"
  python3 -I "${SCRIPT_DIR}/gtf2bed12.py" "$GTF_FILE" "$BED12"
fi

# ---------------------------------------------------------------- contig sanity
# The commonest cause of a garbage strand call is 'chr1' vs '1'.
echo "### Contig naming check"
samtools idxstats "${BAMS[0]}" | cut -f1 | grep -v '^\*$' | sort -u > "${QC_DIR}/.bam_contigs"
cut -f1 "$BED12" | sort -u > "${QC_DIR}/.gtf_contigs"
shared=$(comm -12 "${QC_DIR}/.bam_contigs" "${QC_DIR}/.gtf_contigs" | wc -l)
if [ "$shared" -lt 10 ]; then
  { echo "WARNING: only ${shared} contig names shared between BAM and GTF."
    echo "  BAM: $(head -3 "${QC_DIR}/.bam_contigs" | tr '\n' ' ')"
    echo "  GTF: $(head -3 "${QC_DIR}/.gtf_contigs" | tr '\n' ' ')"
    echo "  Counts will be near-empty until this is fixed."
  } | tee "${QC_DIR}/contig_warning.txt"
else
  echo "  OK - ${shared} contigs shared"
fi

# ---------------------------------------------------------------- per-sample QC
echo "### Per-sample QC"
for i in "${!SAMPLES[@]}"; do
  s="${SAMPLES[$i]}" ; b="${BAMS[$i]}"
  echo "  ${s}"
  samtools flagstat -@ "$THREADS" "$b" > "${QC_DIR}/samtools/${s}.flagstat"
  samtools idxstats "$b"              > "${QC_DIR}/samtools/${s}.idxstats"
  samtools stats -@ "$THREADS" "$b"   > "${QC_DIR}/samtools/${s}.stats"

  infer_experiment.py -i "$b" -r "$BED12" -s "$SAMPLE_N" \
    > "${QC_DIR}/rseqc/${s}.infer_experiment.txt" \
    2> "${QC_DIR}/logs/${s}.infer.log"

  read_distribution.py -i "$b" -r "$BED12" \
    > "${QC_DIR}/rseqc/${s}.read_distribution.txt" \
    2> "${QC_DIR}/logs/${s}.readdist.log" || \
    echo "    (read_distribution failed for ${s} - non-fatal)" >&2
done

# ---------------------------------------------------------------- call + report
echo "### Strandedness call"
set +e
python3 -I "${SCRIPT_DIR}/parse_strandedness.py" "$QC_DIR"
CALL_RC=$?
set -e

# ---------------------------------------------------------------- MultiQC
echo "### MultiQC"
multiqc --force --quiet \
  --outdir "${QC_DIR}/multiqc" \
  --title "BAM QC - pre-featureCounts" \
  "${QC_DIR}/samtools" "${QC_DIR}/rseqc"

echo
echo "Report:  ${QC_DIR}/qc_report.md"
echo "MultiQC: ${QC_DIR}/multiqc/multiqc_report.html"
echo
if [ "$CALL_RC" -ne 0 ]; then
  echo "STRAND CALL NOT CONFIDENT - review the flags above before counting." >&2
  exit 1
fi
echo "Strand call confident. Next: ./run_featurecount.sh"
