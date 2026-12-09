## Bach script for featureCounts gene-level counting from BAMs
#   ./run_featurecounts.sh probe     # work out strandedness first (do this once)
#   ./run_featurecounts.sh matrix    # count all BAMs -> one count matrix
## Author: Simranjeet Kaur

#!/bin/bash
set -euo pipefail

# modules
module load subread/2.0.6         
module load samtools/1.19

# ---------------------------------------------------------------- config
INPUT_DIR="${INPUT_DIR:-/home/projects/c********/star_alignment}"
OUTPUT_DIR="${OUTPUT_DIR:-/home/projects/c********/featurecounts_p13_HI}"
GTF_FILE="${GTF_FILE:-/home/projects/c********/Reference/GRCh38/GRCh38_107/GRCh38.107.reordered.gtf}"

STRAND="${STRAND:-2}"            # 0 unstranded | 1 forward | 2 reverse  (2 == htseq-count -s reverse)
PAIRED="${PAIRED:-true}"         # false for single-end
THREADS="${THREADS:-8}"

# BAM path for a given sample name 
bam_for() { echo "${INPUT_DIR}/$1/Aligned.sortedByCoord.out.bam"; }

SAMPLES=(
  "S1-9-CTRL" "S5-10-CTRL" "S9-11-CTRL" "S13-12-CTRL"
  "S3-9-MIX" "S7-10-MIX" "S11-11-MIX" "S15-12-MIX"
  "HI-1A-19_1.CTRL"  "HI-1A-19_2.IL+IFN"  "HI-1A-19_3.IFNa"
  "HI-05C-19_1.CTRL" "HI-05C-19_2.IL+IFN" "HI-05C-19_3.IFNa"
  "HI-06C-19_1.CTRL" "HI-06C-19_2.IL+IFN" "HI-06C-19_3.IFNa"
  "HI-06D-18_1.CTRL" "HI-06D-18_2.IL+IFN" "HI-06D-18_3.IFNa"
  "HI-07B-19_1.CTRL" "HI-07B-19_2.IL+IFN" "HI-07B-19_3.IFNa"
)

mkdir -p "$OUTPUT_DIR"

# featureCounts paired-end flags
PE_FLAGS=()
if [ "$PAIRED" = true ]; then PE_FLAGS=(-p --countReadPairs); fi

# ================================================================ probe
# Counts a 2% read subsample under each -s setting and reports the
# assignment rate. The true setting wins by a wide margin:
#   ~ equal across all three          -> unstranded, use 0
#   s=1 high, s=2 near zero           -> forward  (htseq: -s yes)
#   s=2 high, s=1 near zero           -> reverse  (htseq: -s reverse)
probe_strandedness() {
  local bam; bam=$(bam_for "${SAMPLES[0]}")
  local tmp="${OUTPUT_DIR}/.probe"; mkdir -p "$tmp"
  echo "Probing strandedness on: $bam"
  samtools view -s 0.02 -b -@ 4 "$bam" > "${tmp}/sub.bam"

  printf '%-8s %-12s %-12s %s\n' "-s" "Assigned" "Total" "Assigned%"
  for s in 0 1 2; do
    featureCounts -T "$THREADS" ${PE_FLAGS[@]+"${PE_FLAGS[@]}"} \
      -t exon -g gene_id -s "$s" \
      -a "$GTF_FILE" -o "${tmp}/s${s}.txt" "${tmp}/sub.bam" 2> "${tmp}/s${s}.log"
    local a t
    a=$(awk '$1=="Assigned"{print $2}' "${tmp}/s${s}.txt.summary")
    t=$(awk 'NR>1{sum+=$2} END{print sum}' "${tmp}/s${s}.txt.summary")
    printf '%-8s %-12s %-12s %.1f%%\n' "$s" "$a" "$t" "$(echo "100*$a/$t" | bc -l)"
  done
  echo
  echo "Set STRAND= to the winner, then rerun with: matrix"
}

# ================================================================ matrix
# One featureCounts call over every BAM -> one count matrix.
run_matrix() {
  local bams=() missing=0
  for s in "${SAMPLES[@]}"; do
    local b; b=$(bam_for "$s")
    if [ ! -f "$b" ]; then echo "MISSING BAM: $s -> $b" >&2; missing=1; fi
    bams+=("$b")
  done
  [ "$missing" -eq 0 ] || { echo "Aborting: fix the paths above." >&2; exit 1; }

  featureCounts \
    -T "$THREADS" \
    ${PE_FLAGS[@]+"${PE_FLAGS[@]}"} \
    -t exon -g gene_id \
    -s "$STRAND" \
    -a "$GTF_FILE" \
    -o "${OUTPUT_DIR}/featurecounts_raw.txt" \
    "${bams[@]}"

  # Clean matrix: gene_id + one column per sample, sample names as headers
  { printf 'gene_id'
    for s in "${SAMPLES[@]}"; do printf '\t%s' "$s"; done
    printf '\n'
    tail -n +3 "${OUTPUT_DIR}/featurecounts_raw.txt" | cut -f1,7-
  } > "${OUTPUT_DIR}/counts_matrix.tsv"

  # Gene lengths, for TPM later if you want it
  tail -n +3 "${OUTPUT_DIR}/featurecounts_raw.txt" | cut -f1,6 \
    | sed '1i gene_id\tlength' > "${OUTPUT_DIR}/gene_lengths.tsv"

  echo "Wrote ${OUTPUT_DIR}/counts_matrix.tsv"
  column -t "${OUTPUT_DIR}/featurecounts_raw.txt.summary" | head -20
}

# ================================================================ dispatch
case "${1:-matrix}" in
  probe)  probe_strandedness ;;
  matrix) run_matrix ;;
  *) echo "usage: $0 {probe|matrix}" >&2; exit 1 ;;
esac
