## Shared BAM discovery for bam_qc.sh and run_featurecount.sh
## Populates two parallel arrays: BAMS[] and SAMPLES[].
## Author: Simranjeet Kaur

# Where to look. Override by exporting BAM_GLOB.
#   nested  : <bam_dir>/<sample>/<file>.bam   -> sample = folder name
#   flat    : <bam_dir>/<sample>.bam          -> sample = file name
: "${BAM_GLOB:=${INPUT_DIR}/*/*.bam}"

# BAMs whose path matches this are ignored. STAR writes a transcriptome BAM
# beside the genome one; counting both would double every sample.
: "${BAM_EXCLUDE_RE:=toTranscriptome|\.transcriptome\.|/unmapped}"

discover_bams() {
  local found=()
  shopt -s nullglob
  # shellcheck disable=SC2206  # word splitting is how the glob expands
  found=( $BAM_GLOB )
  shopt -u nullglob

  if [ ${#found[@]} -eq 0 ]; then
    echo "ERROR: no BAM files matched: ${BAM_GLOB}" >&2
    return 1
  fi

  BAMS=()
  local b
  for b in "${found[@]}"; do
    [[ "$b" =~ $BAM_EXCLUDE_RE ]] && continue
    [ -s "$b" ] || { echo "WARNING: empty or unreadable, skipping: $b" >&2; continue; }
    BAMS+=("$b")
  done

  if [ ${#BAMS[@]} -eq 0 ]; then
    echo "ERROR: every match was excluded by BAM_EXCLUDE_RE=${BAM_EXCLUDE_RE}" >&2
    return 1
  fi

  # Name samples by folder when each BAM sits in its own folder, else by
  # filename. Honours SAMPLE_FROM=folder|file if you want to force it.
  local uniq_dirs
  uniq_dirs=$(printf '%s\n' "${BAMS[@]}" | xargs -n1 dirname | sort -u | wc -l)
  local scheme="${SAMPLE_FROM:-}"
  if [ -z "$scheme" ]; then
    if [ "$uniq_dirs" -eq "${#BAMS[@]}" ]; then scheme=folder; else scheme=file; fi
  fi

  SAMPLES=()
  for b in "${BAMS[@]}"; do
    if [ "$scheme" = folder ]; then
      SAMPLES+=("$(basename "$(dirname "$b")")")
    else
      SAMPLES+=("$(basename "$b" .bam)")
    fi
  done

  # Duplicate sample names would silently collide in the count matrix.
  local dupes
  dupes=$(printf '%s\n' "${SAMPLES[@]}" | sort | uniq -d)
  if [ -n "$dupes" ]; then
    echo "ERROR: duplicate sample names under scheme '${scheme}':" >&2
    echo "$dupes" | sed 's/^/  /' >&2
    echo "Set SAMPLE_FROM=folder or SAMPLE_FROM=file, or narrow BAM_GLOB." >&2
    return 1
  fi

  echo "Discovered ${#BAMS[@]} BAM(s) via ${BAM_GLOB} (names from ${scheme})"
  export SAMPLE_SCHEME="$scheme"
  return 0
}

# Index of a sample in SAMPLES[], so callers can map name -> BAM path
bam_of() {
  local want="$1" i
  for i in "${!SAMPLES[@]}"; do
    [ "${SAMPLES[$i]}" = "$want" ] && { echo "${BAMS[$i]}"; return 0; }
  done
  return 1
}
