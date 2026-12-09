# NGS-data-analysis-and-visualization

R and shell scripts for analysing total RNA-seq and small RNA-seq datasets with commonly used tools and methods. The scripts are working batch scripts from real projects rather than a packaged pipeline: each one is edited in place (paths, sample list, module versions) and submitted to an HPC scheduler.

---
Paths in the older scripts are masked as `/home/projects/c********/`; the newer
featureCounts scripts default to a `PROJECT_DIR` under `/hpcfs/groups/` and take
every path from environment variables. Replace them, along with the `SAMPLES`
array (older scripts) and the `module load` versions, before running anything.

---

## Pipeline overview

### Total RNA-seq (gene-level counts)

```
FASTQ
  |  batch_trimmomatic.sh          adapter + quality trimming
  v
trimmed FASTQ
  |  star_batch.sh                 STAR alignment       (preferred)
  |  tophat_batch_p13.sh           TopHat2 alignment    (legacy)
  v
BAM
  |  bam_qc.sh                     QC + strandedness call + MultiQC
  v
qc/strandedness.conf
  |  run_featurecount.sh           featureCounts -> counts_matrix.tsv
  v
raw count matrix
  |  edgeR                         filtering, TMM, logCPM, DE
  v
results
```

Optional / alternative branches:

- `batch_sort_bam_parallel_p13.sh` + `batch_htseq_parallel_p13.sh` — the
  htseq-count route. Kept for reproducing earlier analyses. htseq-count needs
  name-sorted BAM, hence the separate sort step. New work should use
  featureCounts: it reads coordinate-sorted BAM directly, is natively
  multithreaded, and emits a merged matrix in one call.

### Small RNA-seq

- `edgeR_norm_Plasma_exosome_small_RNAseq.R` — takes a UMI count table and runs
  the full downstream analysis: library-size and MDS plots before and after
  filtering, TMM normalisation, logCPM export, PCA, BCV, correlation matrix,
  differential expression, smear and volcano plots. Written for the plasma
  exosome small RNA-seq study in Front Immunol (PMID: 34691048).

---

## Scripts

| Script | Stage | Scheduler | Notes |
|---|---|---|---|
| `batch_trimmomatic.sh` | trimming | none (loop) | Paired-end, `_R1_001`/`_R2_001` naming, adapter hard-coded |
| `star_batch.sh` | alignment | PBS | GNU Parallel over samples, two FASTQ source dirs |
| `tophat_batch_p13.sh` | alignment | PBS | Legacy; TopHat2 is unmaintained upstream |
| `batch_sort_bam_parallel_p13.sh` | sorting | PBS | Name-sorts BAM for htseq-count |
| `batch_htseq_parallel_p13.sh` | counting | PBS | htseq-count, GNU Parallel, `-s reverse` |
| `bam_qc.sh` | QC | Slurm | samtools + RSeQC + MultiQC, writes the strand call |
| `lib_samples.sh` | helper | — | Shared BAM discovery; sourced by both stages |
| `gtf2bed12.py` | helper | — | GTF to BED12 for RSeQC, no UCSC/BEDOPS dependency |
| `parse_strandedness.py` | helper | — | Turns RSeQC output into a call + flag report |
| `run_featurecount.sh` | counting | Slurm | featureCounts, single call, consumes the strand call |
| `submit_featurecounts.sh` | submission | Slurm | Wrapper for both stages; takes `qc` or `counts` |
| `edgeR_norm_Plasma_exosome_small_RNAseq.R` | downstream | — | Normalisation, QC plots, DE, figures |

---

## Quick start: BAM to count matrix

Run QC first. It decides strandedness from the data rather than assuming it, and
the counting script refuses to run until it has a confident call.

```bash
export PROJECT_DIR=/hpcfs/groups/phoenix-hpc-mstir/dawson.r/EGAD_RNA
export GTF_FILE=$PROJECT_DIR/reference/GRCh38.107.reordered.gtf
mkdir -p logs

# Stage 1 - QC and strandedness
./bam_qc.sh

# Read the report, then
#   qc/qc_report.md            strand call, flags, per-sample table
#   qc/multiqc/multiqc_report.html

# Stage 2 - counting
./run_featurecount.sh
```

Under Slurm, via the wrapper:

```bash
mkdir -p logs
sbatch --job-name=fc_qc     submit_featurecounts.sh qc
# read qc/qc_report.md, then
sbatch --job-name=fc_counts submit_featurecounts.sh counts
```

The two stages can be chained. Stage 2 reads `QC_CONFIDENT` from
`strandedness.conf` and aborts on its own if the call was not confident, so a
dependency does not risk counting on an unverified default:

```bash
JID=$(sbatch --parsable --job-name=fc_qc submit_featurecounts.sh qc)
sbatch --dependency=afterok:$JID --job-name=fc_counts submit_featurecounts.sh counts
```

Read `qc_report.md` before trusting the matrix either way.

### What stage 1 produces

| File | Contents |
|---|---|
| `qc/strandedness.conf` | `STRAND`, `PAIRED`, `QC_CONFIDENT` — sourced by the counting script |
| `qc/qc_report.md` | Strand call, flags, per-sample table, interpretation notes |
| `qc/qc_strandedness.tsv` | Same, tabular |
| `qc/multiqc/multiqc_report.html` | samtools + RSeQC metrics across all samples |

Flags raised: ambiguous strand call, >30% undetermined reads, <70% mapped, a
sample disagreeing with cohort consensus, mixed paired/single libraries, and
fewer than 10 contig names shared between BAM and GTF.

### What stage 2 produces

| File | Contents |
|---|---|
| `counts_matrix.tsv` | `gene_id` + one raw count column per sample |
| `gene_lengths.tsv` | Gene lengths, for TPM if needed |
| `featurecounts_raw.txt` | Full featureCounts output with coordinates |
| `featurecounts_raw.txt.summary` | Assignment breakdown per sample |
| `counting_parameters.txt` | Strand, GTF, version, date — what was actually run |
| `multiqc_final/` | BAM QC plus featureCounts assignment rates |

---

## Sample discovery

The two featureCounts stages do not carry a hard-coded sample list. They source
`lib_samples.sh`, which expands `BAM_GLOB` and derives sample names, so both
stages always see the same cohort.

```bash
BAM_GLOB="${INPUT_DIR}/*/*.bam"      # default: one folder per sample
BAM_GLOB="${INPUT_DIR}/*.bam"        # flat directory of BAMs
```

Naming is automatic: if every BAM sits in its own folder the folder name becomes
the sample name, otherwise the filename stem does. Force it with
`SAMPLE_FROM=folder` or `SAMPLE_FROM=file`. Duplicate names abort the run rather
than silently collide in the matrix.

`BAM_EXCLUDE_RE` drops paths matching it, defaulting to STAR's transcriptome BAM
(`Aligned.toTranscriptome.out.bam`). Without that exclusion a glob over STAR
output folders counts every sample twice.

Both stages are idempotent: stage 1 exits early if `strandedness.conf` exists,
stage 2 if the counts file exists. `FORCE=1` overrides either. The checks run
before the `module load` block, so a no-op rerun costs nothing.

Sample names and paths must not contain spaces — the glob is word-split.


## Strandedness: two routes

`bam_qc.sh` checks for `infer_experiment.py` on `PATH` and picks a method
accordingly. The decision rule is identical either way, as is every output file;
only the evidence differs, and `strandedness.conf` and `qc_report.md` record
which was used.

**RSeQC present** — `infer_experiment.py` classifies a read subsample against a
BED12 gene model, and `read_distribution.py` adds exonic/intronic/intergenic
breakdowns to MultiQC.

**RSeQC absent** — a featureCounts probe runs instead, needing nothing beyond
Subread and samtools. Per sample it counts a 5% read subsample under `-s 0`,
`-s 1` and `-s 2` and records the assignment rate for each, in
`qc/strand_probe/<sample>.probe.tsv`. Paired versus single is read from the SAM
flags. The `-s 1` and `-s 2` rates substitute for RSeQC's pattern fractions:
one dominant means a stranded library, a roughly even split means unstranded.

The probe is adequate for the strand call. What it does not give you is
RSeQC's read-distribution QC, so if you want that, install RSeQC into a
virtualenv once:

```bash
python3 -m venv ~/venv/rseqc
~/venv/rseqc/bin/pip install RSeQC
export PATH="$HOME/venv/rseqc/bin:$PATH"   # before running bam_qc.sh
```

It pulls in pysam and bx-python, both of which compile C extensions, so do that
on a compute node with a toolchain loaded rather than on the login node.

---

## Strandedness reference

The recurring question with this data. Do not guess it — `bam_qc.sh` infers it
from a read subsample and records the answer.

| Library | featureCounts | htseq-count | Typical kit |
|---|---|---|---|
| Unstranded | `-s 0` | `-s no` | Older / non-stranded protocols |
| Forward (fr-secondstrand) | `-s 1` | `-s yes` | Ligation-based |
| Reverse (fr-firststrand) | `-s 2` | `-s reverse` | dUTP; TruSeq Stranded mRNA |

Reverse is the commonest setting for modern Illumina stranded kits, which is why
the scripts default to it — but a default is not a measurement.

Two failure modes, one loud and one quiet. Picking the wrong *stranded* setting
assigns almost nothing and is obvious. Using `-s 0` on stranded data runs fine
and looks plausible while folding in antisense and overlapping-gene reads, which
is the one to watch for.

A high undetermined fraction usually means the BAM and GTF disagree on contig
naming (`chr1` vs `1`), not that the library is unusual. `bam_qc.sh` checks this
explicitly before anything else.

---

## featureCounts or htseq-count?

Pick one. They implement near-identical union-style gene-level counting and
agree to roughly 99% on standard data; featureCounts is about an order of
magnitude faster and handles paired-end and threading properly. Running both and
choosing the nicer result is not a defensible analysis.

The legitimate use for both is a one-off cross-check on two or three samples:
correlate the count vectors, confirm r > 0.99, then keep one. Material
disagreement points at ambiguous-read handling or a strandedness mismatch rather
than at the tools.

Worth knowing: nf-core/rnaseq dropped featureCounts as its quantifier at v3.0 on
accuracy grounds and now uses Salmon or RSEM, keeping featureCounts only for
biotype QC. For isoform-level questions, prefer transcript-level quantification.
For straightforward gene-level DE from existing BAMs, featureCounts is fine.

---

## Normalisation

Feed **raw counts** to edgeR, DESeq2 or limma-voom. Do not run differential
testing on CPM or TPM.

For visualisation, clustering and PCA, use TMM-normalised log2 CPM:

```r
library(edgeR)
y <- DGEList(counts = cts)
keep <- filterByExpr(y, group = grp); y <- y[keep, , keep.lib.sizes = FALSE]
y <- calcNormFactors(y)                        # TMM
logcpm <- cpm(y, log = TRUE, prior.count = 2)
```

DESeq2's `vst()` is equally acceptable and behaves better at low counts.
`edgeR_norm_Plasma_exosome_small_RNAseq.R` is a worked example of this route
end to end, including the QC plots worth producing before and after filtering.

---

## Requirements

Software, loaded as modules on the cluster:

- Trimmomatic
- STAR (or TopHat2 + Bowtie2 for the legacy route)
- samtools >= 1.9
- Subread >= 2.0.2 for featureCounts (`--countReadPairs` requires 2.0.2+)
- HTSeq, for the legacy counting route
- RSeQC >= 4.0
- MultiQC >= 1.14
- GNU Parallel, for the older batch scripts
- Python 3, for the two helper scripts
- Bash 4+ (the discovery helper uses arrays and `nullglob`)
- R with edgeR, locfit, statmod, ggfortify, gplots, RColorBrewer, calibrate

Reference data: a genome FASTA, a matching GTF, and a STAR index built from the
same pair. Contig naming must be consistent between them and the BAMs.

---

## Conventions

- Each script opens with a `##` description and author line, then the shebang.
- Paths are masked as `/home/projects/c********/`; edit before use.
- Older batch scripts keep sample names in a `SAMPLES` array near the top; the
  featureCounts stages discover them from `BAM_GLOB` instead (see above).
- Scheduler: the older alignment and counting scripts carry `#PBS` directives
  for Torque; the newer QC and featureCounts scripts are submitted through
  `submit_featurecounts.sh`, which uses Slurm. The stage scripts themselves
  contain no scheduler directives and take `THREADS` from the environment, so
  porting them is a matter of swapping the wrapper's header.
- Config values in the newer scripts use `${VAR:-default}`, so they can be
  overridden by exporting the variable instead of editing the file.

---

## Known issues

- The repository targets two schedulers: `#PBS` in the older scripts, Slurm in
  `submit_featurecounts.sh`. This is deliberate rather than an oversight, but it
  means a single site will need to port one set or the other.
- `tophat_batch_p13.sh` has a real group ID in its `#PBS` directives where the
  other scripts mask it, and its `SAMPLES` array repeats `E-14-22_3CYT`.
- `batch_trimmomatic.sh` hard-codes a single adapter sequence.

---
