# NGS-data-analysis-and-visualization

R and shell scripts for analysing total RNA-seq and small RNA-seq datasets with commonly used tools and methods. The scripts are working batch scripts from real projects rather than a packaged pipeline: each one is edited in place (paths, sample list, module versions) and submitted to an HPC scheduler.

Pipeline overview
Total RNA-seq (gene-level counts)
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

Optional / alternative branches:

batch_sort_bam_parallel_p13.sh + batch_htseq_parallel_p13.sh — the htseq-count route. Kept for reproducing earlier analyses. htseq-count needs name-sorted BAM, hence the separate sort step. New work should use featureCounts: it reads coordinate-sorted BAM directly, is natively multithreaded, and emits a merged matrix in one call.
Small RNA-seq
edgeR_norm_Plasma_exosome_small_RNAseq.R — takes a UMI count table and runs the full downstream analysis: library-size and MDS plots before and after filtering, TMM normalisation, logCPM export, PCA, BCV, correlation matrix, differential expression, smear and volcano plots. Written for the plasma exosome small RNA-seq study in Front Immunol (PMID: 34691048).
