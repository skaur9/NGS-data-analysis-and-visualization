#!/usr/bin/env python3
"""Summarise RSeQC infer_experiment + samtools flagstat into a strandedness call.

Usage: parse_strandedness.py QC_DIR

Reads, in order of preference:
       QC_DIR/rseqc/<sample>.infer_experiment.txt    (RSeQC, if installed)
       QC_DIR/strand_probe/<sample>.probe.tsv        (featureCounts fallback)
       QC_DIR/samtools/<sample>.flagstat             (optional)
Writes QC_DIR/strandedness.conf      <- sourced by run_featurecount.sh
       QC_DIR/qc_strandedness.tsv
       QC_DIR/qc_report.md
Exit 0 = confident call, 1 = ambiguous / no call (do not proceed to counting).

Author: Simranjeet Kaur
"""
import os
import re
import sys
import glob

FWD_PE, REV_PE = '"1++,1--,2+-,2-+"', '"1+-,1-+,2++,2--"'
FWD_SE, REV_SE = '"++,--"', '"+-,-+"'

# call thresholds on forward/(forward+reverse)
STRANDED_HI, STRANDED_LO = 0.80, 0.20
UNSTRANDED_BAND = (0.40, 0.60)
MAX_UNDETERMINED = 0.30
MIN_MAPPED_PCT = 70.0

LABEL = {0: "unstranded", 1: "forward", 2: "reverse"}
HTSEQ = {0: "no", 1: "yes", 2: "reverse"}


def parse_infer(path):
    layout, failed, fwd, rev = None, None, None, None
    with open(path) as fh:
        for line in fh:
            s = line.strip()
            if s.startswith("This is"):
                layout = "paired" if "PairEnd" in s else "single"
            elif s.startswith("Fraction of reads failed"):
                failed = float(s.rsplit(":", 1)[1])
            elif s.startswith("Fraction of reads explained by"):
                pat = s.split("explained by", 1)[1].rsplit(":", 1)[0].strip()
                val = float(s.rsplit(":", 1)[1])
                if pat in (FWD_PE, FWD_SE):
                    fwd = val
                elif pat in (REV_PE, REV_SE):
                    rev = val
    return layout, failed, fwd, rev


def parse_probe(path):
    """featureCounts fallback: assignment counts under -s 0/1/2.

    Written by bam_qc.sh when RSeQC is unavailable. Format:
        # layout=paired
        s	assigned	total
        0	123456	200000
        1	4321	200000
        2	118000	200000

    Forward/reverse fractions are the -s 1 and -s 2 assignment rates, which
    feed the same decision rule as the RSeQC pattern fractions.
    """
    layout, a, total = None, {}, None
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if line.startswith("# layout="):
                layout = line.split("=", 1)[1]
                continue
            if not line or line.startswith(("#", "s\t")):
                continue
            f = line.split("\t")
            if len(f) < 3:
                continue
            a[int(f[0])] = int(f[1])
            total = int(f[2])
    if total is None or total <= 0 or not a:
        return layout, None, None, None
    best = max(a.values())
    failed = 1.0 - best / total
    fwd = a.get(1, 0) / total
    rev = a.get(2, 0) / total
    return layout, failed, fwd, rev


def parse_flagstat(path):
    total = mapped_pct = None
    if not os.path.exists(path):
        return total, mapped_pct
    with open(path) as fh:
        for line in fh:
            if " in total " in line:
                total = int(line.split()[0])
            elif re.search(r"\bmapped \(", line) and "primary" not in line:
                m = re.search(r"\(([\d.]+)%", line)
                if m:
                    mapped_pct = float(m.group(1))
    return total, mapped_pct


def call_strand(fwd, rev):
    if fwd is None or rev is None:
        return None, None
    denom = fwd + rev
    if denom <= 0:
        return None, None
    pf = fwd / denom
    if pf >= STRANDED_HI:
        return 1, pf
    if pf <= STRANDED_LO:
        return 2, pf
    if UNSTRANDED_BAND[0] <= pf <= UNSTRANDED_BAND[1]:
        return 0, pf
    return None, pf


def main(qc_dir):
    files = sorted(glob.glob(os.path.join(qc_dir, "rseqc", "*.infer_experiment.txt")))
    method, suffix, reader = "RSeQC infer_experiment", ".infer_experiment.txt", parse_infer
    if not files:
        files = sorted(glob.glob(os.path.join(qc_dir, "strand_probe", "*.probe.tsv")))
        method, suffix, reader = "featureCounts probe", ".probe.tsv", parse_probe
    if not files:
        sys.exit(f"ERROR: no strandedness evidence found. Expected either\n"
                 f"  {qc_dir}/rseqc/*.infer_experiment.txt   or\n"
                 f"  {qc_dir}/strand_probe/*.probe.tsv")
    print(f"Strandedness evidence: {method} ({len(files)} samples)")

    rows, flags = [], []
    for path in files:
        sample = os.path.basename(path)[: -len(suffix)]
        layout, failed, fwd, rev = reader(path)
        strand, pf = call_strand(fwd, rev)
        total, mapped_pct = parse_flagstat(
            os.path.join(qc_dir, "samtools", sample + ".flagstat"))

        if strand is None:
            flags.append(f"{sample}: AMBIGUOUS strand "
                         f"(fwd={fwd}, rev={rev}) - inspect manually")
        if failed is not None and failed > MAX_UNDETERMINED:
            flags.append(f"{sample}: {failed:.1%} of reads undetermined "
                         f"(>{MAX_UNDETERMINED:.0%}) - check GTF/BAM contig naming")
        if mapped_pct is not None and mapped_pct < MIN_MAPPED_PCT:
            flags.append(f"{sample}: only {mapped_pct:.1f}% mapped "
                         f"(<{MIN_MAPPED_PCT:.0f}%)")

        rows.append(dict(sample=sample, layout=layout, total=total,
                         mapped_pct=mapped_pct, failed=failed, fwd=fwd, rev=rev,
                         pf=pf, strand=strand))

    # ---- consensus
    calls = [r["strand"] for r in rows if r["strand"] is not None]
    layouts = {r["layout"] for r in rows if r["layout"]}
    consensus = None
    if calls:
        consensus = max(set(calls), key=calls.count)
        if len(set(calls)) > 1:
            for r in rows:
                if r["strand"] is not None and r["strand"] != consensus:
                    flags.append(f"{r['sample']}: calls {LABEL[r['strand']]} but "
                                 f"cohort consensus is {LABEL[consensus]}")
    if len(calls) < len(rows):
        flags.append(f"{len(rows) - len(calls)} of {len(rows)} samples gave no "
                     f"confident call")
    if len(layouts) > 1:
        flags.append(f"MIXED library layouts in cohort: {sorted(layouts)} - "
                     f"featureCounts needs one -p setting, split the run")

    paired = "true" if layouts == {"paired"} else (
        "false" if layouts == {"single"} else "MIXED")
    confident = consensus is not None and len(set(calls)) == 1 and \
        len(calls) == len(rows) and paired != "MIXED"

    # ---- tsv
    tsv = os.path.join(qc_dir, "qc_strandedness.tsv")
    with open(tsv, "w") as out:
        out.write("sample\tlayout\ttotal_reads\tmapped_pct\tundetermined\t"
                  "frac_forward\tfrac_reverse\tpct_forward_of_called\tcall\t"
                  "featurecounts_s\thtseq_s\n")
        for r in rows:
            fmt = lambda v, p="": "NA" if v is None else (f"{v:{p}}" if p else str(v))
            out.write("\t".join([
                r["sample"], r["layout"] or "NA", fmt(r["total"]),
                fmt(r["mapped_pct"], ".1f"), fmt(r["failed"], ".4f"),
                fmt(r["fwd"], ".4f"), fmt(r["rev"], ".4f"), fmt(r["pf"], ".3f"),
                LABEL.get(r["strand"], "ambiguous"),
                "NA" if r["strand"] is None else str(r["strand"]),
                "NA" if r["strand"] is None else HTSEQ[r["strand"]],
            ]) + "\n")

    # ---- conf
    conf = os.path.join(qc_dir, "strandedness.conf")
    with open(conf, "w") as out:
        out.write("# Generated by parse_strandedness.py - do not edit by hand.\n")
        out.write(f"# samples={len(rows)} consensus={LABEL.get(consensus, 'none')} "
                  f"confident={confident}\n")
        out.write(f"# method={method}\n")
        out.write(f"QC_CONFIDENT={'true' if confident else 'false'}\n")
        if consensus is not None:
            out.write(f"STRAND={consensus}\n")
        out.write(f"PAIRED={paired}\n")

    # ---- markdown report
    md = os.path.join(qc_dir, "qc_report.md")
    with open(md, "w") as out:
        out.write("# BAM QC and strandedness report\n\n")
        out.write(f"- Samples examined: **{len(rows)}**\n")
        out.write(f"- Strandedness evidence: **{method}**\n")
        layout_txt = {"true": "paired-end", "false": "single-end"}.get(paired, "MIXED")
        out.write(f"- Library layout: **{layout_txt}**\n")
        out.write(f"- Strandedness consensus: **{LABEL.get(consensus, 'NO CALL')}**"
                  f" (featureCounts `-s {consensus}`, "
                  f"htseq-count `-s {HTSEQ.get(consensus, 'NA')}`)\n"
                  if consensus is not None else
                  "- Strandedness consensus: **NO CALL**\n")
        out.write(f"- Safe to proceed to counting: "
                  f"**{'YES' if confident else 'NO - resolve flags first'}**\n\n")

        out.write("## Flags\n\n")
        if flags:
            for f in flags:
                out.write(f"- {f}\n")
        else:
            out.write("- None. All samples agree, mapping rates and "
                      "undetermined fractions within thresholds.\n")

        out.write("\n## Per-sample\n\n")
        out.write("| sample | layout | mapped % | undet. | fwd | rev | call |\n")
        out.write("|---|---|---|---|---|---|---|\n")
        for r in rows:
            g = lambda v, p: "NA" if v is None else f"{v:{p}}"
            out.write(f"| {r['sample']} | {r['layout'] or 'NA'} | "
                      f"{g(r['mapped_pct'], '.1f')} | {g(r['failed'], '.3f')} | "
                      f"{g(r['fwd'], '.3f')} | {g(r['rev'], '.3f')} | "
                      f"{LABEL.get(r['strand'], '**ambiguous**')} |\n")
        out.write("\n## Interpretation\n\n"
                  "`fwd` is the fraction matching the read-strand-equals-gene-strand\n"
                  "pattern, `rev` the opposite. One near 1.0 means a stranded library;\n"
                  "both near 0.5 means unstranded. A high `undet.` fraction usually\n"
                  "means the BAM and the GTF disagree on contig names, not that the\n"
                  "library is odd.\n")

    print(f"Wrote {tsv}\n      {conf}\n      {md}")
    print(f"Consensus: {LABEL.get(consensus, 'NO CALL')}  "
          f"paired: {paired}  confident: {confident}")
    if flags:
        print("\nFLAGS:")
        for f in flags:
            print("  - " + f)
    return 0 if confident else 1


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    sys.exit(main(sys.argv[1]))
