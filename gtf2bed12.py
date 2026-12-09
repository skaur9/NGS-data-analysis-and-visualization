#!/usr/bin/env python3
"""Convert a GTF to BED12 (one line per transcript) for RSeQC.

Usage: gtf2bed12.py in.gtf out.bed12
Groups 'exon' features by transcript_id. CDS extents set thickStart/thickEnd
when present; otherwise the transcript is marked non-coding (thick == start).
"""
import sys
import re
import gzip
from collections import defaultdict

ATTR = re.compile(r'(\S+)\s+"([^"]*)"')


def opener(path):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path)


def main(gtf_path, bed_path):
    exons = defaultdict(list)
    cds = defaultdict(list)
    meta = {}

    with opener(gtf_path) as fh:
        for line in fh:
            if not line or line[0] == "#":
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9:
                continue
            feat = f[2]
            if feat not in ("exon", "CDS"):
                continue
            attrs = dict(ATTR.findall(f[8]))
            tid = attrs.get("transcript_id")
            if not tid:
                continue
            start, end = int(f[3]) - 1, int(f[4])   # GTF is 1-based inclusive
            if feat == "exon":
                exons[tid].append((start, end))
                meta[tid] = (f[0], f[6])
            else:
                cds[tid].append((start, end))

    if not exons:
        sys.exit("ERROR: no 'exon' features with transcript_id found in " + gtf_path)

    n = 0
    with open(bed_path, "w") as out:
        for tid, blocks in exons.items():
            blocks.sort()
            chrom, strand = meta[tid]
            chrom_start = blocks[0][0]
            chrom_end = blocks[-1][1]
            if tid in cds:
                c = sorted(cds[tid])
                thick_start, thick_end = c[0][0], c[-1][1]
            else:
                thick_start = thick_end = chrom_start
            sizes = ",".join(str(e - s) for s, e in blocks)
            starts = ",".join(str(s - chrom_start) for s, e in blocks)
            out.write("\t".join([
                chrom, str(chrom_start), str(chrom_end), tid, "0", strand,
                str(thick_start), str(thick_end), "0",
                str(len(blocks)), sizes, starts,
            ]) + "\n")
            n += 1

    sys.stderr.write(f"gtf2bed12: wrote {n} transcripts to {bed_path}\n")


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    main(sys.argv[1], sys.argv[2])
