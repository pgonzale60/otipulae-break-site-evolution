#!/usr/bin/env python3
"""Stranded R1 5'-end counts at any MAPQ, with bwa XA alternative alignments of multimapped reads.
Usage: samtools view -f 0x40 -F 0xF04 BAM | cew1_endseq_fivep_all.py - OUT.tsv.gz
Columns: contig strand pos n_mq20 n_lowq n_xa frac
  n_mq20  primary alignments with MAPQ >= 20
  n_lowq  primary alignments with MAPQ < 20
  n_xa    alternative alignments listed in the XA tag of MAPQ < 20 reads (not their primary location)
  frac    allocated weight: MAPQ >= 20 reads count 1 at their primary; a MAPQ < 20 read counts 1/(1 + #XA) at its primary and at each XA location
bwa mem lists XA only when a read has <= 5 alternative hits (-h default), so MAPQ < 20 reads with more hits (or none) have no XA and are
counted once at the primary (frac = 1). XA is not expanded for MAPQ >= 20 reads (its entries are suboptimal hits). 5' end = alignment end
for reverse reads (soft clips not extended), as in cew1_endseq_peaks.py count."""
import gzip, re, sys
from collections import defaultdict

CIG = re.compile(r"(\d+)([MIDNSHP=X])")


def rlen(cigar):
    return sum(int(n) for n, op in CIG.findall(cigar) if op in "MDN=X")


def main(src, out):
    c = defaultdict(lambda: [0, 0, 0, 0.0])
    st = defaultdict(int)
    fh = sys.stdin if src == "-" else open(src)
    for line in fh:
        f = line.rstrip("\n").split("\t")
        flag, mq, pos = int(f[1]), int(f[4]), int(f[3])
        rev = bool(flag & 0x10)
        p5 = pos + rlen(f[5]) - 1 if rev else pos
        key = (f[2], "-" if rev else "+", p5)
        if mq >= 20:
            c[key][0] += 1; c[key][3] += 1.0; st["mq20"] += 1
            continue
        xa = next((t[5:] for t in f[11:] if t.startswith("XA:Z:")), "")
        alts = [a.split(",") for a in xa.split(";") if a]
        st["lowq_xa" if alts else "lowq_noxa"] += 1
        w = 1.0 / (1 + len(alts))
        c[key][1] += 1; c[key][3] += w
        for ch, p, cg, _nm in alts:
            r = p[0] == "-"
            q = int(p[1:])
            k2 = (ch, "-" if r else "+", q + rlen(cg) - 1 if r else q)
            c[k2][2] += 1; c[k2][3] += w
    with gzip.open(out, "wt") as o:
        for (ch, s, p), (a, b, x, w) in sorted(c.items()):
            o.write(f"{ch}\t{s}\t{p}\t{a}\t{b}\t{x}\t{w:.4f}\n")
    print(dict(st), file=sys.stderr)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
