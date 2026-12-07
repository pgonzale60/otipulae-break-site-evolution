#!/usr/bin/env python3
"""Farm22 (stdlib; SAM on stdin): alleles of reads spanning each CBM 33-mer with >= 10 bp of aligned flank on each side (#98 round 4).
usage: site_usage_alleles.py SITES.tsv ISOLATE OUT.tsv   (SITES: site_id, contig, mlo, mhi 1-based inclusive; reads mapped to nxOscTipu1.2)
A read counts if it is a primary alignment and every reference position mlo-10..mhi+10 lies in an aligned (M/=/X) or deleted (D) block
(no clip inside), and no 2-unit telomere repeat is in the read. The allele is the read bases over mlo..mhi, '-' for a deleted
reference base, inserted bases kept in lower case. n_mq20 counts MAPQ >= 20."""
import re
import sys
from collections import Counter

CIG = re.compile(r"(\d+)([MIDNSHP=X])")
TELO = re.compile(r"(TTAGGC){2}|(GCCTAA){2}")
FL = 10
sites = [l.rstrip("\n").split("\t") for l in open(sys.argv[1]) if not l.startswith("site_id")]
sites = [(s[0], s[1], int(s[2]), int(s[3])) for s in sites]
iso, out = sys.argv[2], sys.argv[3]
cnt = Counter()
n_span = Counter()
for line in sys.stdin:
    if line.startswith("@"):
        continue
    f = line.split("\t", 11)
    flag, chrom, pos, mq, cigar, seq = int(f[1]), f[2], int(f[3]), int(f[4]), f[5], f[9]
    if flag & 0x904 or chrom == "*":
        continue
    if TELO.search(seq):
        continue
    ops = [(int(n), o) for n, o in CIG.findall(cigar)]
    rpos, qpos = pos, 0
    # per-reference-position base map over the span of interest
    refbases = {}
    ins = {}
    clipped = []
    for n, o in ops:
        if o in "M=X":
            for i in range(n):
                refbases[rpos + i] = seq[qpos + i]
            rpos += n
            qpos += n
        elif o == "D" or o == "N":
            for i in range(n):
                refbases[rpos + i] = "-"
            rpos += n
        elif o == "I":
            ins[rpos - 1] = ins.get(rpos - 1, "") + seq[qpos:qpos + n].lower()
            qpos += n
        elif o == "S":
            qpos += n
    for sid, c, lo, hi in sites:
        if c != chrom:
            continue
        if all((p in refbases) for p in range(lo - FL, hi + FL + 1)):
            al = "".join(refbases[p] + ins.get(p, "") for p in range(lo, hi + 1))
            cnt[(sid, al, mq >= 20)] += 1
with open(out, "w") as fh:
    fh.write("isolate\tsite_id\tallele\tn_all\tn_mq20\n")
    alleles = {(s, a) for s, a, _ in cnt}
    for s, a in sorted(alleles):
        n20 = cnt[(s, a, True)]
        fh.write(f"{iso}\t{s}\t{a}\t{n20 + cnt[(s, a, False)]}\t{n20}\n")
