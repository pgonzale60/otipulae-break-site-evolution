#!/usr/bin/env python3
"""Opposite-strand peak pairing in END-seq: geometry at the curated loci, and a strand-shift null for pairs genome-wide.
Usage: cew1_endseq_pairs.py CANDIDATES_TSV LOCI_TSV
A pair = a + strand peak and a - strand peak on one contig with d = pos(+) - pos(-) in [DMIN, DMAX]. Null: the - strand peaks of each contig
are shifted by a random offset (>= 1 kb, circular on the contig); this keeps each strand's peak positions and weights and breaks pairing."""
import csv, os, sys, bisect, random
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cew1_endseq_peaks import PAIR_DMIN, PAIR_DMAX, SEL_READS, SEL_ENRICH, SEL_RUNS, SEL_TPS
from collections import defaultdict

cand, loci_tsv = sys.argv[1:3]
random.seed(154)
C = list(csv.DictReader(open(cand), delimiter="\t"))
fai = {l.split("\t")[0]: int(l.split("\t")[1]) for l in open("ref/nxOscTipu1.2.primary.fa.fai")}
loci = list(csv.DictReader(open(loci_tsv), delimiter="\t"))


def sel(reads, enrich, runs, tps):
    return [c for c in C if float(c["summit_w"]) >= reads and float(c["enrich"]) >= enrich and int(c["n_wt_runs"]) >= runs
            and int(c["n_timepoints"]) >= tps and c["motif_artifact"] == "False"]


def split(P):
    d = defaultdict(lambda: ([], []))
    for c in P:
        d[c["contig"]][0 if c["strand"] == "+" else 1].append((int(c["summit"]), float(c["summit_w"])))
    for k in d:
        d[k][0].sort(); d[k][1].sort()
    return d


def pairs(d, dmin, dmax, shift=False):
    n = 0
    for c, (pl, mi) in d.items():
        L = fai[c]
        if shift:
            o = random.randint(1000, L - 1000)
            mi = sorted(((p + o) % L, w) for p, w in mi)
        mp = [p for p, _ in mi]
        for p, _ in pl:
            i = bisect.bisect_left(mp, p - dmax); j = bisect.bisect_right(mp, p - dmin)
            n += j - i
    return n


# geometry at the 24 curated loci (+-60 bp): strongest + and - peak in the full candidate table (>= 20 reads, 5x)
print("locus class | + peak (offset from mid, reads) | - peak | d = pos(+) - pos(-) | weight ratio +/-")
full = split(sel(20, 5, 0, 0))
geo = defaultdict(list)
for l in loci:
    m = int(l["mid_1.2"]); pl, mi = full[l["contig"]]
    a = max((x for x in pl if abs(x[0] - m) <= 60), key=lambda x: x[1], default=None)
    b = max((x for x in mi if abs(x[0] - m) <= 60), key=lambda x: x[1], default=None)
    if a and b:
        geo[l["class"]].append(a[0] - b[0])
        print(f"{l['locus']:12s} {l['class']:11s} | {a[0] - m:+4d} {a[1]:7.0f} | {b[0] - m:+4d} {b[1]:7.0f} | {a[0] - b[0]:+4d} | {a[1] / b[1]:.2f}")
    else:
        print(f"{l['locus']:12s} {l['class']:11s} | + {a} | - {b}")
for k, v in geo.items():
    print(k, "d values", sorted(v))
dall = [x for v in geo.values() for x in v]
DMIN, DMAX = min(dall), max(dall)
print(f"derived from the loci: [{DMIN}, {DMAX}]; caller constants (cew1_endseq_peaks.py): [{PAIR_DMIN}, {PAIR_DMAX}]", "(match)" if (DMIN, DMAX) == (PAIR_DMIN, PAIR_DMAX) else "(MISMATCH: update the caller)")
print("window used: d in [%d, %d]" % (DMIN, DMAX))
for name, args in (("called peak set (caller SEL_* parameters)", (SEL_READS, SEL_ENRICH, SEL_RUNS, SEL_TPS)), ("50 reads, 5x, 3 runs, 2 tps", (50, 5, 3, 2)), ("30 reads, 5x, 3 runs, 2 tps", (30, 5, 3, 2))):
    P = sel(*args); d = split(P)
    real = pairs(d, DMIN, DMAX); null = [pairs(d, DMIN, DMAX, True) for _ in range(20)]
    nm = sum(null) / len(null)
    print(f"{name}: peaks {len(P)}; opposite-strand pairs with d in window: {real}; null mean {nm:.2f} (max {max(null)}); FDR for pairs ~ {nm / max(real, 1):.3f}")
    # which loci are paired / not
    pl = sum(1 for l in loci if any(abs(p - int(l['mid_1.2'])) <= 30 for p, _ in d[l['contig']][0]) and any(abs(p - int(l['mid_1.2'])) <= 30 for p, _ in d[l['contig']][1]))
    print(f"   curated loci with both strands called: {pl} of {len(loci)}")
