#!/usr/bin/env python3
"""Mean depth per 1-kb window from samtools depth -a text (MAPQ>=20 and all MAPQ); usage: ISO WORKDIR OUT.tsv."""
import sys
from collections import defaultdict

iso, wd, out = sys.argv[1:4]
WIN = 1000
rows = []
for region in ("IV:30001-45000", "I:10001-40000"):
    chrom = region.split(":")[0]
    acc = {q: defaultdict(lambda: [0, 0]) for q in ("q20", "q0")}
    for q in acc:
        for line in open(f"{wd}/{q}.{region}.txt"):
            c, p, d = line.split("\t")
            w = (int(p) - 1) // WIN * WIN
            acc[q][w][0] += int(d)
            acc[q][w][1] += 1
    for w in sorted(acc["q20"]):
        s, n = acc["q20"][w]
        s0, n0 = acc["q0"][w]
        rows.append((iso, chrom, w + 1, w + WIN, f"{s / n:.2f}", f"{s0 / n0:.2f}", n))
with open(out, "w") as fh:
    fh.write("isolate\tchrom\tstart\tend\tmean_depth_q20\tmean_depth_all\tn_positions\n")
    for r in rows:
        fh.write("\t".join(map(str, r)) + "\n")
