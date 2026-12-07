#!/usr/bin/env python3
"""Within-end duplication structure around the 25 CEW1 break sites (#98). Runs on Farm22.

Usage: cbm_end_selfdup.py REF_FASTA SITE_IDS_TSV OUT_DIR [END_BP]
Needs samtools and minimap2 on PATH.

Each chromosome end (END_BP, default 100 kb, from the telomere) is aligned to itself (minimap2 asm20, -DP, all
chains, diagonal removed). Output selfdup.tsv: one row per direct or inverted block >= MIN_BP at >= MIN_ID identity,
in chromosome coordinates, with the break sites each block covers.
"""
import csv
import subprocess
import sys

ref, site_tsv, out = sys.argv[1:4]
END = int(sys.argv[4]) if len(sys.argv) > 4 else 100000
MIN_BP, MIN_ID = 1500, 0.90
sites = list(csv.DictReader(open(site_tsv), delimiter="\t"))
fai = {l.split("\t")[0]: int(l.split("\t")[1]) for l in open(ref + ".fai")}


def sh(cmd):
    return subprocess.run(cmd, shell=True, check=True, capture_output=True, text=True).stdout


rows = []
for end in sorted({s["end"] for s in sites}):
    contig, arm = end.split("-")
    n = fai[contig]
    lo, hi = (1, END) if arm == "L" else (n - END + 1, n)
    seq = "".join(sh(f"samtools faidx {ref} {contig}:{lo}-{hi}").splitlines()[1:])
    fa = f"{out}/{end}.fa"
    open(fa, "w").write(f">{end}\n{seq}\n")
    here = [(s["site_id"], int(s["pos_nxOscTipu1.2"])) for s in sites if s["end"] == end]
    for line in sh(f"minimap2 -x asm20 -c -DP -N 50 -p 0.1 {fa} {fa} 2>/dev/null").splitlines():
        f = line.split("\t")
        qs, qe, ts, te, nm, blk = int(f[2]), int(f[3]), int(f[7]), int(f[8]), int(f[9]), int(f[10])
        if blk < MIN_BP or nm / blk < MIN_ID or (f[4] == "+" and qs >= ts):
            continue  # one direction per direct pair; diagonal is excluded by qs>=ts
        a, b = (lo + qs, lo + qe), (lo + ts, lo + te)
        cov = [sid for sid, p in here if a[0] <= p <= a[1] or b[0] <= p <= b[1]]
        rows.append([end, f[4], a[0], a[1], b[0], b[1], blk, round(nm / blk, 4), ",".join(cov)])
rows.sort(key=lambda r: (r[0], -r[6]))
with open(f"{out}/selfdup.tsv", "w") as fh:
    fh.write("end\tstrand\tA_start\tA_end\tB_start\tB_end\tblock_bp\tidentity\tsites_covered\n")
    for r in rows:
        fh.write("\t".join(map(str, r)) + "\n")
print(len(rows), "blocks")
