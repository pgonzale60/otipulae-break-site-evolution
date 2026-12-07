#!/usr/bin/env python3
"""Farm22 (stdlib; SAM on stdin): soft-clipped reads whose aligned end falls in a window (non-telomeric partner junctions; #98 round 4).
usage: site_usage_clips.py CHROM LO HI ISOLATE OUT_PREFIX  -> OUT_PREFIX.clips.tsv (one row per read) and OUT_PREFIX.clips.fa (clip sequence).
A clip >= 20 bp at the left (boundary = reference_start) or right (reference_end) end of a primary alignment on CHROM with the boundary in LO..HI
and no 2-unit telomere repeat in the clip."""
import re
import sys

CIG = re.compile(r"(\d+)([MIDNSHP=X])")
TELO = re.compile(r"(TTAGGC){2}|(GCCTAA){2}")
chrom, lo, hi, iso, pre = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), sys.argv[4], sys.argv[5]
KEEP_TELO = len(sys.argv) > 6 and sys.argv[6] == "keep_telomeric"  # also report telomeric clips (flag column) and clips >= 12 bp
rows = []
for line in sys.stdin:
    if line.startswith("@"):
        continue
    f = line.split("\t", 11)
    flag, c, pos, mq, cig, seq = int(f[1]), f[2], int(f[3]), int(f[4]), f[5], f[9]
    if flag & 0x904 or c != chrom:
        continue
    ops = [(int(n), o) for n, o in CIG.findall(cig)]
    rl = sum(n for n, o in ops if o in "MDN=X")
    end = pos + rl  # one past the last aligned base
    mn = 12 if KEEP_TELO else 20
    if ops[0][1] == "S" and ops[0][0] >= mn and lo <= pos <= hi and (KEEP_TELO or not TELO.search(seq[: ops[0][0]])):
        rows.append((f[0], "L", pos, mq, ops[0][0], seq[: ops[0][0]]))
    if ops[-1][1] == "S" and ops[-1][0] >= mn and lo <= end - 1 <= hi and (KEEP_TELO or not TELO.search(seq[-ops[-1][0]:])):
        rows.append((f[0], "R", end - 1, mq, ops[-1][0], seq[-ops[-1][0]:]))
with open(pre + ".clips.tsv", "w") as t, open(pre + ".clips.fa", "w") as fa:
    t.write("isolate\tread\tside\tboundary_pos\tmapq\tclip_len\ttelomeric_clip\n")
    for i, r in enumerate(rows):
        t.write(f"{iso}\t{r[0]}\t{r[1]}\t{r[2]}\t{r[3]}\t{r[4]}\t{int(bool(TELO.search(r[5])))}\n")
        fa.write(f">{iso}|{i}|{r[1]}|{r[2]}\n{r[5]}\n")
print(len(rows), "clips", file=sys.stderr)
