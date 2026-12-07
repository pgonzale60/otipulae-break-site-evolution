#!/usr/bin/env python3
"""Farm22 (stdlib; SAM on stdin): reads of an isolate mapped to the DF5110 assembly, summarised at DF5110's IV-L arrangement (#98 round 5).
usage: site_usage_df5110_reads.py ISOLATE OUT.tsv
Contig 4 (JASJZA010000004.1) = DF5110 IV; its IV-L.1 healed ONT junction is at contig position 1,583 and the IV:39,803 breakpoint at 1,598.
Per isolate: telomere-clipped (healed) reads at contig 4 1,570-1,600, reads spanning the breakpoint (aligned >= 15 bp on each side of 1,598),
non-telomeric clips with boundary 1,590-1,606, healed reads at the starts of contig 5 (I-L.2-type end) and contig 1 (I-L.1), and the top healed
junction positions on contigs 4/5/1 within the first 6 kb."""
import re
import sys
from collections import Counter

CIG = re.compile(r"(\d+)([MIDNSHP=X])")
TELO = re.compile(r"(TTAGGC){2}|(GCCTAA){2}")
iso, out = sys.argv[1:3]
C4, C5, C1 = "JASJZA010000004.1", "JASJZA010000005.1", "JASJZA010000001.1"
m = Counter()
healed_pos = Counter()
for line in sys.stdin:
    if line.startswith("@"):
        continue
    f = line.split("\t", 11)
    flag, c, pos, mq, cig, seq = int(f[1]), f[2].split("|")[-1], int(f[3]), int(f[4]), f[5], f[9]
    if flag & 0x904 or c not in (C4, C5, C1):
        continue
    ops = [(int(n), o) for n, o in CIG.findall(cig)]
    rl = sum(n for n, o in ops if o in "MDN=X")
    end = pos + rl - 1
    if ops[0][1] == "S" and ops[0][0] >= 12:
        clip = seq[: ops[0][0]]
        tel = bool(TELO.search(clip))
        if tel and pos <= 6000:
            healed_pos[(c, pos)] += 1
        if c == C4 and tel and 1570 <= pos <= 1600:
            m["healed_c4_1570_1600"] += 1
            m["healed_c4_1570_1600_mq20"] += mq >= 20
        if c == C4 and not tel and 1590 <= pos <= 1606:
            m["nontelo_clip_left_c4_1590_1606"] += 1
        if c == C5 and tel and pos <= 30:
            m["healed_c5_start"] += 1
        if c == C1 and tel and pos <= 30:
            m["healed_c1_start"] += 1
    if ops[-1][1] == "S" and ops[-1][0] >= 12:
        clip = seq[-ops[-1][0]:]
        if c == C4 and not TELO.search(clip) and 1590 <= end <= 1606:
            m["nontelo_clip_right_c4_1590_1606"] += 1
    if c == C4 and not any(o == "S" and n >= 12 for n, o in ops) and pos <= 1583 and end >= 1613:
        m["spanning_c4_breakpoint_1598_pm15"] += 1
        m["spanning_c4_breakpoint_mq20"] += mq >= 20
with open(out, "w") as fh:
    fh.write("isolate\tmetric\tn\n")
    for k in ("healed_c4_1570_1600", "healed_c4_1570_1600_mq20", "spanning_c4_breakpoint_1598_pm15", "spanning_c4_breakpoint_mq20",
              "nontelo_clip_left_c4_1590_1606", "nontelo_clip_right_c4_1590_1606", "healed_c5_start", "healed_c1_start"):
        fh.write(f"{iso}\t{k}\t{m[k]}\n")
    for (c, p), n in healed_pos.most_common(12):
        fh.write(f"{iso}\thealed_junction_{c[-9:-2]}:{p}\t{n}\n")
