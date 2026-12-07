#!/usr/bin/env python3
"""Are the V-L.1 deletion reads anchored outside the V-L tandem duplication?

Usage: samtools view BAM V:29000-32000 | vl1_deletion_anchor.py ISOLATE > reads.tsv

Reads (ONT, nxOscTipu1.1) that span the 416-bp V-L.1 deletion interval (V:30,364-30,779 on nxOscTipu1.2; the 1.1->1.2
edits upstream of it total < 10 bp) are classed as deletion (a CIGAR D >= 300 bp starting within 50 bp of 30,364) or intact.
The duplication copy holding V-L.1 ends at V:30,903 (site_relations/unit_hits.tsv, nxOscTipu1.2); a read is anchored if it
aligns >= 500 bp past that end, into sequence present once in CEW1.
"""
import re
import sys

DEL_START, DEL_END, DUP_END, ANCHOR = 30364, 30779, 30903, 500
iso = sys.argv[1]
print("isolate\tread\tflag\tmapq\tref_start\tref_end\tclass\tdel_start\tdel_len\tbp_past_dup_end\tanchored\tsa")
for line in sys.stdin:
    f = line.rstrip("\n").split("\t")
    flag, pos, mapq, cigar = int(f[1]), int(f[3]), int(f[4]), f[5]
    if flag & 0x904:
        continue
    ref, dels = pos, []
    for n, op in re.findall(r"(\d+)([MIDNSHP=X])", cigar):
        n = int(n)
        if op == "D" and n >= 300:
            dels.append((ref, n))
        if op in "MDN=X":
            ref += n
    end = ref - 1
    if pos > DEL_START - 200 or end < DEL_END + 200:
        continue
    hit = [d for d in dels if abs(d[0] - DEL_START) <= 50]
    cls = "deletion" if hit else "intact"
    ds, dl = hit[0] if hit else ("", "")
    past = end - DUP_END
    sa = next((x[5:] for x in f[11:] if x.startswith("SA:Z:")), "")
    print(f"{iso}\t{f[0]}\t{flag}\t{mapq}\t{pos}\t{end}\t{cls}\t{ds}\t{dl}\t{past}\t{past >= ANCHOR}\t{sa}")
