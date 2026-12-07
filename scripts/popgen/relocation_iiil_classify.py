#!/usr/bin/env python3
"""#98 III-L round 3: junction-spanning read counts at two stringencies (same logic as relocation_il_fam10.py classify).

Usage: relocation_iiil_classify.py PROBES_TSV < SAM      (minimap2 -ax sr --MD -N 10 to probes.fa)
A read counts for a probe if its alignment covers junction +-FLANK with <= MAXMM mismatches/indels in that window, with clipping only where the read
leaves the probe, and AS within 10 of the read's best AS. Stringencies: strict (FLANK 20, MAXMM 2) and relaxed (FLANK 10, MAXMM 4).
Stdlib only.
"""
import csv
import re
import sys
from collections import defaultdict

MD_RE = re.compile(r"(\d+)|\^([A-Z]+)|([A-Z])")
CIG_RE = re.compile(r"(\d+)([MIDNSHP=X])")
LEVELS = {"strict": (20, 2), "relaxed": (10, 4)}


def main():
    probes = list(csv.DictReader(open(sys.argv[1]), delimiter="\t"))
    j0 = {r["probe"]: int(r["junction_index0"]) for r in probes}
    plen = {r["probe"]: int(r["length"]) for r in probes}
    reads = defaultdict(list)
    for line in sys.stdin:
        if line.startswith("@"):
            continue
        f = line.rstrip("\n").split("\t")
        flag, ref, pos, cigar = int(f[1]), f[2], int(f[3]) - 1, f[5]
        if flag & 4 or ref == "*":
            continue
        tags = {t[:2]: t[5:] for t in f[11:]}
        ops = [(int(n), o) for n, o in CIG_RE.findall(cigar)]
        ql = ops[0][0] if ops[0][1] in "SH" else 0
        qt = ops[-1][0] if ops[-1][1] in "SH" else 0
        edits, p = set(), pos
        for num, dele, sub in MD_RE.findall(tags.get("MD", "")):
            if num:
                p += int(num)
            elif dele:
                edits.update(range(p, p + len(dele)))
                p += len(dele)
            else:
                edits.add(p)
                p += 1
        rpos = pos
        for n, o in ops:
            if o == "I":
                edits.add(rpos)
            elif o in "MDN=X":
                rpos += n
        reads[(f[0], flag & 192)].append((ref, pos, rpos, ql, qt, int(tags.get("AS", 0)), edits))
    span = {lv: defaultdict(set) for lv in LEVELS}
    for name, alns in reads.items():
        best = max(a[5] for a in alns)
        for ref, pos, aend, ql, qt, asc, edits in alns:
            if asc < best - 10:
                continue
            j = j0[ref]
            if ql > 10 and pos > 0:
                continue
            if qt > 10 and aend < plen[ref]:
                continue
            for lv, (fl, mm) in LEVELS.items():
                if pos > j - fl or aend < j + fl:
                    continue
                if sum(1 for e in edits if j - fl <= e < j + fl) > mm:
                    continue
                span[lv][ref].add(name)
    print("probe\tn_spanning_strict\tn_spanning_relaxed")
    for pr in j0:
        print(f"{pr}\t{len(span['strict'][pr])}\t{len(span['relaxed'][pr])}")


if __name__ == "__main__":
    main()
