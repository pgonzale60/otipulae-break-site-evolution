#!/usr/bin/env python3
"""#98 III-L round 3 (Farm22): where do the mates of telomere-healed reads at FAM03 retained halves map? (JU495 question)

Usage: relocation_iiil_mates.py ISOLATE SITES_TSV < SAM      (pairs pulled by BBDuk on fam03_retained.fa, minimap2 -ax sr to nxOscTipu1.2)
A telomere-healed read = leading/trailing soft clip >= 12 bp with >= 2 TTAGGC/GCCTAA units. It is placed at a FAM03 site when its aligned end next to the clip
is within 8 bp of the site's cut position (reads from identical FAM03 copies get MAPQ 0 and any of the copies). Prints one row per healed read:
isolate, site, mapq, aligned_chrom, aligned_pos, mate_chrom, mate_pos, mate_mapq. Stdlib only.
"""
import csv
import re
import sys

TELO = re.compile(r"(TTAGGC){2}|(GCCTAA){2}")
CIG = re.compile(r"(\d+)([MIDNSHP=X])")


def main():
    iso = sys.argv[1]
    sites = list(csv.DictReader(open(sys.argv[2]), delimiter="\t"))
    recs = {}
    for line in sys.stdin:
        if line.startswith("@"):
            continue
        f = line.rstrip("\n").split("\t")
        flag = int(f[1])
        if flag & 0x904:
            continue
        recs.setdefault(f[0], {})[1 if flag & 0x40 else 2] = f
    print("isolate\tsite\tmapq\tchrom\tpos\tmate_chrom\tmate_pos\tmate_mapq")
    for name, d in recs.items():
        for k, f in d.items():
            if f[2] == "*" or f[5] == "*":
                continue
            ops = [(int(n), o) for n, o in CIG.findall(f[5])]
            pos = int(f[3])
            lc = ops[0][0] if ops[0][1] == "S" else 0
            rc = ops[-1][0] if ops[-1][1] == "S" else 0
            aend = pos + sum(n for n, o in ops if o in "MDN=X") - 1
            ends = []
            if lc >= 12 and TELO.search(f[9][:lc]):
                ends.append(pos)
            if rc >= 12 and TELO.search(f[9][len(f[9]) - rc:]):
                ends.append(aend)
            for e in ends:
                near = [s["site"] for s in sites if s["chrom"] == f[2] and abs(int(s["pos"]) - e) <= 8]
                if near:
                    m = d.get(2 if k == 1 else 1)
                    mc, mp, mq = (m[2], m[3], m[4]) if m and m[2] != "*" else ("*", "0", "0")
                    print(f"{iso}\t{'+'.join(near)}\t{f[4]}\t{f[2]}\t{pos}\t{mc}\t{mp}\t{mq}")


if __name__ == "__main__":
    main()
