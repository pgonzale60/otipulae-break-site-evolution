#!/usr/bin/env python3
"""#98 III-L round 4 (Farm22): telomere-healed Illumina reads at the III-L collinear start (III:16,944 on nxOscTipu1.2; window III:16300-17600).

Usage: relocation_iiil_ju1094.py ISOLATE < SAM      (reads pulled by BBDuk on the window, minimap2 -ax sr to ju1094_window.fa)
Prints one row per alignment with a >=12 bp LEFT (distal) soft clip holding >=2 TTAGGC/GCCTAA units: read, MAPQ, aligned start/end on III (1-based),
junction (first aligned base), clip length, number of non-telomeric bases between the last telomere unit and the aligned CEW1 base (the "insert"),
the insert, and the clip in window-forward orientation. Stdlib only.
"""
import re
import sys

TELO = re.compile(r"(?:TTAGGC|GCCTAA){2,}")
CIG = re.compile(r"(\d+)([MIDNSHP=X])")
OFF = 16299


def main():
    iso = sys.argv[1]
    print("isolate\tread\tmapq\taln_start\taln_end\tjunction\tclip_len\tinsert_bp\tinsert_seq\tclip_window_forward")
    for line in sys.stdin:
        if line.startswith("@"):
            continue
        f = line.rstrip("\n").split("\t")
        flag, pos, mapq, cg, seq = int(f[1]), int(f[3]), int(f[4]), f[5], f[9]
        if flag & 0x904 or cg == "*":
            continue
        ops = [(int(n), o) for n, o in CIG.findall(cg)]
        lc = ops[0][0] if ops[0][1] == "S" else 0
        if lc < 12:
            continue
        clip = seq[:lc]
        ms = list(TELO.finditer(clip))
        if not ms:
            continue
        last = ms[-1].end()
        aend = pos + sum(n for n, o in ops if o in "MDN=X") - 1
        print(f"{iso}\t{f[0]}\t{mapq}\t{pos + OFF}\t{aend + OFF}\t{pos + OFF}\t{lc}\t{lc - last}\t{clip[last:]}\t{clip}")


if __name__ == "__main__":
    main()
