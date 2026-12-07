#!/usr/bin/env python3
"""#98 III-L type A/B/C junction consensus from Illumina reads (Farm22 step).

Usage: relocation_iiil_consensus.py ISOLATE WINDOWS_FA OUTPREFIX      (SAM on stdin: minimap2 -ax sr of the pulled reads to WINDOWS_FA)
WINDOWS_FA holds WIN_<isolate>_q<P>_pm400 (assembly end contig, oriented, P = healed junction, 1-based first retained base; window start
= max(0, P-1-400)) and CEW1_<site> windows. Only alignments to WIN_<isolate>_* (primary, MAPQ>=10) are used.
Writes OUTPREFIX.pileup.tsv  per window position: ref base, base counts (ACGT) for three read classes
         all     every aligned base
         across  reads aligned without soft clip over junction -10..+10 (germline configuration: both halves)
         healed  reads with a >=12 bp soft clip holding >=2 telomere units on the low-coordinate (distal) side, aligned part = retained half
       OUTPREFIX.junctions.tsv  counts of telomere-clipped alignment ends per window position and side
Stdlib only.
"""
import re
import sys
from collections import Counter, defaultdict

TELO = re.compile(r"(TTAGGC){2}|(GCCTAA){2}")
CIG = re.compile(r"(\d+)([MIDNSHP=X])")


def main():
    iso, wfa, out = sys.argv[1:4]
    win = {}
    for line in open(wfa):
        if line.startswith(">"):
            n = line[1:].strip()
            if n.startswith(f"WIN_{iso}_"):
                m = re.match(r"WIN_.*_q(\d+)_pm400", n)
                p = int(m.group(1))
                start0 = max(0, p - 1 - 400)
                win[n] = (p, start0, p - 1 - start0, [])
        elif win and list(win)[-1] and line.strip() and not line.startswith(">"):
            pass
    name = None
    seqs = {}
    for line in open(wfa):
        if line.startswith(">"):
            name = line[1:].strip()
            seqs[name] = []
        else:
            seqs[name].append(line.strip())
    seqs = {k: "".join(v) for k, v in seqs.items()}
    (wname,) = [n for n in win]
    p, start0, jidx, _ = win[wname]
    L = len(seqs[wname])
    cls = {c: [Counter() for _ in range(L)] for c in ("all", "across", "healed")}
    jun = Counter()
    nread = Counter()
    for line in sys.stdin:
        if line.startswith("@"):
            continue
        f = line.rstrip("\n").split("\t")
        flag, ref, pos, mapq, cigar, seq = int(f[1]), f[2], int(f[3]) - 1, int(f[4]), f[5], f[9]
        if ref != wname or flag & 0x904 or mapq < 10 or cigar == "*":
            continue
        ops = [(int(n), o) for n, o in CIG.findall(cigar)]
        lc = ops[0][0] if ops[0][1] == "S" else 0
        rc = ops[-1][0] if ops[-1][1] == "S" else 0
        cells = []  # (refpos, base)
        q, r = 0, pos
        for n, o in ops:
            if o in "M=X":
                for k in range(n):
                    cells.append((r + k, seq[q + k]))
                q += n
                r += n
            elif o in "IS":
                q += n
            elif o in "DN":
                r += n
        aend = r
        healed_left = lc >= 12 and TELO.search(seq[:lc]) is not None
        healed_right = rc >= 12 and TELO.search(seq[len(seq) - rc:]) is not None
        if healed_left:
            jun[(pos, "distal_clip")] += 1
        if healed_right:
            jun[(aend, "proximal_clip")] += 1
        across = lc == 0 and rc == 0 and pos <= jidx - 10 and aend >= jidx + 10
        nread["all"] += 1
        nread["across"] += across
        nread["healed"] += healed_left
        for rp, b in cells:
            if b not in "ACGT":
                continue
            cls["all"][rp][b] += 1
            if across:
                cls["across"][rp][b] += 1
            if healed_left:
                cls["healed"][rp][b] += 1
    with open(out + ".pileup.tsv", "w") as fh:
        fh.write("window\tpos0\tref\t" + "\t".join(f"{c}_{b}" for c in cls for b in "ACGT") + "\n")
        for i in range(L):
            fh.write(f"{wname}\t{i}\t{seqs[wname][i]}\t" + "\t".join(str(cls[c][i][b]) for c in cls for b in "ACGT") + "\n")
    with open(out + ".junctions.tsv", "w") as fh:
        fh.write("window\tjunction_idx\tpos0\tside\tn_reads\n")
        fh.write(f"{wname}\t{jidx}\t-\tN_all_across_healed\t{nread['all']},{nread['across']},{nread['healed']}\n")
        for (pp, side), n in sorted(jun.items()):
            if n >= 2:
                fh.write(f"{wname}\t{jidx}\t{pp}\t{side}\t{n}\n")


if __name__ == "__main__":
    main()
