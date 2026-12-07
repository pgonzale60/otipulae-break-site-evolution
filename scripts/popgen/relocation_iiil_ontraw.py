#!/usr/bin/env python3
"""#98 III-L round 3 (Farm22): raw ONT reads (all reads, not only those mapped to the assembly) around the B/C healed junction.

Usage: relocation_iiil_ontraw.py ISOLATE TARGETS_FA OUTPREFIX < SAM     (minimap2 -ax map-ont -N 30 of the raw reads to TARGETS_FA)
TARGETS_FA: WIN_<isolate>_q<P>_jidx<J> (assembly end contig +-400 bp around the healed junction P; J = 0-based index of the first retained base) and
DIST_<site> (3 kb of CEW1 sequence distal of each FAM03 site). Reads aligned to the window are classed (retained side = ref index >= J):
  across    unclipped alignment covering J-200 .. J+200 (a germline molecule carrying the assembly's distal half beside the retained half)
  healed    alignment starts within 30 bp of J, leading clip >= 30 bp with >= 2 TTAGGC/GCCTAA units (somatic telomere-healed molecule)
  copy_<s>  alignment starts within 30 bp of J, leading clip >= 200 bp, no telomere, >= 25% of its 12-mers in the CEW1 distal window of FAM03 site s
            (a FAM03 copy's retained half with that copy's own distal sequence)
  other     alignment starts within 30 bp of J with a clip >= 200 bp matching neither (unknown distal sequence)
  short     alignment starts within 30 bp of J, clip < 200 bp and not telomeric
  distal    reads aligned to the distal side only (end within 30 bp of J, trailing clip >= 30 bp) are tallied with the same clip classes
Stdlib only.
"""
import re
import sys
from collections import Counter

TELO = re.compile(r"(TTAGGC){2}|(GCCTAA){2}")
CIG = re.compile(r"(\d+)([MIDNSHP=X])")
COMP = str.maketrans("ACGTacgtNn", "TGCAtgcaNn")
K = 12


def rc(s):
    return s.translate(COMP)[::-1]


def kset(s):
    s = s.upper()
    return {s[i:i + K] for i in range(len(s) - K + 1)} | {rc(s)[i:i + K] for i in range(len(s) - K + 1)}


def classify_clip(clip, dist):
    if len(clip) >= 30 and TELO.search(clip):
        return "healed"
    if len(clip) < 200:
        return "short"
    ks = kset(clip[-600:]) if len(clip) > 600 else kset(clip)
    n = max(1, len(clip[-600:]) - K + 1)
    best = max(((len(ks & v) / (2 * n) * 2 if False else len(ks & v) / (2 * n), s) for s, v in dist.items()), default=(0, ""))
    return f"copy_{best[1]}" if best[0] >= 0.25 else "other"


def main():
    iso, tfa, out = sys.argv[1:4]
    seqs, name = {}, None
    for line in open(tfa):
        if line.startswith(">"):
            name = line[1:].strip()
            seqs[name] = []
        else:
            seqs[name].append(line.strip())
    seqs = {k: "".join(v) for k, v in seqs.items()}
    (wn,) = [n for n in seqs if n.startswith(f"WIN_{iso}_")]
    J = int(re.search(r"jidx(\d+)", wn).group(1))
    dist = {n[5:]: kset(s) for n, s in seqs.items() if n.startswith("DIST_")}
    seen = {}
    prio = {"across": 0, "healed": 1}
    for line in sys.stdin:
        if line.startswith("@"):
            continue
        f = line.rstrip("\n").split("\t")
        flag, ref, pos, cigar, seq = int(f[1]), f[2], int(f[3]) - 1, f[5], f[9]
        if ref != wn or flag & 0x104 or cigar == "*" or seq == "*":
            continue
        ops = [(int(n), o) for n, o in CIG.findall(cigar)]
        lc = ops[0][0] if ops[0][1] == "S" else 0
        rcl = ops[-1][0] if ops[-1][1] == "S" else 0
        aend = pos + sum(n for n, o in ops if o in "MDN=X")
        cls = None
        if pos <= J - 200 and aend >= J + 200:
            cls = "across"
        elif abs(pos - J) <= 30 and lc >= 1:
            cls = "retained_side_" + classify_clip(seq[:lc], dist)
        elif abs(pos - J) <= 30:
            cls = "retained_side_noclip"
        elif abs(aend - J) <= 30 and rcl >= 30:
            cls = "distal_side_" + classify_clip(seq[len(seq) - rcl:], dist)
        if cls:
            old = seen.get(f[0])
            if old is None or (cls == "across"):
                seen[f[0]] = cls
    cnt = Counter(seen.values())
    with open(out + ".counts.tsv", "w") as fh:
        fh.write("isolate\tclass\tn_reads\n")
        for c, n in sorted(cnt.items()):
            fh.write(f"{iso}\t{c}\t{n}\n")
    with open(out + ".reads.tsv", "w") as fh:
        for r, c in seen.items():
            fh.write(f"{r}\t{c}\n")


if __name__ == "__main__":
    main()
