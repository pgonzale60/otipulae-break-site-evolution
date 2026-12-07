#!/usr/bin/env python3
"""6a J5: classify CEW1 Illumina read pairs as telomere-healed or remaining from soft-clipped alignments.

Usage:
    samtools view -F 2308 -L windows.bed BAM | cew1_6a_illumina_healed.py contigs.tsv OUT_DIR

contigs.tsv: contig name and length, tab-separated.
Writes OUT_DIR/partition.tsv, healed.names, remaining.names, summary.tsv.

A record is healed when one of its soft clips is telomeric at the clip boundary:
  - the clip is at least MIN_CLIP bp,
  - a (TTAGGC|GCCTAA){3,} run in the clip touches the boundary (within BOUNDARY_SLOP bp of the aligned edge),
  - the first ALIGNED_FLANK aligned bp next to the boundary hold no such run (the reference is not telomeric there),
  - the junction reference coordinate is not within 50 bp of a contig tip (tip-side junctions are germline telomere).
A read pair is healed if either mate is healed; classification keys on the read name.
Reads that lie inside a repeat array and align through it are not clipped and stay remaining. A healed read whose
telomere repeat is present in the reference (aligned, unclipped) also stays remaining: short reads cannot tell it
from an interstitial repeat.
"""
import os
import re
import sys
from collections import Counter

TIP = 50
MIN_CLIP = 18
BOUNDARY_SLOP = 5
ALIGNED_FLANK = 30
MOTIF = re.compile(r"(?:TTAGGC|GCCTAA){3,}")
CIGAR_OP = re.compile(r"(\d+)([MIDNSHP=X])")


def parse_cigar(cigar):
    return [(int(n), op) for n, op in CIGAR_OP.findall(cigar)]


def ref_span(ops):
    return sum(n for n, op in ops if op in "MDN=X")


def left_junction_telomeric(seq, left_clip):
    """Clip is seq[:left_clip]; the junction is at index left_clip. Run must reach the junction from the clip side."""
    if left_clip < MIN_CLIP:
        return False
    clip = seq[:left_clip]
    if not any(m.end() >= left_clip - BOUNDARY_SLOP for m in MOTIF.finditer(clip)):
        return False
    return MOTIF.search(seq[left_clip:left_clip + ALIGNED_FLANK]) is None


def right_junction_telomeric(seq, right_clip):
    """Clip is seq[len-right_clip:]; the junction is at its left edge. Run must start within slop of it."""
    if right_clip < MIN_CLIP:
        return False
    start = len(seq) - right_clip
    clip = seq[start:]
    if not any(m.start() <= BOUNDARY_SLOP for m in MOTIF.finditer(clip)):
        return False
    return MOTIF.search(seq[max(0, start - ALIGNED_FLANK):start]) is None


def classify(seq, ops, pos, contig_len):
    """Return (klass, junction descriptions) for one record."""
    ref_end = pos + ref_span(ops) - 1
    # Leading/trailing hard clips are not stored in SEQ; ignore them when locating the soft clip.
    core = [o for o in ops if o[1] != "H"]
    junctions = []
    klass = "remaining"
    if core and core[0][1] == "S" and left_junction_telomeric(seq, core[0][0]):
        junctions.append(("L", pos))
    if core and len(core) > 1 and core[-1][1] == "S" and right_junction_telomeric(seq, core[-1][0]):
        junctions.append(("R", ref_end))
    descr = []
    for side, coord in junctions:
        descr.append(f"{side}:{coord}")
        if coord - 1 < TIP or contig_len - coord < TIP:
            continue  # contig-tip junction: germline telomere, exempt
        klass = "healed"
    return klass, descr


def main():
    contigs_path, out_dir = sys.argv[1], sys.argv[2]
    contig_len = {}
    with open(contigs_path) as fh:
        for line in fh:
            name, length = line.rstrip("\n").split("\t")
            contig_len[name] = int(length)
    os.makedirs(out_dir, exist_ok=True)

    klass_by_read = {}
    rows = []
    for line in sys.stdin:
        if line.startswith("@"):
            continue
        f = line.rstrip("\n").split("\t")
        qname, flag, rname, pos, cigar, seq = f[0], int(f[1]), f[2], int(f[3]), f[5], f[9]
        if seq == "*" or cigar == "*":
            continue
        ops = parse_cigar(cigar)
        klass, descr = classify(seq, ops, pos, contig_len[rname])
        rows.append((qname, rname, pos, pos + ref_span(ops) - 1, "-" if flag & 16 else "+",
                     ";".join(descr) or "none", klass))
        if klass_by_read.get(qname) != "healed":
            klass_by_read[qname] = klass

    counts = Counter(klass_by_read.values())
    with open(os.path.join(out_dir, "partition.tsv"), "w") as fh:
        fh.write("read\tcontig\tstart\tend\tstrand\tclip_junction_ref_coord\tclass\n")
        for row in rows:
            fh.write("\t".join(map(str, row)) + "\n")
    for klass, fname in (("healed", "healed.names"), ("remaining", "remaining.names")):
        with open(os.path.join(out_dir, fname), "w") as fh:
            for qname in sorted(q for q, k in klass_by_read.items() if (k == "healed") == (klass == "healed")):
                fh.write(qname + "\n")
    with open(os.path.join(out_dir, "summary.tsv"), "w") as fh:
        fh.write("class\treads\n")
        for klass in ("healed", "remaining"):
            fh.write(f"{klass}\t{counts.get(klass, 0)}\n")


if __name__ == "__main__":
    main()
