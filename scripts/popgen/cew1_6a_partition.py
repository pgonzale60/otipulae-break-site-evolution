#!/usr/bin/env python3
"""6a J1: partition CEW1 ONT primary alignments into telomere-healed and remaining reads.

Usage:
    samtools view -q 20 -F 2308 -L windows.bed BAM | cew1_6a_partition.py contigs.tsv OUT_DIR

contigs.tsv: contig name and length, tab-separated (from the BAM @SQ lines).
Writes OUT_DIR/partition.tsv, healed.names, remaining.names, summary.tsv.

A read is healed if a (TTAGGC|GCCTAA){3,} run in its stored SEQ overlaps the 50 bp either side of an
ALIGNMENT end (the query position where the aligned part stops, so a soft clip counts from the clip boundary,
not from the read end), and that alignment end is not within 50 bp of a contig tip. The window reaches into the
aligned part because the polished reference can already hold part of a healed junction.
Tip-side junctions are true germline telomeres and count as remaining.
SAM stores SEQ in reference orientation for both strands, so SEQ-left is always reference-left.
The motif is its own reverse-complement pair, so strand does not change the test.
"""
import os
import re
import sys
from collections import Counter

FLANK = 50
MOTIF = re.compile(r"(?:TTAGGC|GCCTAA){3,}")
CIGAR_OP = re.compile(r"(\d+)([MIDNSHP=X])")


def parse_cigar(cigar):
    return [(int(n), op) for n, op in CIGAR_OP.findall(cigar)]


def ref_span(ops):
    return sum(n for n, op in ops if op in "MDN=X")


def junction_sides(seq, ops):
    """Return the subset of ['L', 'R'] whose alignment end has a motif run within FLANK bp, measured on the read.

    Hard clips are not stored in SEQ, so they are ignored. With no soft clip the alignment end is the read end.
    """
    core = [o for o in ops if o[1] != "H"]
    left_clip = core[0][0] if core and core[0][1] == "S" else 0
    right_clip = core[-1][0] if len(core) > 1 and core[-1][1] == "S" else 0
    boundary = {"L": left_clip, "R": len(seq) - right_clip}
    runs = [(m.start(), m.end()) for m in MOTIF.finditer(seq)]
    sides = []
    for side, b in boundary.items():
        if any(end > b - FLANK and start < b + FLANK for start, end in runs):
            sides.append(side)
    return sides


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
        rev = bool(flag & 16)
        ops = parse_cigar(cigar)
        start = pos
        end = pos + ref_span(ops) - 1
        sides = junction_sides(seq, ops) if seq != "*" and cigar != "*" else []

        klass = "remaining"
        junctions = []
        for side in sides:
            ref_coord = start if side == "L" else end
            junctions.append(f"{side}:{ref_coord}")
            ln = contig_len[rname]
            if ref_coord - 1 < FLANK or ln - ref_coord < FLANK:
                continue  # contig-tip junction: germline telomere, exempt
            klass = "healed"

        rows.append((qname, rname, start, end, "-" if rev else "+",
                     ",".join(sides) or "none", ";".join(junctions) or "none", klass))
        # A read keeps the healed class if any primary record is healed.
        if klass_by_read.get(qname) != "healed":
            klass_by_read[qname] = klass

    counts = Counter(klass_by_read.values())
    with open(os.path.join(out_dir, "partition.tsv"), "w") as fh:
        fh.write("read\tcontig\tstart\tend\tstrand\tmotif_sides\tjunction_ref_coord\tclass\n")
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
