#!/usr/bin/env python3
"""Genotype physical losses in reference-mapped ONT reads from SAM on stdin."""

import argparse
import bisect
import csv
import re
import sys
import zlib
from collections import Counter, defaultdict

ANCHOR_BP = 100
ANCHOR_MATCH_BP = 85
MIN_DELETION_BP = 50
TELOMERE_BUFFER_BP = 250
CIGAR = re.compile(r"(\d+)([MIDNSHP=X])")
TELOMERE = re.compile(r"(?:TTAGGC){2}|(?:GCCTAA){2}")
MODES = (
    ("primary", 20, 100, 3),
    ("mq30", 30, 100, 3),
    ("mq20_two", 20, 100, 2),
    ("half", 20, 50, 3),
    ("quarter", 20, 25, 3),
)


def interval_coverage(blocks, start, end):
    return sum(max(0, min(end, hi) - max(start, lo)) for lo, hi in blocks if lo < end and hi > start)


def anchored(blocks, start, end):
    return (interval_coverage(blocks, start - ANCHOR_BP, start) >= ANCHOR_MATCH_BP
            and interval_coverage(blocks, end, end + ANCHOR_BP) >= ANCHOR_MATCH_BP)


def classify_read(start, end, read_start, read_end, blocks, gaps, tel_left, tel_right):
    """Vote only with two anchors on the same primary alignment."""
    for lo, hi in gaps:
        if lo <= start and end <= hi:
            if ((tel_left and lo - read_start < TELOMERE_BUFFER_BP)
                    or (tel_right and read_end - hi < TELOMERE_BUFFER_BP)):
                return "unresolved", None
            if anchored(blocks, lo, hi):
                return "deleted", (lo, hi)
    if ((tel_left and start - read_start < TELOMERE_BUFFER_BP)
            or (tel_right and read_end - end < TELOMERE_BUFFER_BP)):
        return "unresolved", None
    if anchored(blocks, start, end) and interval_coverage(blocks, start, end) * 10 >= (end - start) * 9:
        return "intact", None
    return "unresolved", None


def vote_state(counts, minimum):
    intact, deleted = counts["intact"], counts["deleted"]
    if intact and deleted:
        return "mixed" if min(intact, deleted) >= 2 else "discordant"
    if intact >= minimum:
        return "intact"
    if deleted >= minimum:
        return "deleted"
    return "unresolved"


def count_alleles(by_chrom, stream):
    tally = defaultdict(Counter)
    breakpoints = defaultdict(Counter)
    starts = {c: [r[0] for r in entries] for c, entries in by_chrom.items()}
    for line in stream:
        if line.startswith("@"):
            continue
        fields = line.split("\t", 11)
        read, flag, chrom, sampos, sammapq, cigar = fields[:6]
        if int(flag) & 0xF04 or chrom not in by_chrom or int(sammapq) < 20 or cigar == "*":
            continue
        read_start = pos = int(sampos) - 1
        ops = [(int(n), op) for n, op in CIGAR.findall(cigar)]
        seq = fields[9]
        tel_left = ops[0][1] == "S" and bool(TELOMERE.search(seq[:ops[0][0]]))
        tel_right = ops[-1][1] == "S" and bool(TELOMERE.search(seq[-ops[-1][0]:]))
        blocks, gaps = [], []
        for length, op in ops:
            if op in "M=X":
                blocks.append((pos, pos + length))
            if op == "D" and length >= MIN_DELETION_BP:
                gaps.append((pos, pos + length))
            if op in "M=XDN":
                pos += length
        i = bisect.bisect_left(starts[chrom], read_start + ANCHOR_BP)
        j = bisect.bisect_left(starts[chrom], pos - ANCHOR_BP)
        if i >= j:
            continue
        rank = zlib.crc32(read.encode()) % 100
        modes = [mode for mode, mapq, percent, _ in MODES if int(sammapq) >= mapq and rank < percent]
        for start, end, locus in by_chrom[chrom][i:j]:
            if end + ANCHOR_BP > pos:
                continue
            state, gap = classify_read(start, end, read_start, pos, blocks, gaps, tel_left, tel_right)
            for mode in modes:
                tally[locus, mode][state] += 1
                if gap:
                    breakpoints[locus, mode][gap] += 1
    return tally, breakpoints


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("catalog")
    p.add_argument("isolate")
    p.add_argument("frame", choices=("11", "12"))
    args = p.parse_args()
    by_chrom = defaultdict(list)
    with open(args.catalog) as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            lo, hi = (int(row[col + args.frame]) for col in ("start", "end"))
            by_chrom[row["chrom"]].append((lo, hi, row["locus"]))
    for entries in by_chrom.values():
        entries.sort()
    tally, breakpoints = count_alleles(by_chrom, sys.stdin)
    writer = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    writer.writerow("isolate locus mode state intact_reads deletion_reads other_spans deletion_intervals".split())
    for entries in by_chrom.values():
        for _, _, locus in entries:
            for mode, _, _, minimum in MODES:
                counts = tally[locus, mode]
                gaps = breakpoints[locus, mode].most_common()
                deletion_intervals = ";".join(f"{lo + 1}-{hi}:{count}" for (lo, hi), count in gaps)
                writer.writerow((args.isolate, locus, mode, vote_state(counts, minimum), counts["intact"],
                                 counts["deleted"], counts["unresolved"], deletion_intervals))


if __name__ == "__main__":
    main()
