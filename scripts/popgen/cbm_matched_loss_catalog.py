#!/usr/bin/env python3
"""Ascertain motif and TE loci independently of variation in the isolate panel."""

import argparse
import csv
import gzip
from collections import defaultdict
from pathlib import Path

from cbm_frame_1p2 import Lifter

NEAR_BP = 10_000
MIN_TE_BP = 150
MAX_TE_BP = 20_000
MOTIF_BP = 33
TE_CLASSES = {"DNA", "LINE", "LTR", "Retroposon", "RC", "SINE", "Unknown"}


def rows(path):
    with path.open() as handle:
        yield from csv.DictReader((row for row in handle if not row.startswith("#")), delimiter="\t")


def lift_to_11(lift, chrom, boundary):
    # Only the few motif coordinates need inverse projection. Check the local
    # register to handle a reference edit at the boundary itself.
    estimate = boundary + boundary - lift(chrom, boundary)
    return min(range(estimate - 16, estimate + 17), key=lambda p: (abs(lift(chrom, p) - boundary), p))


def read_motifs(variants, lift):
    for row in rows(variants):
        end = row["end"]
        chrom = end.split("-")[0]
        m_start = int(row["start1"])
        m_end = m_start + MOTIF_BP
        yield (row["site"], "motif", row["family"], chrom, end,
               lift_to_11(lift, chrom, m_start) - 1, lift_to_11(lift, chrom, m_end) - 1,
               m_start - 1, m_end - 1)


def te_intervals(gff):
    groups = defaultdict(list)
    with gzip.open(gff, "rt") as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            chrom, _, family_class, start, stop, _, strand, _, info = line.rstrip("\n").split("\t")
            attrs = dict(kv.split("=", 1) for kv in info.split(";") if "=" in kv)
            if family_class.split("/")[0] in TE_CLASSES:
                start, stop = int(start) - 1, int(stop)
                group = attrs.get("TEGROUP") or f"{start}-{stop}"
                groups[chrom, strand, family_class, attrs["ID"], group].append((start, stop))
    for (chrom, strand, family_class, family, group), parts in groups.items():
        start = min(a for a, _ in parts)
        stop = max(b for _, b in parts)
        if MIN_TE_BP <= stop - start <= MAX_TE_BP:
            yield chrom, start, stop, family_class, family, strand, group


def compartment(end, start, stop, cut):
    if start < cut < stop:
        return "junction"
    left = end.endswith("-L")
    distal = stop <= cut if left else start >= cut
    return "GRS" if distal else "retained"


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for arg in ("variants", "edits", "grs", "te-gff", "out"):
        p.add_argument(f"--{arg}", type=Path, required=True)
    args = p.parse_args()
    lift = Lifter(args.edits)
    borders = {}
    for raw in args.grs.read_text().splitlines():
        _, start, stop, end = raw.split()[:4]
        borders[end.replace("_", "-")] = int(stop if end.endswith("_L") else start)
    motifs = list(read_motifs(args.variants, lift))
    targets = list(motifs)
    for chrom, lo, hi, family_class, family, strand, group in te_intervals(args.te_gff):
        same_chrom = [r for r in motifs if r[3] == chrom]
        close = min(same_chrom, key=lambda r: max(lo - r[6], r[5] - hi, 0))
        if max(lo - close[6], close[5] - hi, 0) > NEAR_BP:
            continue
        if any(lo < r[6] and r[5] < hi for r in same_chrom):
            continue  # do not count a motif-bearing TE in both groups
        feature = f"{chrom}:{lo + 1}-{hi}:{strand}:{family}:{group}"
        te_class = "unknown_te" if family_class == "Unknown" else "classified_te"
        targets.append((feature, te_class, family_class, chrom, close[4], lo, hi,
                        lift(chrom, lo + 1) - 1, lift(chrom, hi + 1) - 1))
    with args.out.open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow("locus feature_type family_or_class chrom end start11 end11 start12 end12 compartment distance_to_cut".split())
        for row in sorted(targets, key=lambda r: (r[3], r[5], r[6], r[0])):
            cut = borders[row[4]]
            distance = max(cut - row[6], row[5] - cut, 0)
            writer.writerow((*row, compartment(row[4], row[5], row[6], cut), distance))


if __name__ == "__main__":
    main()
