#!/usr/bin/env python3
"""Check whether both reference anchors have unique remappings to CEW1."""

import argparse
import gzip
import subprocess
from collections import defaultdict
from pathlib import Path

from Bio import SeqIO
from cbm_history_tree import rows, write_table
from cbm_matched_loss_calls import ANCHOR_BP, ANCHOR_MATCH_BP


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for arg in ("catalog", "reference", "out"):
        p.add_argument(f"--{arg}", type=Path, required=True)
    args = p.parse_args()
    with gzip.open(args.reference, "rt") as handle:
        reference = SeqIO.to_dict(SeqIO.parse(handle, "fasta"))
    queries, expected = [], {}
    loci = list(rows(args.catalog))
    for i, row in enumerate(loci):
        chrom = row["chrom"]
        seq = reference[chrom].seq
        lo, hi = int(row["start12"]), int(row["end12"])
        windows = (lo - ANCHOR_BP, lo), (hi, hi + ANCHOR_BP)
        for suffix, (start, end) in zip(("L", "R"), windows, strict=True):
            name = f"{i}{suffix}"
            if 0 <= start and end <= len(seq):
                queries.extend((f">{name}", str(seq[start:end])))
                expected[name] = (chrom, start, end)
    result = subprocess.run(
        ["minimap2", "-t", "4", "-cx", "sr", "--secondary=yes", "-N", "20", "-p", "0.8",
         str(args.reference), "-"], input="\n".join(queries) + "\n", check=True, text=True, stdout=subprocess.PIPE,
    )
    targets = defaultdict(list)
    for line in result.stdout.splitlines():
        f = line.split("\t")
        if int(f[3]) - int(f[2]) >= ANCHOR_MATCH_BP and int(f[9]) * 10 >= int(f[10]) * 9:
            targets[f[0]].append((f[5], int(f[7]), int(f[8]), int(f[11])))
    unique = {}
    for query, (chrom, start, end) in expected.items():
        hits = targets[query]
        if len(hits) == 1:
            target, lo, hi, mapq = hits[0]
            unique[query] = target == chrom and mapq >= 20 and min(hi, end) - max(lo, start) >= ANCHOR_MATCH_BP
    states = [(row["locus"], unique.get(f"{i}L", False), unique.get(f"{i}R", False))
              for i, row in enumerate(loci)]
    write_table(args.out, "locus left_unique right_unique both_unique", [(locus, left, right, left and right)
                for locus, left, right in states])


if __name__ == "__main__":
    main()
