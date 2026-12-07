#!/usr/bin/env python3
"""
Compute terminal telomeric repeat lengths and conservative non-telomeric GRS
lengths for the 12 chromosome ends of CEW1 (nxOscTipu1.1).
"""

import argparse
import csv
import gzip
import re
from pathlib import Path


def read_fasta_lengths_and_ends(fa_gz: Path, bed_rows: list[tuple[str, int, int, str]]):
    seqs = {}
    cur = None
    buf = []
    with gzip.open(fa_gz, "rt") as f:
        for line in f:
            if line.startswith(">"):
                if cur is not None:
                    seqs[cur] = "".join(buf)
                cur = line[1:].strip().split()[0]
                buf = []
            else:
                buf.append(line.strip())
        if cur is not None:
            seqs[cur] = "".join(buf)

    total_bp = sum(len(s) for s in seqs.values())
    rows = []
    for chrom, s, e, name in bed_rows:
        sub = seqs[chrom][s:e].upper()
        pos = 0
        if s == 0:
            for m in re.finditer(r"(?:TTAGGC|GCCTAA)+", sub):
                if m.start() <= pos + 18:
                    pos = m.end()
                else:
                    break
        else:
            rsub = sub[::-1]
            for m in re.finditer(r"(?:CGGATT|AATCCG)+", rsub):
                if m.start() <= pos + 18:
                    pos = m.end()
                else:
                    break
        grs_bp = len(sub)
        non_telo_bp = grs_bp - pos
        rows.append((name.replace("_", "-"), chrom, s, e, grs_bp, pos, non_telo_bp, round(pos / grs_bp, 4)))
    return total_bp, rows


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fasta", type=Path, required=True)
    parser.add_argument("--bed", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()

    bed_rows = []
    with open(args.bed) as f:
        for line in f:
            if line.strip():
                c, s, e, name = line.strip().split()[:4]
                bed_rows.append((c, int(s), int(e), name))

    total_bp, rows = read_fasta_lengths_and_ends(args.fasta, bed_rows)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    with open(args.out, "w", newline="") as out:
        w = csv.writer(out, delimiter="\t")
        w.writerow(["end", "chrom", "start_0", "end_0", "grs_bp", "telo_bp", "non_telo_bp", "telo_frac", "assembly_bp"])
        for r in rows:
            w.writerow([*r, total_bp])
        tot_grs = sum(r[4] for r in rows)
        tot_telo = sum(r[5] for r in rows)
        tot_non = sum(r[6] for r in rows)
        w.writerow(["TOTAL", "all", 0, 0, tot_grs, tot_telo, tot_non, round(tot_telo / tot_grs, 4), total_bp])


if __name__ == "__main__":
    main()
