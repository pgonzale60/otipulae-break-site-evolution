#!/usr/bin/env python3
"""Per-position base composition of the 12 CBM training windows, inside and outside the 33-bp motif (#98).

Tests whether the A/T-rich ends of the CBM matrix reflect A/T-rich context: if they did, composition would stay
A/T-rich beyond the motif. Windows are the MEME training windows (51 bp, oriented); each is placed by its best
CBM-matrix hit, and positions are reported relative to the motif (1-33) and the flanks outside it.

Usage: motif_flank_composition.py WINDOWS_FA MEME OUT_TSV
"""
import csv
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cbm_frame_1p2 import W, Scorer  # noqa: E402

BG = {"A": 0.2772, "C": 0.2228, "G": 0.2228, "T": 0.2772}  # genome zero-order background (MEME -bfile)


def main(windows_fa, meme, out):
    seqs = [line.strip().upper() for line in open(windows_fa) if not line.startswith(">")]
    scorer = Scorer(meme)
    hits = {(st, off) for st, off in (scorer.best(s)[1:] for s in seqs)}
    if len(hits) != 1 or next(iter(hits))[0] != "+":
        sys.exit(f"windows do not share one forward-strand motif offset: {hits}")
    off = next(iter(hits))[1]
    bg = np.array([BG[b] for b in "ACGT"])
    with open(out, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["window_pos", "region", "motif_pos", "A", "C", "G", "T", "AT_fraction", "ic_bits"])
        for i in range(len(seqs[0])):
            counts = np.array([sum(s[i] == b for s in seqs) for b in "ACGT"], dtype=float)
            freq = (counts + 0.25) / (counts.sum() + 1)
            ic = float((freq * np.log2(freq / bg)).sum())
            mpos = i - off + 1
            region = "retained_flank" if mpos < 1 else "eliminated_flank" if mpos > W else "motif"
            w.writerow([i + 1, region, mpos if region == "motif" else "", *map(int, counts),
                        f"{(counts[0] + counts[3]) / counts.sum():.3f}", f"{ic:.3f}"])


if __name__ == "__main__":
    main(*sys.argv[1:])
