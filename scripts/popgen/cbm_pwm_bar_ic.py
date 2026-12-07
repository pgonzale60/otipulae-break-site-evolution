#!/usr/bin/env python3
"""Per-position information content (bits, against the motif-file background) of MEME PWMs (#98, pwm_bar).
Usage: cbm_pwm_bar_ic.py OUT_TSV NAME=MEME [NAME=MEME ...]   (raw MEME probabilities, no pseudocount)"""
import sys

import numpy as np

sys.path.insert(0, __import__("os").path.dirname(__file__))


def read(path):
    lines = open(path).read().splitlines()
    bg = None
    for i, l in enumerate(lines):
        if l.startswith("Background letter frequencies"):
            f = lines[i + 1].split()
            bg = np.array([float(f[f.index(a) + 1]) for a in "ACGT"])
        if l.startswith("letter-probability matrix"):
            w = int(l.split("w=")[1].split()[0])
            return np.array([list(map(float, lines[j].split())) for j in range(i + 1, i + 1 + w)]), bg


cols = {}
for a in sys.argv[2:]:
    name, path = a.split("=")
    p, bg = read(path)
    with np.errstate(divide="ignore", invalid="ignore"):
        cols[name] = np.nansum(np.where(p > 0, p * np.log2(p / bg), 0), axis=1)
with open(sys.argv[1], "w") as fh:
    fh.write("position\t" + "\t".join(cols) + "\n")
    for i in range(len(next(iter(cols.values())))):
        fh.write(f"{i + 1}\t" + "\t".join(f"{c[i]:.3f}" for c in cols.values()) + "\n")
    fh.write("total\t" + "\t".join(f"{c.sum():.2f}" for c in cols.values()) + "\n")
    fh.write("pos1-3\t" + "\t".join(f"{c[:3].sum():.3f}" for c in cols.values()) + "\n")
    fh.write("pos31-33\t" + "\t".join(f"{c[30:].sum():.3f}" for c in cols.values()) + "\n")
