#!/usr/bin/env python3
"""Annotate the non-site windows listed by cbm_min_substitutions.py with their nearest CEW1 site (#98, pwm_bar).

The 33-mer of each of the 25 sites is its best-scoring window (+-50 bp, both strands) under the given PWM,
written in PWM orientation. Each listed window (listed_windows.tsv, `window_plus` + scoring `strand`) is
oriented the same way and compared with every site 33-mer by Hamming distance; the closest site, its
family and the mismatch count are appended.

Usage: cbm_pwm_bar_nearest.py MEME GENOME_FA SITE_IDS_TSV LISTED_TSV OUT_TSV
"""
import csv
import sys

import numpy as np
from numpy.lib.stride_tricks import sliding_window_view

sys.path.insert(0, __import__("os").path.dirname(__file__))
from cbm_min_substitutions import ALPH, SITE_PAD, encode, read_fasta, read_meme  # noqa: E402

meme, fasta, site_tsv, listed, out = sys.argv[1:]
L = read_meme(meme)
W = L.shape[0]
mats = {"+": L, "-": L[::-1, ::-1].copy()}
comp = str.maketrans("ACGT", "TGCA")
genome = read_fasta(fasta)
sites = []
for s in csv.DictReader(open(site_tsv), delimiter="\t"):
    pos = int(s["pos_nxOscTipu1.2"])
    codes = encode(genome[s["contig"]])
    best = None
    for st in "+-":
        lo, hi = max(0, pos - SITE_PAD), min(len(codes) - W, pos + SITE_PAD)
        win = sliding_window_view(codes, W)[lo:hi + 1]
        sc = mats[st][np.arange(W), np.where(win == 4, 0, win)].sum(1)
        i = int(sc.argmax())
        if best is None or sc[i] > best[0]:
            seq = "".join(ALPH[b] for b in win[i])
            best = (sc[i], seq if st == "+" else seq.translate(comp)[::-1])
    sites.append((s["site_id"], s["family"], best[1]))
rows = list(csv.DictReader(open(listed), delimiter="\t"))
with open(out, "w") as fh:
    cols = list(rows[0]) if rows else []
    fh.write("\t".join(cols + ["nearest_site", "nearest_family", "mismatches_to_site"]) + "\n")
    for r in rows:
        w = r["window_plus"] if r["strand"] == "+" else r["window_plus"].translate(comp)[::-1]
        mm, sid, fam = min((sum(a != b for a, b in zip(w, sq)), sid, fam) for sid, fam, sq in sites)
        fh.write("\t".join(r[c] for c in cols) + f"\t{sid}\t{fam}\t{mm}\n")
