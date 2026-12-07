#!/usr/bin/env python3
"""Leave-one-family-out negatives scan (#98, pwm_bar d).

For each fold of a cbm_pwm_bar_models.py lofo directory (manifest.tsv + <fold>.meme) scores every 33-bp (or
30-bp) window of nxOscTipu1.2 on both strands with the fold's PWM (FIMO log-odds, as cbm_min_substitutions.py),
excluding windows overlapping +-SITE_PAD of any of the 25 CEW1 sites, and reports the best non-site score and
the number of non-site windows (and loci, merged within 50 bp) scoring at or above the held-out family's
weakest allele (the manifest `heldout_min`).

Usage: cbm_pwm_bar_lofo.py LOFO_DIR GENOME_FA SITE_IDS_TSV OUT_TSV
"""
import csv
import sys
from pathlib import Path

import numpy as np
from numpy.lib.stride_tricks import sliding_window_view

sys.path.insert(0, __import__("os").path.dirname(__file__))
from cbm_min_substitutions import CHUNK, MERGE, SITE_PAD, encode, read_fasta, read_meme  # noqa: E402

lofo, fasta, site_tsv, out = sys.argv[1:]
lofo = Path(lofo)
folds = list(csv.DictReader(open(lofo / "manifest.tsv"), delimiter="\t"))
mats = {}
for f in folds:
    L = read_meme(lofo / f"{f['fold']}.meme")
    mats[f["fold"]] = {"+": L, "-": L[::-1, ::-1].copy()}
W = len(next(iter(mats.values()))["+"])
rows = np.arange(W)
genome = read_fasta(fasta)
sites = [(s["contig"], int(s["pos_nxOscTipu1.2"])) for s in csv.DictReader(open(site_tsv), delimiter="\t")]
best = {f: (-np.inf, "", 0, "") for f in mats}
hits = {f: [] for f in mats}                      # (contig, start0, score) at or above the fold's bar
bar = {f["fold"]: float(f["heldout_min"]) for f in folds}
for contig, seq in genome.items():
    codes = encode(seq)
    n = len(codes) - W + 1
    mask = np.zeros(n, dtype=bool)
    for c, pos in sites:
        if c == contig:
            mask[max(0, pos - SITE_PAD - W + 1):max(0, min(n, pos + SITE_PAD + 1))] = True
    for c0 in range(0, n, CHUNK):
        starts = np.arange(c0, min(n, c0 + CHUNK))
        win = sliding_window_view(codes, W)[starts]
        bad = (win == 4).any(1) | mask[starts]
        win = np.where(win == 4, 0, win)
        for f, m in mats.items():
            S = np.maximum(m["+"][rows, win].sum(1), m["-"][rows, win].sum(1))
            S[bad] = -np.inf
            i = int(S.argmax())
            if S[i] > best[f][0]:
                best[f] = (float(S[i]), contig, int(starts[i]) + 1, "")
            idx = np.flatnonzero(S >= bar[f])
            hits[f] += [(contig, int(starts[j]), float(S[j])) for j in idx[:100000]]
    print(contig, file=sys.stderr)
with open(out, "w") as fh:
    fh.write("fold\theldout_min\tn_heldout_alleles\theldout_min_allele_site\tbest_nonsite\tbest_nonsite_locus\tgap\tnonsite_windows_ge_heldout_min\tnonsite_loci_ge_heldout_min\n")
    for f in folds:
        h = sorted(hits[f["fold"]])
        loci, last = 0, None
        for c, s, _ in h:
            if last is None or last[0] != c or s - last[1] > MERGE:
                loci += 1
            last = (c, s)
        b = best[f["fold"]]
        fh.write(f"{f['fold']}\t{f['heldout_min']}\t{f['n_heldout_alleles']}\t{f['heldout_min_allele_site']}\t{b[0]:.2f}\t{b[1]}:{b[2]}\t"
                 f"{float(f['heldout_min']) - b[0]:.2f}\t{len(h)}\t{loci}\n")
