#!/usr/bin/env python3
"""Orientation of the CBM at each of the 25 CEW1 break sites relative to its chromosome end.

The 33-bp CBM is asymmetric: positions 1-4 are an A/T-rich extension that the 12 retention boundaries keep on
the retained side (the matrix was fitted to windows oriented retained -> eliminated). Each site is rescored with
the scorer of cbm_min_substitutions.py (FIMO log-odds, best window within +-SITE_PAD bp, both strands). On a left
end (telomere at low coordinates) a CBM read retained -> eliminated lies on the minus strand; on a right end, on the
plus strand. `standard` = that strand (extension on the centromere side); `inverted` = the opposite (extension
facing the telomere).

Usage: cbm_site_orientation.py MEME GENOME_FA SITE_IDS_TSV OUT_TSV
"""
import csv
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from cbm_min_substitutions import SITE_PAD, encode, read_fasta, read_meme  # noqa: E402

REVCOMP = np.array([3, 2, 1, 0, 4], dtype=np.int8)  # A C G T N -> T G C A N


def best_hit(L, seq_codes):
    """Best (score, strand, 0-based start) of the motif over a short encoded sequence, both strands."""
    w = L.shape[0]
    Lp = np.vstack([L.T, np.full(w, -1e9)])  # row 4 = N
    best = (-np.inf, None, None)
    for start in range(len(seq_codes) - w + 1):
        win = seq_codes[start:start + w]
        for strand, codes in (("+", win), ("-", REVCOMP[win][::-1])):
            s = Lp[codes, np.arange(w)].sum()
            if s > best[0]:
                best = (s, strand, start)
    return best


def main(meme, fasta, site_tsv, out_tsv):
    L = np.asarray(read_meme(meme), dtype=np.float64)
    seqs = read_fasta(fasta)
    rows = list(csv.DictReader(open(site_tsv), delimiter="\t"))
    with open(out_tsv, "w") as fh:
        fh.write("site_id\tend\tfamily\tcanonical\tscore\tstrand\tstandard_strand\torientation\n")
        for r in rows:
            pos = int(r["pos_nxOscTipu1.2"])
            lo = max(0, pos - 1 - SITE_PAD)
            score, strand, _ = best_hit(L, encode(seqs[r["contig"]][lo:pos - 1 + SITE_PAD]))
            standard = "-" if r["end"].endswith("L") else "+"
            fh.write(f"{r['site_id']}\t{r['end']}\t{r['family']}\t{r['canonical']}\t{score:.2f}\t{strand}\t"
                     f"{standard}\t{'standard' if strand == standard else 'inverted'}\n")


if __name__ == "__main__":
    main(*sys.argv[1:5])
