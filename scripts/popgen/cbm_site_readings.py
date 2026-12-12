#!/usr/bin/env python3
"""Both readings of each CBM and flank identity within orientation lineages.

The CBM core is close to a palindrome, so every site can be read on both strands; the two best 33-bp readings are
offset by 4 bp (the retained-side extension). Scores use the scorer of cbm_min_substitutions.py (FIMO log-odds).

Outputs (OUT_DIR):
  readings.tsv          per site: best score in the standard reading (extension on the centromere side) and in the
                        inverted reading, and their difference
  lineage_identity.tsv  telomere-relative flank identity (difflib matching fraction, +-150 and +-500 bp around the
                        site position) for each pair within the lineages in LINEAGES

Usage: cbm_site_readings.py MEME GENOME_FA SITE_IDS_TSV OUT_DIR
"""
import csv
import difflib
import itertools
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from cbm_min_substitutions import SITE_PAD, read_fasta, read_meme  # noqa: E402

LINEAGES = {
    "FAM03": ["I-L.3", "III-R.2", "V-R.2", "X-L.2", "X-L.3", "X-R.2"],
    "FAM10": ["IV-L.3", "V-L.2", "V-L.4"],
    "FAM06_outer": ["II-R.2", "IV-L.2"],
    "FAM02 (I-L.2 with boundary X-L.1)": ["I-L.2", "X-L.1"],
    "FAM12 (V-L.3 with boundary V-L.1)": ["V-L.3", "V-L.1"],
    "FAM06 (II-R.2 with boundary II-R.1)": ["II-R.2", "II-R.1"],
}
IDX = {"A": 0, "C": 1, "G": 2, "T": 3}
COMP = str.maketrans("ACGT", "TGCA")


def rc(s):
    return s.translate(COMP)[::-1]


def main(meme, fasta, site_tsv, out_dir):
    L = np.asarray(read_meme(meme), dtype=np.float64)
    w = L.shape[0]
    seqs = read_fasta(fasta)
    sites = {r["site_id"]: r for r in csv.DictReader(open(site_tsv), delimiter="\t")}
    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)

    def score(k):
        return float(sum(L[j][IDX[c]] if c in IDX else -1e9 for j, c in enumerate(k)))

    def readings(span):  # (+ strand reading at span[0:33], - strand reading at span[4:37])
        return score(span[:w]), score(rc(span[4:w + 4]))

    def best_span(sid):
        r = sites[sid]
        p, s = int(r["pos_nxOscTipu1.2"]), seqs[r["contig"]]
        starts = range(p - 1 - SITE_PAD, p - 1 + SITE_PAD - w)
        return max((s[i:i + w + 4] for i in starts), key=lambda x: max(readings(x)))

    def telomere_left(sid, flank):
        r = sites[sid]
        p, s = int(r["pos_nxOscTipu1.2"]), seqs[r["contig"]]
        x = s[p - 1 - flank:p - 1 + flank]
        return x if r["end"].endswith("L") else rc(x)

    with open(out / "readings.tsv", "w") as fh:
        fh.write("site_id\tend\tfamily\tcanonical\tstandard_reading\tinverted_reading\tdifference\n")
        for sid, r in sites.items():
            plus, minus = readings(best_span(sid))
            std, inv = (minus, plus) if r["end"].endswith("L") else (plus, minus)
            fh.write(f"{sid}\t{r['end']}\t{r['family']}\t{r['canonical']}\t{std:.2f}\t{inv:.2f}\t{std - inv:.2f}\n")

    def ident(x, y):
        mb = difflib.SequenceMatcher(None, x, y, autojunk=False).get_matching_blocks()
        return sum(blk.size for blk in mb) / max(len(x), len(y))

    with open(out / "lineage_identity.tsv", "w") as fh:
        fh.write("lineage\tsite_1\tsite_2\tidentity_150\tidentity_500\n")
        for lin, members in LINEAGES.items():
            for x, y in itertools.combinations(members, 2):
                fh.write(f"{lin}\t{x}\t{y}\t{ident(telomere_left(x, 150), telomere_left(y, 150)):.3f}\t"
                         f"{ident(telomere_left(x, 500), telomere_left(y, 500)):.3f}\n")


if __name__ == "__main__":
    main(*sys.argv[1:5])
