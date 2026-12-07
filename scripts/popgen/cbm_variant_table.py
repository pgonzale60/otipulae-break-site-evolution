#!/usr/bin/env python3
"""CBM variant table for the 25 CEW1 sites on nxOscTipu1.2 (Hamilton et al. 2016 Table 2 analogue, #98).

Each site: the best-scoring 33-mer under the 1.2 PWM within +-50 bp of its position, both strands, reported on the
motif strand. Consensus: per-column majority over the distinct site sequences (identical copies count once); tied
columns are written as IUPAC codes and either base counts as a match. `subs` lists substitutions to that consensus.

Usage: cbm_variant_table.py MEME GENOME_FA SITE_IDS_TSV > variant_table.tsv
"""
import csv
import re
import sys
from collections import Counter

import numpy as np

A = "ACGT"
RC = str.maketrans("ACGT", "TGCA")
IUPAC = {frozenset(v): k for k, v in dict(A="A", C="C", G="G", T="T", R="AG", Y="CT", S="CG", W="AT", K="GT",
                                          M="AC", B="CGT", D="AGT", H="ACT", V="ACG", N="ACGT").items()}
PAD = 50


def read_meme(path):
    lines = open(path).read().splitlines()
    for i, line in enumerate(lines):
        if line.startswith("Background letter"):
            f = lines[i + 1].split()
            bg = np.array([float(f[f.index(a) + 1]) for a in A])
        if line.startswith("letter-probability"):
            n = float(re.search(r"nsites=\s*(\S+)", line).group(1))
            w = int(re.search(r"w=\s*(\d+)", line).group(1))
            p = np.array([list(map(float, lines[j].split())) for j in range(i + 1, i + 1 + w)])
            break
    p = (p * n + 0.1 * bg) / (n + 0.1)
    return np.log2(p / bg)


def read_fasta(path):
    seqs, name, buf = {}, None, []
    for line in open(path):
        if line.startswith(">"):
            if name:
                seqs[name] = "".join(buf).upper()
            name, buf = line[1:].split()[0], []
        else:
            buf.append(line.strip())
    seqs[name] = "".join(buf).upper()
    return seqs


def main(meme, fasta, site_tsv):
    lo = read_meme(meme)
    w = lo.shape[0]
    genome = read_fasta(fasta)

    def score(k):
        return sum(lo[i, A.index(c)] for i, c in enumerate(k)) if set(k) <= set(A) else float("-inf")

    rows = []
    for s in csv.DictReader(open(site_tsv), delimiter="\t"):
        pos, g, best = int(s["pos_nxOscTipu1.2"]), genome[s["contig"]], None
        for st in range(pos - PAD, pos + PAD + 1):
            k = g[st:st + w]
            for strand, kk in (("+", k), ("-", k.translate(RC)[::-1])):
                v = score(kk)
                if best is None or v > best[0]:
                    best = (v, strand, st + 1, kk)
        rows.append((s, *best))
    distinct = sorted({r[4] for r in rows})
    cons, ok = [], []
    for i in range(w):
        c = Counter(x[i] for x in distinct).most_common()
        top = {b for b, n in c if n == c[0][1]}
        cons.append(IUPAC[frozenset(top)])
        ok.append(top)
    print(f"#consensus_distinct\t{''.join(cons)}\tn_distinct={len(distinct)}")
    print("#invariant_positions\t" + ",".join(str(i + 1) for i in range(w) if len({x[i] for x in distinct}) == 1))
    print("site\tend\tcanonical\tfamily\tstrand\tstart1\tscore\tseq\tn_subs\tsubs")
    for s, v, strand, p, k in rows:
        subs = [f"{i + 1}{c}" for i, c in enumerate(k) if c not in ok[i]]
        print("\t".join([s["site_id"], s["end"], s["canonical"], s["family"], strand, str(p), f"{v:.2f}", k,
                         str(len(subs)), ",".join(subs)]))


if __name__ == "__main__":
    if len(sys.argv) != 4:
        sys.exit(__doc__)
    main(*sys.argv[1:])
