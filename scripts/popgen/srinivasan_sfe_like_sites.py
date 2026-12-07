#!/usr/bin/env python3
"""Score SFE sequences of Srinivasan et al. (2026) with the CBM PWM (#98).

Subcommands:
  locate GENOME OUT        exact matches of each Fig. 6A sequence (both strands) in GENOME (.fa or .fa.gz), +-60 bp context
  score LOCATED OUT        best 33-bp CBM score in each context and fewest substitutions to 28.06 and 24.21 bits
  consensus ALLELES OUT    the functional 29-bp SFE consensus (their Fig. 1B), placed as in the chrII-L replacement:
                           CBM matrix positions 1-4 from the native CEW1 II-L.1 33-mer (retained-side flank),
                           positions 5-33 = consensus; ALLELES = pwm_bar/b2/functional_alleles.tsv

`locate` needs only the standard library (run on Farm22); `score` and `consensus` import the scorer of cbm_frame_1p2.py.
Fig. 6A sequences transcribed from the figure (29-bp alignment, gap removed; chrII-fimo has 30 bp).
Matrix positions 5-33 align to SFE positions 1-29 (GGGC 14-17 = 10-13; GCC 21-23 = 17-19).
"""
import csv
import gzip
import os
import sys

SEQS = {
    "chrV_fimo1": "AGGTGGTCGAGGCCTTGCCACTACCATAA",
    "chrV_fimo2": "ATTGGCCCACGGCGTGGCCTATTCCTAAA",
    "chrV_fimo3": "TGGCGGCATCGGCTCGGCCCGTTCCTCCT",
    "chrII_fimo": "TTTGGGAGCCGGCAGGGGCCGTGGCCAGAG",
}
SFE_CONSENSUS = "TTTAGGTTTGGGCTTAGCCAAAGCCCAAA"  # Srinivasan et al. 2026 Fig. 1B (3-bp spacer)
FLANK = 60
THRESHOLDS = (28.06, 24.21)  # weakest CEW1 site; lowest allele shown to break (min_substitutions/thresholds.tsv, §2)
MEME = "configs/motifs/nxOscTipu1.2.cbm_hit_r25.meme"


def read_fasta(path):
    opener = gzip.open if path.endswith(".gz") else open
    name, buf = None, []
    with opener(path, "rt") as fh:
        for line in fh:
            if line.startswith(">"):
                if name:
                    yield name, "".join(buf)
                name, buf = line[1:].split()[0], []
            else:
                buf.append(line.strip().upper())
    if name:
        yield name, "".join(buf)


def revcomp(s):
    return s[::-1].translate(str.maketrans("ACGT", "TGCA"))


def locate(genome, out):
    with open(out, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["name", "contig", "pos_1based", "strand", "context"])
        for contig, seq in read_fasta(genome):
            for name, q in SEQS.items():
                for strand, probe in (("+", q), ("-", revcomp(q))):
                    i = seq.find(probe)
                    while i >= 0:
                        w.writerow([name, contig, i + 1, strand, seq[max(0, i - FLANK):i + len(q) + FLANK]])
                        i = seq.find(probe, i + 1)


def score(located, out):
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    from cbm_frame_1p2 import Scorer

    scorer = Scorer(MEME)
    with open(located) as fh, open(out, "w", newline="") as oh:
        w = csv.writer(oh, delimiter="\t")
        w.writerow(["name", "contig", "pos_1based", "best_score", "best_strand", "k_to_28.06", "k_to_24.21"])
        for r in csv.DictReader(fh, delimiter="\t"):
            best, strand, _ = scorer.best(r["context"])
            w.writerow([r["name"], r["contig"], r["pos_1based"], f"{best:.2f}", strand,
                        *(scorer.kmin_seq(r["context"], t) for t in THRESHOLDS)])


def consensus(alleles, out):
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    from cbm_frame_1p2 import Scorer

    scorer = Scorer(MEME)
    native = next(r["allele"] for r in csv.DictReader(open(alleles), delimiter="\t")
                  if r["site"] == "II-L.1" and r["tier"] == "cew1")
    rows = [("II-L.1 native (CEW1)", native), ("SFE consensus, native II-L.1 flank", native[:4] + SFE_CONSENSUS)]
    with open(out, "w", newline="") as oh:
        w = csv.writer(oh, delimiter="\t")
        w.writerow(["sequence", "33mer", "score", "strand", "offset", "k_to_28.06", "k_to_24.21"])
        for name, seq in rows:
            best, strand, offset = scorer.best(seq)
            w.writerow([name, seq, f"{best:.2f}", strand, offset, *(scorer.kmin_seq(seq, t) for t in THRESHOLDS)])


if __name__ == "__main__":
    cmd, *args = sys.argv[1:]
    {"locate": locate, "score": score, "consensus": consensus}[cmd](*args)
