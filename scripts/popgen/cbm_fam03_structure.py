#!/usr/bin/env python3
"""Structural hallmarks of the FAM03 unit (#98): terminal repeats, flank duplications, ORFs. Runs on Farm22.

Usage: cbm_fam03_structure.py REF_FASTA OUT_DIR       (needs minimap2 and samtools on PATH)
The unit is the I-L.3 copy I:14,746-19,814 (-385 bp distal / +4.69 kb interior of the site), whose two ends are the
ends of homology to the other FAM03 copies in site_relations/pairs.tsv. The same extent is cut from X-L.3 (X:24,737-29,805).
Outputs: ends.tsv (alignment of the first and last END_BP of a unit to each other, direct and reverse-complement),
flanks.tsv (the 20 bp outside each end of each copy, to look for target-site duplications), orfs.faa (six-frame ORFs
>= MIN_AA aa, input for hmmscan against Pfam-A).
"""
import re
import subprocess
import sys

ref, out = sys.argv[1:3]
UNITS = {"I-L.3_copy": ("I", 14746, 19814), "X-L.3_copy": ("X", 24737, 29805)}
END_BP, FLANK, MIN_AA = 300, 20, 80
COMP = str.maketrans("ACGTacgt", "TGCAtgca")


def sh(cmd):
    return subprocess.run(cmd, shell=True, check=True, capture_output=True, text=True).stdout


def get(c, a, b):
    return "".join(sh(f"samtools faidx {ref} {c}:{a}-{b}").splitlines()[1:]).upper()


def rc(s):
    return s.translate(COMP)[::-1]


CODON = {}
bases = "TCAG"
aas = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
for i, a in enumerate(aas):
    CODON[bases[i // 16] + bases[(i // 4) % 4] + bases[i % 4]] = a


def translate(s):
    return "".join(CODON.get(s[i:i + 3], "X") for i in range(0, len(s) - 2, 3))


ends, flanks, orfs = [], [], []
for name, (c, a, b) in UNITS.items():
    seq = get(c, a, b)
    flanks.append([name, "upstream_of_start", get(c, a - FLANK, a - 1), "downstream_of_end", get(c, b + 1, b + FLANK)])
    s5, s3 = seq[:END_BP], seq[-END_BP:]
    for mode, q in (("direct", s3), ("inverted", rc(s3))):
        open(f"{out}/e5.fa", "w").write(f">s5\n{s5}\n")
        open(f"{out}/e3.fa", "w").write(f">s3\n{q}\n")
        paf = sh(f"minimap2 -k7 -w3 -s 25 -c -N 5 {out}/e5.fa {out}/e3.fa 2>/dev/null").splitlines()
        best = max(((int(f.split(chr(9))[9]), int(f.split(chr(9))[10])) for f in paf), default=(0, 0))
        ends.append([name, mode, best[0], best[1]])
    for strand, s in (("+", seq), ("-", rc(seq))):
        for fr in range(3):
            prot = translate(s[fr:])
            pos = 0
            for seg in prot.split("*"):
                m = seg.find("M")
                if m >= 0 and len(seg) - m >= MIN_AA:
                    orfs.append((f"{name}|{strand}{fr + 1}|{pos + m + 1}", seg[m:]))
                pos += len(seg) + 1
with open(f"{out}/ends.tsv", "w") as fh:
    fh.write("copy\tfirst_vs_last_300bp\talign_matches\talign_block\n")
    fh.writelines("\t".join(map(str, r)) + "\n" for r in ends)
with open(f"{out}/flanks.tsv", "w") as fh:
    fh.write("copy\tstart_side\tseq\tend_side\tseq\n")
    fh.writelines("\t".join(r) + "\n" for r in flanks)
with open(f"{out}/orfs.faa", "w") as fh:
    for n, p in orfs:
        fh.write(f">{n}\n{p}\n")
print(len(orfs), "ORFs")
