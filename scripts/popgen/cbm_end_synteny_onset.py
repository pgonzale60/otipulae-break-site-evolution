#!/usr/bin/env python3
"""Where each isolate's V and X left ends start to align to CEW1 (#98). Runs on Farm22.

Usage: cbm_end_synteny_onset.py REF_FASTA GENOMES_TSV OUT_DIR [END_BP]   (needs minimap2 and samtools on PATH)
The first END_BP (default 120 kb) of nxOscTipu1.2 V and X are aligned to each chromosome-scale isolate assembly
(minimap2 asm20, no secondary). synteny.tsv lists blocks >= MIN_BLK; the smallest ref_start of the long colinear
block on the isolate's own chromosome is where the isolate's end stops being CEW1-specific.
"""
import subprocess
import sys

ref, genomes_tsv, out = sys.argv[1:4]
END = int(sys.argv[4]) if len(sys.argv) > 4 else 120000
MIN_BLK = 4000


def sh(cmd):
    return subprocess.run(cmd, shell=True, check=True, capture_output=True, text=True).stdout


for c in ("V", "X"):
    seq = "".join(sh(f"samtools faidx {ref} {c}:1-{END}").splitlines()[1:])
    open(f"{out}/{c}_left.fa", "w").write(f">{c}_left\n{seq}\n")
rows = []
for line in open(genomes_tsv).read().split("\n"):
    if not line:
        continue
    iso, g = line.split("\t")[:2]
    for c in ("V", "X"):
        for l in sh(f"minimap2 -x asm20 -c --secondary=no {g} {out}/{c}_left.fa 2>/dev/null").splitlines():
            f = l.split("\t")
            if int(f[10]) >= MIN_BLK:
                rows.append([iso, f"{c}-L", int(f[2]) + 1, int(f[3]), f[4], f[5], int(f[7]) + 1, int(f[8]), int(f[10]),
                             round(int(f[9]) / int(f[10]), 4)])
with open(f"{out}/synteny.tsv", "w") as fh:
    fh.write("isolate\tref_end\tref_start\tref_end_pos\tstrand\ttarget\ttarget_start\ttarget_end\tblock_bp\tidentity\n")
    fh.writelines("\t".join(map(str, r)) + "\n" for r in rows)
print(len(rows), "blocks")
