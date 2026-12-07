#!/usr/bin/env python3
"""Where the duplicated V-L / X-L units and the FAM03 unit occur in nxOscTipu1.2 and the per-isolate T2T assemblies (#98).

Usage: cbm_unit_distribution.py REF_FASTA GENOMES_TSV OUT_DIR       (Farm22; needs minimap2 and samtools on PATH)
GENOMES_TSV: isolate<TAB>chromosome-scale fasta. Units are cut from nxOscTipu1.2:
  V_unit     V:21163-26001  first copy of the V-L tandem duplication (4.84 kb)
  X_unit     X:8230-29800   first copy of the X-L tandem duplication (21.6 kb)
  FAM03_unit X:24737-29822  X-L.3 site -385 bp distal to +4.7 kb interior, the part shared by the FAM03 copies
Each unit is aligned to every genome (minimap2 asm20, all chains). hits.tsv lists blocks >= MIN_BLK at >= MIN_ID with
the target's distance to the nearest chromosome end. Query-coverage depth in a genome gives its copy number.
"""
import csv
import subprocess
import sys

ref, genomes_tsv, out = sys.argv[1:4]
UNITS = {"V_unit": ("V", 21163, 26001), "X_unit": ("X", 8230, 29800), "FAM03_unit": ("X", 24737, 29822)}
MIN_BLK, MIN_ID = 1000, 0.85


def sh(cmd):
    return subprocess.run(cmd, shell=True, check=True, capture_output=True, text=True).stdout


def lengths(fa):
    n, d = None, {}
    for line in open(fa):
        if line[0] == ">":
            n = line[1:].split()[0]
            d[n] = 0
        else:
            d[n] += len(line.strip())
    return d


genomes = [("nxOscTipu1.2_CEW1", ref)] + [l.split("\t")[:2] for l in open(genomes_tsv).read().split("\n") if l]
for name, (c, a, b) in UNITS.items():
    seq = "".join(sh(f"samtools faidx {ref} {c}:{a}-{b}").splitlines()[1:])
    open(f"{out}/{name}.fa", "w").write(f">{name}\n{seq}\n")
rows = []
for iso, g in genomes:
    ln = lengths(g)
    for name in UNITS:
        for line in sh(f"minimap2 -x asm20 -c -N 50 -p 0.1 {g} {out}/{name}.fa 2>/dev/null").splitlines():
            f = line.split("\t")
            blk, nm = int(f[10]), int(f[9])
            if blk < MIN_BLK or nm / blk < MIN_ID:
                continue
            ts, te, tl = int(f[7]), int(f[8]), ln[f[5]]
            near_l, near_r = ts, tl - te
            rows.append([name, iso, f[5], ts, te, f[4], int(f[2]), int(f[3]), blk, round(nm / blk, 4),
                         min(near_l, near_r), "L" if near_l <= near_r else "R", tl])
with open(f"{out}/hits.tsv", "w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t")
    w.writerow(["unit", "genome", "target", "t_start", "t_end", "strand", "q_start", "q_end", "block_bp", "identity",
                "dist_to_nearest_chrom_end", "nearest_end", "target_len"])
    w.writerows(rows)
print(len(rows), "hits")
