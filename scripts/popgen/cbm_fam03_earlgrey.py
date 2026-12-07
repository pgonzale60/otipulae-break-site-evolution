#!/usr/bin/env python3
"""FAM03 against the CEW1 EarlGrey library and annotation (#98). Farm22 host python3.

Usage: cbm_fam03_earlgrey.py SITE_IDS_TSV FEATURES_IN_HAL_CEW1_TSV OUT_DIR
The EarlGrey run is the one grs_te_annotation.py uses (nxOscTipu1.1: combined library, filteredRepeats.gff3). Its
coordinates are nxOscTipu1.1, so each FAM03 site window is moved there with the offset of the site itself
(features_in_hal_cew1.tsv, from cbm_hal_lift.py), which is exact to a few bp over the 5 kb.

Per FAM03 site the window is WIN_INTERIOR bp on the interior and WIN_DISTAL bp on the distal side of the site (the unit
is -385 bp / +4.7 kb in the end's frame). Outputs:
  blast_vs_library.tsv   blastn (evalue 1e-5) of each 1.2 window against the combined library: best family per segment
  native_overlap.tsv     EarlGrey features overlapping each window (family, class, bp, Kimura divergence)
  family_distribution.tsv every EarlGrey feature of the Unknown-class families overlapping the windows, with its distance
                          to the nearest chromosome end (nxOscTipu1.1)
  distal_neighbours.tsv   EarlGrey features that start (R end) or end (L end) within DISTAL_LOOK bp distal of each copy's distal edge
"""
import csv
import os
import re
import subprocess
import sys
from collections import Counter, defaultdict

site_tsv, feat_tsv, out = sys.argv[1:4]
S, PG17 = os.environ["SCRATCH"], os.environ["PG17"]
A = f"{os.environ['TOL']}/Oscheius_tipulae/analysis/nxOscTipu1.1"
EG = f"{A}/earlgrey/nxOscTipu1.1.primary_EarlGrey/nxOscTipu1.1.primary_summaryFiles/nxOscTipu1.1.primary"
REF12 = f"{S}/Oscheius_tipulae/popgen_6a/ref/nxOscTipu1.2.primary.fa"
PY = f"{PG17}/singularity_cache/community.wave.seqera.io-library-hifiasm_samtools_minimap2_python-8bc0b1b7e80e86eb.img"
BLAST = subprocess.run("ls /software/treeoflife/shpc/0.1.26/container_base/quay.io/biocontainers/blast/2.15.0--pl5321h6f7f691_1/*.sif",
                       shell=True, capture_output=True, text=True).stdout.split()[0]
CEW11_LEN = {"I": 8916589, "II": 9029974, "III": 9635449, "IV": 11185017, "V": 10817478, "X": 11323338}  # contig_aliases.tsv, CEW1
WIN_INTERIOR, WIN_DISTAL, FLANK = 4800, 400, 250
DISTAL_LOOK = 3000
FAM03 = ["I-L.3", "III-R.2", "V-R.2", "X-L.2", "X-L.3", "X-R.2"]


def sh(cmd):
    return subprocess.run(cmd, shell=True, check=True, capture_output=True, text=True).stdout


sites = {r["site_id"]: r for r in csv.DictReader(open(site_tsv), delimiter="\t")}
feat = {r["feature"]: r for r in csv.DictReader(open(feat_tsv), delimiter="\t")}
sh(f"cat {EG}_combined_library.fasta > {out}/library.fa")
sh(f"singularity exec -B /lustre {BLAST} makeblastdb -in {out}/library.fa -dbtype nucl -out {out}/library")

wins = {}
with open(f"{out}/windows.fa", "w") as fh:
    for sid in FAM03:
        s = sites[sid]
        pos, c = int(s["pos_nxOscTipu1.2"]), s["contig"]
        left_end = s["end"].endswith("-L")
        lo, hi = (pos - WIN_DISTAL, pos + WIN_INTERIOR) if left_end else (pos - WIN_INTERIOR, pos + WIN_DISTAL)
        off = int(feat[sid]["start"]) + FLANK + 1 - pos  # nxOscTipu1.1 minus nxOscTipu1.2 at the site
        wins[sid] = (c, lo + off, hi + off, left_end)
        seq = "".join(sh(f"singularity exec -B /lustre {PY} samtools faidx {REF12} {c}:{lo}-{hi}").splitlines()[1:])
        fh.write(f">{sid}\n{seq}\n")

# blastn against the library
cols = "qseqid sseqid pident length qstart qend sstart send evalue bitscore"
bl = sh(f"singularity exec -B /lustre {BLAST} blastn -task blastn -dust no -evalue 1e-5 -query {out}/windows.fa -db {out}/library "
        f"-max_target_seqs 50 -outfmt '6 {cols}'").splitlines()
with open(f"{out}/blast_vs_library.tsv", "w") as fh:
    fh.write(cols.replace(" ", "\t") + "\n")
    fh.writelines(x + "\n" for x in sorted(bl, key=lambda l: (l.split("\t")[0], -float(l.split("\t")[9]))))
cov = defaultdict(Counter)  # window -> family -> aligned query bp (union of the best family's hits)
for l in bl:
    f = l.split("\t")
    cov[f[0]][f[1]] += int(f[3])

# native EarlGrey features overlapping each window
rows, fam_count = [], Counter()
for line in open(f"{EG}.filteredRepeats.gff3"):
    if line[0] == "#":
        continue
    f = line.rstrip("\n").split("\t")
    attrs = dict(kv.split("=", 1) for kv in f[8].split(";") if "=" in kv)
    for sid, (c, lo, hi, _) in wins.items():
        if f[0] == c and int(f[3]) <= hi and int(f[4]) >= lo:
            ov = min(int(f[4]), hi) - max(int(f[3]), lo) + 1
            rows.append([sid, f[0], f[3], f[4], f[2], attrs.get("ID", ""), attrs.get("KIMURA80", ""), ov])
with open(f"{out}/native_overlap.tsv", "w") as fh:
    fh.write("window\tcontig\tstart\tend\tearlgrey_class\tfamily_id\tkimura80\toverlap_bp\n")
    fh.writelines("\t".join(map(str, r)) + "\n" for r in rows)

# distribution over the genome of every Unknown-class family that overlaps a window, and what lies distal of each copy
fams = {r[5] for r in rows if r[4] == "Unknown"}
feats = []
for line in open(f"{EG}.filteredRepeats.gff3"):
    if line[0] != "#":
        f = line.rstrip("\n").split("\t")
        m = re.search(r"ID=([^;]+)", f[8])
        feats.append((f[0], int(f[3]), int(f[4]), f[2], m.group(1) if m else ""))
with open(f"{out}/family_distribution.tsv", "w") as fh:
    fh.write("family\tcontig\tstart\tend\tlength\tdist_to_nearest_end\n")
    for c, a, b, cl, fid in sorted(feats):
        if fid in fams:
            n = CEW11_LEN[c]
            fh.write(f"{fid}\t{c}\t{a}\t{b}\t{b - a + 1}\t{min(a - 1, n - b)}\n")
with open(f"{out}/distal_neighbours.tsv", "w") as fh:
    fh.write("window\tunit_distal_edge\tcontig\tstart\tend\tearlgrey_class\tfamily_id\n")
    for sid, (c, lo, hi, left_end) in wins.items():
        ov = [r for r in rows if r[0] == sid and r[4] == "Unknown"]
        edge = min(int(r[2]) for r in ov) if left_end else max(int(r[3]) for r in ov)
        for cc, a, b, cl, fid in feats:
            if cc == c and ((left_end and edge - DISTAL_LOOK <= b < edge) or (not left_end and edge < a <= edge + DISTAL_LOOK)):
                fh.write(f"{sid}\t{edge}\t{cc}\t{a}\t{b}\t{cl}\t{fid}\n")
print("families", sorted(fams))
