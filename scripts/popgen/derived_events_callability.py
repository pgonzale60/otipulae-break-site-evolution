#!/usr/bin/env python3
"""Does each derived end event enter the 9d callable CBM counts? (#98, derived_events)

Applies the 9d rule unchanged (scripts/popgen/cbm_te_per_copy_turnover.py): a CBM gain (new position) is
callable iff one kept 1.2 alignment of the isolate covers the anchor +- MARGIN (1 kb); a CBM deletion cell is
callable iff both MARGIN flanks of the deleted span lie in kept alignments of one contig; a site cell is
callable iff one kept alignment covers site +-16 bp +- MARGIN.  Isolates without one of the 20 assemblies in
the 9d set cannot be called.  Kept alignments (aln.tsv, MAPQ>=20, >=5 kb) are the Farm22 files of job 549764.

usage: derived_events_callability.py ALN_DIR FAI GRS_BED GAINS_TSV OUT_TSV
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cbm_te_per_copy_turnover import MARGIN, COMP_NAMES, Alignments, Frame, read_tsv  # noqa: E402

ALN, FAI, GRS, GAINS, OUT = sys.argv[1:6]
ASM = sorted(f.split(".")[0] for f in os.listdir(ALN) if f.endswith(".aln.tsv"))
frame = Frame(FAI, GRS)
aln = Alignments(ALN, ASM, frame.length)
in_gains = {(r["junction"] if r["event"][0] in "ab" else r["event"], r["isolate"], int(r["anchor"]))
            for r in read_tsv(GAINS)}

# (class, event, isolates, chrom, anchor, kind, anchor_meaning)
I_ALL = lambda xs: xs  # noqa: E731
EV = []
def add(cls, ev, isos, c, p, kind, what):
    for i in isos:
        EV.append((cls, ev, i, c, p, kind, what))

add("copy/relocation", "I-L FAM10 arr.1 (I:32,199)", ["CEZ-047", "CEZ-138", "CEZ-156", "CEZ-263", "DF5111", "DF5123", "CEZ-144"], "I", 32199, "gain", "junction (9d anchor)")
add("copy/relocation", "I-L FAM10 arr.2 (I:31,293)", ["DF5062", "JU495"], "I", 31293, "gain", "junction (9d anchor)")
add("copy/relocation", "I-L FAM10 arr.3 (I:28,205)", ["DF5103"], "I", 28205, "gain", "junction (9d anchor)")
add("copy/relocation", "III-L type A (FAM10 copy)", ["CEZ-107", "JU495"], "III", 16301, "gain", "GRS edge (9d convention for non-collinear units, c_FAM03)")
add("copy/relocation", "III-L type A (FAM10 copy)", ["CEZ-107", "JU495"], "III", 16943, "gain", "collinear start / junction")
add("copy/relocation", "III-L type B (FAM03 X-L)", ["DF5062"], "III", 16301, "gain", "GRS edge (9d convention; = c_FAM03_III-L)")
add("copy/relocation", "III-L type B (FAM03 X-L)", ["DF5062"], "III", 18611, "gain", "collinear start / junction")
add("copy/relocation", "III-L type C (X-L block)", ["DF5111"], "III", 16301, "gain", "GRS edge (9d convention)")
add("copy/relocation", "III-L type C (X-L block)", ["DF5111"], "III", 19366, "gain", "collinear start / junction")
add("rearranged-unmoved", "IV-L.1 rearranged allele", ["DF5110", "JU1094", "JU178", "JU177", "JU2551"], "IV", 39788, "cell", "IV-L.1 site cell (site +-16 bp)")
add("copy/relocation", "V-L DF5110 I-L segment (I:20,996-26,819)", ["DF5110"], "I", 20996, "gain", "segment start (I-L.2-type)")
add("copy/relocation", "V-L DF5110 I-L segment (I:20,996-26,819)", ["DF5110"], "V", 30670, "cell", "V-L.1 site cell (site lost from end)")
add("copy/relocation", "V-L shared CEZ arrangement", ["CEZ-083", "CEZ-138", "CEZ-224", "CEZ-144"], "IV", 11180783, "gain", "9d anchor b_V-L_to_IV (repeat-family lift)")
add("copy/relocation", "V-L shared CEZ arrangement", ["CEZ-083", "CEZ-138", "CEZ-224", "CEZ-144"], "V", 30739, "gain", "retained-side start (V:30,739)")
add("copy/relocation", "V-L shared CEZ arrangement", ["CEZ-083", "CEZ-138", "CEZ-224", "CEZ-144"], "V", 30670, "cell", "V-L.1 site cell (site absent from contig)")
add("not a derived end (9d gain)", "DF5110 III-L FAM03 unit (III-L.1 intact)", ["DF5110"], "III", 16301, "gain", "GRS edge (9d convention; = c_FAM03_III-L)")
add("copy/relocation", "III-L no-site telomere (JU1094)", ["JU1094"], "III", 16944, "gain", "telomere junction")

DELS = [("site loss", "IV-L.1 deletion (DF5123)", "DF5123", "IV", 34872, 42666),
        ("site loss", "V-L.1 deletion (CEZ-061)", "CEZ-061", "V", 30364, 30779)]

rows = []
def nearest(iso, c, p):
    if c not in aln.aln.get(iso, {}):
        return "none"
    ts, te, _ = aln.aln[iso][c]
    d = np.where((ts <= p) & (te >= p), 0, np.minimum(np.abs(ts - p), np.abs(te - p)))
    k = int(d.argmin())
    return f"{c}:{ts[k]}-{te[k]}"

for cls, ev, iso, c, p, kind, what in EV:
    comp = COMP_NAMES[frame.comp_at(c, p)]
    if iso not in ASM:
        rows.append([cls, ev, iso, c, p, kind, what, comp, "no", "no", "no assembly in the 20-isolate 9d set (short-read / ONT-only isolate)", ""])
        continue
    if kind == "cell":
        cov = bool(aln.covered(iso, c, [p - 16], [p + 16])[0])
    else:
        cov = bool(aln.covered(iso, c, [p], [p])[0])
    why = ("covered +-1 kb by one kept alignment" if cov else
           "no kept alignment covers the anchor +-1 kb (end region rearranged / non-CEW1 sequence / alignment <5 kb or MAPQ<20)")
    rows.append([cls, ev, iso, c, p, kind, what, comp, "yes", "yes" if cov else "no", why, nearest(iso, c, p)])

for cls, ev, iso, c, a, b in DELS:
    ok = aln.flank_anchored(iso, c, a, b)
    rows.append([cls, ev, iso, c, f"{a}-{b}", "deletion", "deleted span flanks", COMP_NAMES[frame.comp_at(c, a)], "yes",
                 "yes" if ok else "no", "both 1 kb flanks anchored on one contig (counted in 9d CBM_DELS)" if ok else "flanks not anchored", ""])

hdr = ["class", "event", "isolate", "chrom", "anchor", "kind", "anchor_meaning", "compartment_at_anchor", "has_assembly",
       "callable", "reason", "nearest_alignment_to_anchor"]
with open(OUT, "w") as f:
    f.write("\t".join(hdr + ["in_9d_gain_list"]) + "\n")
    for r in rows:
        ing = (r[5] == "gain" and any(r[2] == g[1] and r[4] == g[2] for g in in_gains))
        f.write("\t".join(str(x) for x in r) + f"\t{'yes' if ing else 'no'}\n")
print(f"{len(rows)} rows; callable yes: {sum(r[9]=='yes' for r in rows)}")
for r in rows:
    if r[9] == "yes":
        print("\t".join(str(x) for x in r))
