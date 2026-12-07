#!/usr/bin/env python3
"""Systematic CBM site IDs for the 25 CEW1 break sites on nxOscTipu1.2 (#98).

Usage: cbm_site_ids.py LOCI_TSV RANK25_TXT FAMILIES_TSV OUT_TSV

ID = <end>.<n>: n counts outward from the canonical site of that end by distance (canonical = .1).
IDs are assigned once from this table and frozen; a site found later takes the next free number.
Canonical / END-seq alternative / S6 label are attributes, not part of the ID. Old names
(chrV-L_ref, chrV-L-a1, common_01, FAM_*) are retired and are not carried in the output.

LOCI_TSV   END-seq locus table on 1.2 (cols locus, class, contig, mid_1.2); `locus` is read only to
           join to the FIMO ranking and the family table and is dropped from the output.
RANK25_TXT FIMO ranking of the 25 loci with the PWM retrained on 1.2 (cew1_fimo_rank25.py output).
FAMILIES   cbm_hunt/families.tsv; seed_ids give family membership (computed on 1.1, not recomputed).
"""
import csv
import re
import sys

loci_tsv, rank_txt, fam_tsv, out_tsv = sys.argv[1:5]
END_ORDER = ["I-L", "I-R", "II-L", "II-R", "III-L", "III-R", "IV-L", "IV-R", "V-L", "V-R", "X-L", "X-R"]
# common_01 is the only locus whose name carries no end; its end is V-L (cbm_hunt/loci.tsv end_label).
END_OF = {"common_01": "V-L"}
# Dockendorff et al. 2022 Table S6 labels found in this repo, matched to CEW1 1.2 sites by coordinate
# (common_24 V:21,239 ~ V:21,236; common_29 V:26,130 ~ V:26,127). Labels not recorded here are blank.
S6 = {"common_01": "common_01", "chrV-L-a2": "common_24", "chrV-L-a1": "common_29"}

rows = list(csv.DictReader(open(loci_tsv), delimiter="\t"))
rank = {}
for l in open(rank_txt):
    m = re.match(r"(\S+)\s+\S+\s+\S+\s+\d+ \| rank\s+(\d+) score\s+([\d.]+)", l)
    if m:
        rank[m.group(1)] = (int(m.group(2)), float(m.group(3)))
fam_of = {}
for r in csv.DictReader(open(fam_tsv), delimiter="\t"):
    for s in r["seed_ids"].split(";"):
        fam_of[s] = r["family_id"]
assert len(rank) == 25 and all(r["locus"] in rank for r in rows) and all(r["locus"] in fam_of for r in rows)

for r in rows:
    r["end"] = END_OF.get(r["locus"]) or re.match(r"chr(\w+-[LR])", r["locus"]).group(1)
    r["pos"] = int(r["mid_1.2"])
canon = {}
for r in rows:
    if r["class"] == "canonical":
        assert r["end"] not in canon
        canon[r["end"]] = r["pos"]
assert set(canon) == set(END_ORDER)

out = []
for end in END_ORDER:
    grp = sorted((r for r in rows if r["end"] == end), key=lambda r: abs(r["pos"] - canon[end]))
    for n, r in enumerate(grp, 1):
        r["ordinal"] = n
        out.append(r)
fam_ids = {}
for r in out:
    fam_ids.setdefault(fam_of[r["locus"]], "FAM%02d" % (len(fam_ids) + 1))
n_in_fam = {f: sum(fam_of[r["locus"]] == f for r in out) for f in fam_ids}

cols = ["site_id", "end", "ordinal", "contig", "pos_nxOscTipu1.2", "canonical", "endseq_alternative", "s6_label",
        "family", "copies_in_25", "fimo_score_1.2", "fimo_rank_1.2"]
with open(out_tsv, "w") as o:
    o.write("\t".join(cols) + "\n")
    for r in out:
        f = fam_of[r["locus"]]
        sc = rank[r["locus"]]
        o.write("\t".join(map(str, [f"{r['end']}.{r['ordinal']}", r["end"], r["ordinal"], r["contig"], r["pos"],
                                    r["class"] == "canonical", r["class"] == "alternative", S6.get(r["locus"], ""),
                                    fam_ids[f], n_in_fam[f], sc[1], sc[0]])) + "\n")
