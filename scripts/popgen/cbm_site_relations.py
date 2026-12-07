#!/usr/bin/env python3
"""Pairwise sequence relationships of the 25 CEW1 break sites (#98). Runs on Farm22.

Usage: cbm_site_relations.py REF_FASTA SITE_IDS_TSV OUT_DIR [HALF_WINDOW_BP]
Needs samtools and minimap2 on PATH.

Each site is cut to +-HALF_WINDOW bp of nxOscTipu1.2. All windows are aligned to all windows (minimap2 asm20, all
chains). For a pair of sites an alignment counts as homology of the sites when it lies within SLACK bp of both sites.
Extents are given in the end's own frame: `interior` is the side that stays in the chromosome after a break
(right of the site on a left end, left on a right end), `distal` is the telomere-proximal side. Same-end pairs also
get the distance and the relative strand (same = direct repeat, opposite = inverted).

Outputs: sites.tsv (per site: end, distance to chromosome end), pairs.tsv (one row per homologous pair),
summary.json.
"""
import csv
import json
import subprocess
import sys

ref, site_tsv, out = sys.argv[1:4]
HALF = int(sys.argv[4]) if len(sys.argv) > 4 else 3000
SLACK = 150
MIN_BLK, MIN_ID = 60, 0.80

sites = list(csv.DictReader(open(site_tsv), delimiter="\t"))
for s in sites:
    s["pos"] = int(s["pos_nxOscTipu1.2"])
    s["left_end"] = s["end"].endswith("-L")
fai = {l.split("\t")[0]: int(l.split("\t")[1]) for l in open(ref + ".fai")}


def sh(cmd):
    return subprocess.run(cmd, shell=True, check=True, capture_output=True, text=True).stdout


win = {}
with open(f"{out}/windows.fa", "w") as fh:
    for s in sites:
        lo, hi = max(1, s["pos"] - HALF), min(fai[s["contig"]], s["pos"] + HALF)
        win[s["site_id"]] = (s["contig"], lo, hi)
        seq = "".join(sh(f"samtools faidx {ref} {s['contig']}:{lo}-{hi}").splitlines()[1:])
        fh.write(f">{s['site_id']}\n{seq}\n")
        s["dist_to_end"] = s["pos"] - 1 if s["left_end"] else fai[s["contig"]] - s["pos"]

with open(f"{out}/sites.tsv", "w") as fh:
    fh.write("site_id\tend\tfamily\tcanonical\tcontig\tpos\tdist_to_chrom_end\n")
    for s in sites:
        fh.write(f"{s['site_id']}\t{s['end']}\t{s['family']}\t{s['canonical']}\t{s['contig']}\t{s['pos']}\t{s['dist_to_end']}\n")

paf = sh(f"minimap2 -x asm20 -c -N 50 -p 0.1 -P --secondary=yes {out}/windows.fa {out}/windows.fa 2>/dev/null").splitlines()
by_id = {s["site_id"]: s for s in sites}
best = {}
for line in paf:
    f = line.split("\t")
    q, t = f[0], f[5]
    if q >= t:  # each unordered pair once, from the lexicographically smaller query
        continue
    qs, qe, ts, te, nm, blk = int(f[2]), int(f[3]), int(f[7]), int(f[8]), int(f[9]), int(f[10])
    if blk < MIN_BLK or nm / blk < MIN_ID:
        continue
    qa, ta = win[q][1] + qs, win[t][1] + ts
    if win[q][0] == win[t][0] and f[4] == "+" and abs(qa - ta) <= 5:  # the overlap of two windows on one contig
        continue
    qb, tb = win[q][1] + qe, win[t][1] + te
    sq, st = by_id[q], by_id[t]
    if not (qa - SLACK <= sq["pos"] <= qb + SLACK and ta - SLACK <= st["pos"] <= tb + SLACK):
        continue
    rec = {"a": q, "b": t, "strand": f[4], "aln_bp": nm, "identity": round(nm / blk, 4),
           "a_start": qa, "a_end": qb, "b_start": ta, "b_end": tb}
    if (q, t) not in best or nm > best[(q, t)]["aln_bp"]:
        best[(q, t)] = rec


def extents(s, a, b):
    """bp of alignment on the interior and distal side of the site"""
    left, right = max(0, s["pos"] - a), max(0, b - s["pos"])
    return (right, left) if s["left_end"] else (left, right)


rows = []
for (q, t), r in sorted(best.items()):
    sq, st = by_id[q], by_id[t]
    ia, da = extents(sq, r["a_start"], r["a_end"])
    ib, db = extents(st, r["b_start"], r["b_end"])
    same_end = sq["end"] == st["end"]
    same_chrom = sq["contig"] == st["contig"]
    # strand in the end's frame: a left end reads interior = +; a right end interior = -
    frame_flip = sq["left_end"] != st["left_end"]
    rel = "same" if (r["strand"] == "+") != frame_flip else "opposite"
    rows.append({**r, "a_end_label": sq["end"], "b_end_label": st["end"], "a_family": sq["family"], "b_family": st["family"],
                 "a_interior_bp": ia, "a_distal_bp": da, "b_interior_bp": ib, "b_distal_bp": db,
                 "relation": "same_end" if same_end else ("same_chrom" if same_chrom else "different_chrom"),
                 "dist_bp": abs(sq["pos"] - st["pos"]) if same_chrom else "", "orientation_in_end_frame": rel})
cols = ["a", "b", "a_end_label", "b_end_label", "a_family", "b_family", "relation", "dist_bp", "orientation_in_end_frame", "strand",
        "aln_bp", "identity", "a_interior_bp", "a_distal_bp", "b_interior_bp", "b_distal_bp", "a_start", "a_end", "b_start", "b_end"]
with open(f"{out}/pairs.tsv", "w") as fh:
    fh.write("\t".join(cols) + "\n")
    for r in rows:
        fh.write("\t".join(str(r[c]) for c in cols) + "\n")
json.dump({"half_window_bp": HALF, "slack_bp": SLACK, "min_block_bp": MIN_BLK, "min_identity": MIN_ID,
           "n_sites": len(sites), "n_homologous_pairs": len(rows)}, open(f"{out}/summary.json", "w"), indent=1)
print(len(rows), "homologous pairs")
