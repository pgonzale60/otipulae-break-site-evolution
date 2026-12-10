#!/usr/bin/env python3
"""Rank the 25 curated END-seq loci among all FIMO loci (hits merged within 50 bp, best score kept).
Usage: cew1_fimo_rank25.py FIMO_TSV LOCI_TSV   (LOCI_TSV: locus, class, contig, mid_1.2)"""
import csv, sys
H = []
for l in open(sys.argv[1]):
    f = l.rstrip("\n").split("\t")
    if f[0].startswith("#") or f[0] == "motif_id" or len(f) < 8:
        continue
    H.append((f[2], int(f[3]), int(f[4]), f[5], float(f[6])))
H.sort(key=lambda x: -x[4])
loci, seen = [], {}
for c, s, e, st, sc in H:
    if not any(abs(L["s"] - s) <= 50 for L in seen.get(c, [])):
        L = {"c": c, "s": s, "e": e, "st": st, "sc": sc, "rank": len(loci) + 1}
        loci.append(L); seen.setdefault(c, []).append(L)
print(f"hits {len(H)}; merged loci {len(loci)}")
T = list(csv.DictReader(open(sys.argv[2]), delimiter="\t"))
res = []
for t in T:
    m = int(t["mid_1.2"])
    near = [L for L in seen.get(t["contig"], []) if abs((L["s"] + L["e"]) // 2 - m) <= 200]
    res.append((min(near, key=lambda L: L["rank"]) if near else None, t))
for b, t in sorted(res, key=lambda r: r[0]["rank"] if r[0] else 10**9):
    print(f"{t['locus']:12s} {t['class']:11s} {t['contig']}:{t['mid_1.2']:>9s} | " + (f"rank {b['rank']:5d} score {b['sc']:6.2f} offset {(b['s'] + b['e']) // 2 - int(t['mid_1.2']):+d} {b['st']}" if b else "no hit"))
kn = [(t["contig"], int(t["mid_1.2"])) for t in T]
print("best non-curated loci:", [(L["rank"], L["c"], L["s"], round(L["sc"], 1)) for L in loci if not any(L["c"] == c and abs((L["s"] + L["e"]) // 2 - m) <= 200 for c, m in kn)][:6])
