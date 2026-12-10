#!/usr/bin/env python3
"""Compare the called END-seq peak set (cew1_endseq_peaks.py OUT.peaks.tsv) with WGS/ONT DELFIES foci and telomere additions on nxOscTipu1.2.
Usage: cew1_endseq_vs_foci.py PEAKS_TSV WGS_DIR LOCI_TSV OUT_REPORT_TXT
Foci: breakpoint_locations.bed of delfies_ont and delfies_illumina; telomere additions: positions with >= TEL_MIN additions.
The DELFIES foci are the only evidence here that is independent of the END-seq libraries and of the parameters fitted on the curated loci."""
import csv, sys
from collections import Counter, defaultdict

TEL_MIN, W = 3, 10
peaks, wgs, loci_tsv, out_rep = sys.argv[1:5]
P = list(csv.DictReader(open(peaks), delimiter="\t"))
pk = defaultdict(list)
for c in P:
    pk[c["contig"]].append((int(c["summit"]), c["strand"], float(c["summit_w"])))
rep = []


def w(s=""):
    rep.append(s)


def near(c, p, win=W):
    return [x for x in pk[c] if abs(x[0] - p) <= win]


w(f"peaks: {len(P)}")
foci = {}
for lab in ("ont", "illumina"):
    foci[lab] = [(r[0], int(r[1]) + 1, r[5]) for r in csv.reader(open(f"{wgs}/delfies_{lab}/breakpoint_locations.bed"), delimiter="\t")]
    w(f"\n{lab} DELFIES foci: {len(foci[lab])}")
    for c, p, st in foci[lab]:
        h = near(c, p)
        w(f"  {c}:{p} {st}  END-seq peaks within {W} bp: {len(h)} {[(x[0] - p, x[1], round(x[2])) for x in sorted(h, key=lambda x: -x[2])[:2]]}")
loci = list(csv.DictReader(open(loci_tsv), delimiter="\t"))
allf = [(c, p) for lab in foci for c, p, _ in foci[lab]]
w("\ncurated loci (lifted midpoints): peak within 30 bp / WGS-or-ONT focus within 30 bp")
tab = Counter()
for l in loci:
    m = int(l["mid_1.2"])
    hp = bool(near(l["contig"], m, 30)); hf = any(c == l["contig"] and abs(p - m) <= 30 for c, p in allf)
    tab[(l["class"], hp, hf)] += 1
for k, v in sorted(tab.items()):
    w(f"  {k[0]}: peak={k[1]} focus={k[2]} n={v}")
for lab, fn in (("ont", f"{wgs}/delfies_ont/telomere_additions.tsv"), ("illumina", f"{wgs}/delfies_illumina/telomere_additions.tsv")):
    cnt = Counter()
    for r in csv.DictReader(open(fn), delimiter="\t"):
        cnt[(r["contig"], int(r["start"]))] += 1
    sites = [k for k, v in cnt.items() if v >= TEL_MIN]
    hit = sum(1 for c, p in sites if near(c, p))
    # cluster sites within 10 bp so adjacent positions of one cut count once
    cl = []
    for c, p in sorted(sites):
        if cl and cl[-1][0] == c and p - cl[-1][1] <= 10:
            cl[-1][1] = p
        else:
            cl.append([c, p])
    clhit = sum(1 for c, p in cl if near(c, p, 30))
    w(f"\n{lab} telomere-addition positions with >={TEL_MIN} additions: {len(sites)} ({len(cl)} clusters); at an END-seq peak (+-{W} bp): {hit}; clusters within 30 bp of a peak: {clhit}")
    wp = sum(1 for c in P if any(abs(int(c['summit']) - p) <= W and cc == c['contig'] for cc, p in sites))
    w(f"  END-seq peaks with a {lab} telomere-addition position within {W} bp: {wp} of {len(P)}")
open(out_rep, "w").write("\n".join(rep) + "\n")
print("\n".join(rep))
