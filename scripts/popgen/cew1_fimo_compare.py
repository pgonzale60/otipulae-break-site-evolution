#!/usr/bin/env python3
"""Collapse FIMO hits to loci and compare the 1.2 top loci with the 1.1 top loci after lifting 1.1 -> 1.2 through the edits.

Usage: cew1_fimo_compare.py EDITS_TSV FIMO_11 FIMO_12 SITES_11_TSV OUT_PREFIX [TOP]

A locus is the best-scoring hit of a group of hits on one contig closer than MERGE bp (either strand). TOP (default 40) loci per assembly are kept.
SITES_11_TSV is cbm_foci_motif/foci_sites.tsv (kept == 1 rows are the 12 sites; peak0 is 0-based).
"""
import collections
import sys

from cew1_val12_compare import Lift

MERGE = 50


def loci(path, top):
    hits = []
    with open(path) as fh:
        h = fh.readline().rstrip("\n").lstrip("#").split("\t")
        for l in fh:
            if not l.strip() or l[0] == "#":
                continue
            f = dict(zip(h, l.rstrip("\n").split("\t")))
            hits.append((f["sequence_name"], int(f["start"]), int(f["stop"]), f["strand"], float(f["score"]), float(f["p-value"])))
    hits.sort(key=lambda t: (t[0], t[1]))
    out = []
    cur = None
    for hit in hits:
        if cur and cur[0] == hit[0] and hit[1] - cur[2] < MERGE:
            if hit[4] > cur[4]:
                cur = (hit[0], min(cur[1], hit[1]), max(cur[2], hit[2]), hit[3], hit[4], hit[5], hit[1], hit[2])
            else:
                cur = (cur[0], min(cur[1], hit[1]), max(cur[2], hit[2]), cur[3], cur[4], cur[5], cur[6], cur[7])
        else:
            if cur:
                out.append(cur)
            cur = (hit[0], hit[1], hit[2], hit[3], hit[4], hit[5], hit[1], hit[2])
    if cur:
        out.append(cur)
    out.sort(key=lambda t: -t[4])
    return out[:top]  # (contig, span_start, span_end, strand, score, p, best_start, best_stop)


def main(edits, f11, f12, sites11, prefix, top=40):
    lift = Lift(edits)
    l11, l12 = loci(f11, top), loci(f12, top)
    sites = []
    with open(sites11) as fh:
        h = fh.readline().rstrip("\n").split("\t")
        for l in fh:
            f = dict(zip(h, l.rstrip("\n").split("\t")))
            if f.get("kept") == "1":
                sites.append((f["scaffold"], int(f["peak0"]) + 1, f["id"]))
    centre = lambda t: (t[6] + t[7]) // 2
    rows = []
    with open(f"{prefix}.top_loci.tsv", "w") as o:
        o.write("assembly\trank\tcontig\tbest_start\tbest_stop\tstrand\tscore\tp\tnearest_other_assembly_locus_dist\tnearest_11_site\tdist_to_site\n")
        for tag, L, other in (("1.1", l11, [(t[0], lift(t[0], centre(t))) for t in l11]), ("1.2", l12, None)):
            for r, t in enumerate(L, 1):
                c, ctr = t[0], centre(t)
                if tag == "1.1":
                    lc = lift(c, ctr)
                    d = min([abs(centre(u) - lc) for u in l12 if u[0] == c] or [10 ** 9])
                    sd = min([(abs(lc - lift(s[0], s[1])), s[2]) for s in sites if s[0] == c] or [(10 ** 9, "-")])
                else:
                    d = min([abs(lift(u[0], centre(u)) - ctr) for u in l11 if u[0] == c] or [10 ** 9])
                    sd = min([(abs(ctr - lift(s[0], s[1])), s[2]) for s in sites if s[0] == c] or [(10 ** 9, "-")])
                rows.append((tag, r, c, t[6], t[7], t[3], t[4], t[5], d, sd[1], sd[0]))
                o.write("\t".join(str(v) for v in rows[-1]) + "\n")
    n = len(sites)
    for tag in ("1.1", "1.2"):
        sel = [r for r in rows if r[0] == tag][:n]
        within = sum(1 for r in sel if r[10] <= 50)
        print(f"{tag}: top {n} loci within 50 bp of a (lifted) 1.1 site: {within}/{n}; scores {sel[0][6]}..{sel[-1][6]}; next locus score {[r[6] for r in rows if r[0] == tag][n] if len([r for r in rows if r[0]==tag]) > n else 'NA'}")
    cov = collections.Counter()
    for s in sites:
        d = min([abs(centre(u) - lift(s[0], s[1])) for u in l12 if u[0] == s[0]] or [10 ** 9])
        cov[d <= 50] += 1
        print(f"site {s[2]} {s[0]}:{s[1]} -> 1.2 {lift(s[0], s[1])}: nearest 1.2 top-{top} locus {d} bp")
    print(f"1.1 sites with a 1.2 top-{top} locus within 50 bp: {cov[True]}/{n}")


if __name__ == "__main__":
    main(*sys.argv[1:6], top=int(sys.argv[6]) if len(sys.argv) > 6 else 40)
