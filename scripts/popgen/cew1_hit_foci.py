#!/usr/bin/env python3
"""Write a delfies-S2G-style foci file from FIMO hits so foci_motif.py trains on hit-centred, hit-oriented windows.

Usage: cew1_hit_foci.py TOP_LOCI_TSV ASSEMBLY OUT_S2G_TSV [MAX_DIST]

One row per 1.1 break site: the best-scoring FIMO locus of ASSEMBLY (1.1 or 1.2) within MAX_DIST bp (default 50) of the site (cew1_fimo_compare.py
top_loci.tsv, where 1.1 sites are lifted for 1.2). The focus is the centre of the hit (0-based); supporting reads are set so the window orientation
equals the FIMO strand ('-' -> reverse support, as the clip-strand flip does for the original foci) and the read-support filters of foci_motif.py pass.
"""
import csv
import sys


def main(top, asm, out, max_dist=50):
    best = {}
    with open(top) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if r["assembly"] != asm or int(r["dist_to_site"]) > max_dist:
                continue
            s = r["nearest_11_site"]
            if s not in best or float(r["score"]) > float(best[s]["score"]):
                best[s] = r
    rows = sorted(best.values(), key=lambda r: (r["contig"], int(r["best_start"])))
    with open(out, "w") as o:
        o.write("contig\tstart\tend\tread_depth\tbreakpoint_type\tsample_name\tnum_supporting_reads__forward\tnum_supporting_reads__reverse\n")
        for r in rows:
            c0 = (int(r["best_start"]) + int(r["best_stop"])) // 2 - 1
            fwd, rev = (0, 100) if r["strand"] == "-" else (100, 0)
            o.write(f"{r['contig']}\t{c0}\t{c0 + 1}\t100\tS2G\tfimo_{asm}\t{fwd}\t{rev}\n")
    print(f"{asm}: {len(rows)} sites written to {out}")


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4]) if len(sys.argv) > 4 else 50)
