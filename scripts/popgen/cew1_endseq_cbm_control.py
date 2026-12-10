#!/usr/bin/env python3
"""END-seq signal at the 12 CBM sites (FIMO-hit centres on 1.2) as positive control.
Usage: cew1_endseq_cbm_control.py ENDSEQ_DIR HIT_FOCI_TSV META_TSV OUT_TSV
Per site x run: R1 5' reads within +-W of the hit centre (both strands, strand-specific), local background
(mean reads per +-W window over +-10 kb excluding the centre window), fold, RPM, summit offset."""
import csv, gzip, sys, collections
W, BG = 100, 10000
d, foci, meta, out = sys.argv[1:5]
sites = [(r["contig"], int(r["start"]) + 1, "-" if int(r["num_supporting_reads__reverse"]) else "+") for r in csv.DictReader(open(foci), delimiter="\t")]
tot = {r["run"]: int(r["r1_5p_ends_mq20"]) for r in csv.DictReader(open(f"{d}/peaks/endseq_nxOscTipu1.2.run_totals.tsv"), delimiter="\t")}
m = {r["run"]: r for r in csv.DictReader(open(meta), delimiter="\t")}
runs = list(m)
with open(out, "w") as o:
    o.write("site\tcontig\tcenter\tmotif_strand\trun\ttime_min\tcentre_reads\tbg_per_window\tfold\trpm\tsummit_off\tsummit_strand\tsummit_count\n")
    for run in runs:
        pos = collections.defaultdict(dict)
        with gzip.open(f"{d}/fivep/{run}.tsv.gz", "rt") as fh:
            for l in fh:
                c, s, p, n = l.split("\t"); pos[(c, s)][int(p)] = int(n)
        for i, (c, ctr, ms) in enumerate(sites, 1):
            tr = 0; bgsum = 0; best = (0, 0, "")
            for s in "+-":
                for p, n in pos[(c, s)].items():
                    a = p - ctr
                    if abs(a) <= W:
                        tr += n
                        if n > best[0]: best = (n, a, s)
                    elif abs(a) <= BG: bgsum += n
            bg = bgsum / ((2 * BG - 2 * W) / (2 * W))
            fold = tr / bg if bg > 0 else float("inf") if tr else 0
            o.write(f"F{i:02d}\t{c}\t{ctr}\t{ms}\t{run}\t{m.get(run, {}).get('time_min', '')}\t{tr}\t{bg:.2f}\t{fold:.1f}\t{1e6 * tr / tot[run]:.2f}\t{best[1]}\t{best[2]}\t{best[0]}\n")
