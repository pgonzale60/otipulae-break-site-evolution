#!/usr/bin/env python3
"""Farm22 (pysam): genome-wide telomere-healed junction clusters per isolate from the 1.2 remap BAMs (#98 round 4).
usage: site_usage_gw_junctions.py R1P2_DIR FASTA OUT.tsv ISOLATE...
Every primary alignment of a telomere read (pass 1 and pass 2 BAMs) with a >= 12 bp soft clip that passes has_junction_telomere is a
junction at reference_start (left clip, side L) or reference_end (right clip, side R). Junctions of one side within 5 bp form a
cluster (anchored at its most common position). Columns: isolate, chrom, side, pos, n_all, n_mq20, ref_window_pm50 (nxOscTipu1.2)."""
import sys
from collections import Counter, defaultdict
from pathlib import Path

import pysam

sys.path.insert(0, str(Path(__file__).resolve().parent))
from p2d_full_cew1_break_caller import has_junction_telomere

d, fasta, out = sys.argv[1:4]
fa = pysam.FastaFile(fasta)
with open(out, "w") as fh:
    fh.write("isolate\tchrom\tside\tpos\tn_all\tn_mq20\tref_window_pm50\n")
    for iso in sys.argv[4:]:
        js = defaultdict(Counter)  # (chrom, side) -> pos -> [n, n20] as two counters
        j20 = defaultdict(Counter)
        for bn in (f"{iso}.1p2.bam", f"{iso}.1p2.pass2.bam"):
            with pysam.AlignmentFile(f"{d}/{bn}", "rb") as bam:
                for a in bam.fetch(until_eof=True):
                    if a.is_unmapped or a.is_secondary or a.is_supplementary or not a.cigartuples:
                        continue
                    seq = a.query_sequence or ""
                    ct = a.cigartuples
                    if ct[0][0] == 4 and ct[0][1] >= 12 and has_junction_telomere(seq[: ct[0][1]], "L"):
                        k = (a.reference_name, "L")
                        js[k][a.reference_start] += 1
                        j20[k][a.reference_start] += a.mapping_quality >= 20
                    if ct[-1][0] == 4 and ct[-1][1] >= 12 and has_junction_telomere(seq[-ct[-1][1]:], "R"):
                        k = (a.reference_name, "R")
                        js[k][a.reference_end] += 1
                        j20[k][a.reference_end] += a.mapping_quality >= 20
        for (chrom, side), cnt in js.items():
            pos_sorted = sorted(cnt)
            cluster = []
            clusters = []
            for p in pos_sorted:
                if cluster and p - cluster[-1] > 5:
                    clusters.append(cluster)
                    cluster = []
                cluster.append(p)
            if cluster:
                clusters.append(cluster)
            for c in clusters:
                n = sum(cnt[p] for p in c)
                n20 = sum(j20[(chrom, side)][p] for p in c)
                top = max(c, key=lambda p: cnt[p])
                win = fa.fetch(chrom, max(0, top - 50), top + 50).upper()
                fh.write(f"{iso}\t{chrom}\t{side}\t{top}\t{n}\t{n20}\t{win}\n")
        print("done", iso, file=sys.stderr)
