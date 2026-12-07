#!/usr/bin/env python3
"""Farm22 (stdlib): do the IV-L.1-region clip sequences of other isolates occur in DF5110's IV contig? (#98 round 5)
usage: site_usage_clip_in_df5110.py C4_FA CLIPS_DIR OUT.tsv ISOLATE...
For each cluster (isolate, side, boundary pos; >= 3 reads) of clips2/<ISO>.clips.fa/.clips.tsv, the clip's 28-mer nearest the junction
(either strand) is searched in DF5110 contig 4 (first 7 kb). Output: cluster, n_reads, n_clip_found, strand, contig position range."""
import sys
from collections import Counter, defaultdict

c4_fa, cdir, out = sys.argv[1:4]
c4 = "".join(l.strip() for l in open(c4_fa) if not l.startswith(">")).upper()
rc = lambda s: s.translate(str.maketrans("ACGT", "TGCA"))[::-1]
with open(out, "w") as fh:
    fh.write("isolate\tside\tboundary_pos\tn_reads\tn_clips_found_in_DF5110_contig4\tstrand\tcontig4_pos_min\tcontig4_pos_max\n")
    for iso in sys.argv[4:]:
        recs = defaultdict(list)
        name = None
        for l in open(f"{cdir}/{iso}.clips.fa"):
            l = l.strip()
            if l.startswith(">"):
                p = l[1:].split("|")
                name = (p[2], int(p[3]))
            else:
                recs[name].append(l.upper())
        for (side, pos), seqs in sorted(recs.items(), key=lambda x: -len(x[1])):
            if len(seqs) < 3:
                continue
            hits, strands = [], Counter()
            for s in seqs:
                if len(s) < 28:
                    continue
                k = s[-28:] if side == "L" else s[:28]  # the 28 bp next to the junction
                for st, kk in (("+", k), ("-", rc(k))):
                    i = c4.find(kk)
                    if i >= 0:
                        hits.append(i)
                        strands[st] += 1
                        break
            fh.write(f"{iso}\t{side}\t{pos}\t{len(seqs)}\t{len(hits)}\t{strands.most_common(1)[0][0] if hits else 'NA'}\t{min(hits) if hits else 'NA'}\t{max(hits) if hits else 'NA'}\n")
