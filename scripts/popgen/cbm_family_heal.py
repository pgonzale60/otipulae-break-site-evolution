#!/usr/bin/env python3
"""Where is a CBM family cut, and on which side is the telomere added? Read-level check across isolates (#98, 9b).

FAM10 (V-L.2, V-L.4, IV-L.3; identical 33-mers) lies on the + strand at left chromosome ends, so its motif
positions 18-33 face inward: the reverse of every canonical site. In the 8 isolates without I-L.1, chromosome I
ends at a FAM10 copy with telomere in place of positions 1-20 (REPORT §4). This module asks the same of every
isolate's ONT reads for every copy of a family.

  pull VARIANT_TABLE FAMILY OUT_FA FQ..
                       reads carrying either kept half of the family's 33-mer exactly, either strand (positions
                       1-17 or 21-33; 18-20 can be replaced by telomere at a reverse-orientation cut), and every read
                       with a telomere tract within END_BP of an end, so that healed reads with read errors in the
                       kept half, or a variant there, are scanned too.
  classify ISO VARIANT_TABLE FAMILY SCAN_TSV PAF OUT_TSV
                       one row per family event in a read, from the cbm_clip_assembly.py scan of the pulled reads:
                         rev_healed  telomere joined to positions 18-33 (healed_calls: kept half 18-33)
                         fwd_healed  telomere joined to positions 1-17 (the canonical orientation)
                         intact      the whole 33-mer (<= MAX_MM mismatches), no cut
                       placed on nxOscTipu1.2 by the read's alignment (PAF, minimap2 map-ont, no secondary)
                       covering or nearest the motif: ref position, MAPQ, gap to that alignment, the family copy
                       within NEAR_SITE bp (locus; else chrom:Mb), the read's longest other MAPQ >= MIN_MAPQ
                       alignment (anchor), and the chromosome ends its other MAPQ >= MIN_MAPQ alignments reach
                       within END_ZONE bp (anchor_ends: e.g. I-L; interior if none near an end; none if no such
                       alignment). The anchor tells copies apart where their flanks are identical, and shows the
                       I-L junction of the isolates without I-L.1.
  summary OUT_TSV CLASSIFIED_TSV..
                       per isolate and locus: reads per class, and the rev_healed reads per anchor_ends value.

Usage: cbm_family_heal.py pull VARIANT_TABLE FAMILY OUT_FA FQ [FQ ...]
       cbm_family_heal.py classify ISO VARIANT_TABLE FAMILY SCAN_TSV PAF OUT_TSV
       cbm_family_heal.py summary OUT_TSV CLASSIFIED_TSV [CLASSIFIED_TSV ...]
"""
import csv
import gzip
import sys
from collections import Counter, defaultdict

from cbm_clip_assembly import END_BP, MAX_MM, TELO, healed_calls, read_scan
from cbm_own_frame import RET, W, rc

NEAR_SITE = 2000
MIN_MAPQ = 20
CUT_MAX = 20  # positions 18..CUT_MAX may be replaced by telomere at a reverse-orientation cut
END_ZONE = 100000
COLS = ["isolate", "read", "class", "read_pos", "kmer", "mm", "chrom", "ref_pos", "mapq", "aln_gap", "locus",
        "anchor", "anchor_ends"]
SUMMARY = ["isolate", "locus", "rev_healed", "fwd_healed", "intact", "rev_healed_by_anchor_ends"]


def family_sites(sites_p, family):
    rows = [r for r in csv.DictReader((l for l in open(sites_p) if not l.startswith("#")), delimiter="\t")
            if r["family"] == family]
    if not rows:
        sys.exit(f"no {family} sites in {sites_p}")
    return rows


def pull(sites_p, family, out_p, fqs):
    probes = set()
    for r in family_sites(sites_p, family):
        for p in (r["seq"][:RET], r["seq"][CUT_MAX:]):
            probes |= {p, rc(p)}
    with open(out_p, "w") as out:
        for fq in fqs:
            with gzip.open(fq, "rt") as fh:
                for head in fh:
                    seq = next(fh).rstrip("\n")
                    next(fh)
                    next(fh)
                    if any(p in seq for p in probes) or TELO.search(seq[:END_BP + 18]) or \
                            TELO.search(seq[-(END_BP + 18):]):
                        out.write(f">{head[1:].split()[0]}\n{seq}\n")


def classify(iso, sites_p, family, scan_p, paf_p, out_p):
    sites = family_sites(sites_p, family)
    rows = read_scan(scan_p)
    events = [(r, "rev_healed" if r["note"].endswith("18-33") else "fwd_healed") for r in healed_calls(rows)
              if family in r["family"].split(",")]
    events += [(r, "intact") for r in rows
               if r["kind"] == "hit" and family in r["family"].split(",") and int(r["mm"]) <= MAX_MM]
    aln = defaultdict(list)
    for l in open(paf_p):
        f = l.split("\t")
        aln[f[0]].append((int(f[2]), int(f[3]), f[4], f[5], int(f[7]), int(f[8]), int(f[11]), int(f[6])))
    out = []
    for r, cls in events:
        p = int(r["pos"]) - 1 + len(r["kmer"]) // 2
        hits = aln.get(r["contig"], [])
        if not hits:
            out.append([iso, r["contig"], cls, r["pos"], r["kmer"], r["half_mm"] if cls != "intact" else r["mm"],
                        ".", ".", ".", ".", "unaligned", ".", "none"])
            continue
        qs, qe, st, chrom, ts, te, mq, _ = min(hits, key=lambda h: (0 if h[0] <= p < h[1] else
                                                                    min(abs(p - h[0]), abs(p - h[1]))))
        gap = 0 if qs <= p < qe else min(abs(p - qs), abs(p - qe))
        ref = ts + (p - qs) if st == "+" else te - (p - qs)
        near = [s for s in sites if s["end"].split("-")[0] == chrom
                and abs(ref - int(s["start1"]) - W // 2) <= NEAR_SITE]
        locus = ",".join(s["site"] for s in near) or f"{chrom}:{ref / 1e6:.2f}Mb"
        others = [h for h in hits if h[:2] != (qs, qe) and h[6] >= MIN_MAPQ]
        anchor = max(others, key=lambda h: h[1] - h[0], default=None)
        ends = sorted({f"{h[3]}-L" for h in others if h[4] < END_ZONE}
                      | {f"{h[3]}-R" for h in others if h[7] - h[5] < END_ZONE})
        out.append([iso, r["contig"], cls, r["pos"], r["kmer"], r["half_mm"] if cls != "intact" else r["mm"],
                    chrom, ref, mq, gap, locus,
                    f"{anchor[3]}:{anchor[4] + 1}-{anchor[5]}{anchor[2]} mapq{anchor[6]}" if anchor else ".",
                    ",".join(ends) or ("interior" if others else "none")])
    with open(out_p, "w") as fh:
        fh.write("\t".join(COLS) + "\n")
        for row in out:
            fh.write("\t".join(map(str, row)) + "\n")


def summary(out_p, paths):
    n = defaultdict(Counter)
    by_end = defaultdict(Counter)
    for p in paths:
        for r in csv.DictReader(open(p), delimiter="\t"):
            key = (r["isolate"], r["locus"])
            n[key][r["class"]] += 1
            if r["class"] == "rev_healed":
                by_end[key][r["anchor_ends"]] += 1
    with open(out_p, "w") as fh:
        fh.write("\t".join(SUMMARY) + "\n")
        for (iso, locus), c in sorted(n.items()):
            ends = ";".join(f"{e}:{k}" for e, k in sorted(by_end[iso, locus].items())) or "."
            fh.write("\t".join(map(str, [iso, locus, *(c[k] for k in SUMMARY[2:5]), ends])) + "\n")


if __name__ == "__main__":
    a = sys.argv[1:]
    if len(a) >= 5 and a[0] == "pull":
        pull(a[1], a[2], a[3], a[4:])
    elif len(a) == 7 and a[0] == "classify":
        classify(*a[1:])
    elif len(a) >= 3 and a[0] == "summary":
        summary(a[1], a[2:])
    else:
        sys.exit(__doc__)
