#!/usr/bin/env python3
"""Healed-read junctions and uncut reads around a motif locus in an isolate's own assembly (#98 analysis 9b).

Question: is a CBM copy used, i.e. do somatic reads end at it with telomere added (a healed junction)?
Reads (SAM on stdin, already restricted to a region of the isolate's own assembly) are classed:
  healed  a soft clip >= CLIP bp at one end holding >= 2 tandem telomere units (TTAGGC or GCCTAA); the junction is
          the reference position where the aligned part meets the clip (first aligned base for a left clip, last
          for a right clip).
  span    aligned without a telomeric clip across target +-SPAN bp (uncut germline molecule at that target).
Outputs (OUT prefix):
  <OUT>.healed.tsv     one row per healed alignment: read, set, mapq, side, junction, clip_len, nearest target, offset
  <OUT>.junctions.tsv  healed junctions clustered within CLUSTER bp: n reads, n with MAPQ >= MAPQ, median position,
                       nearest target and distance
  <OUT>.targets.tsv    per target: contig, uncut spanning reads (all / MAPQ >= MAPQ), healed junctions within NEAR bp,
                       read_consensus over the interval (+ strand; majority base, deletions dropped, an insertion kept
                       when carried by more than half the reads at its position), the read base counts per position
                       (base_counts) and the same from reads without a telomeric clip only (uncut_base_counts)
Targets are NAME:START-END (1-based, inclusive) on the region's contig.

Usage: samtools view -h BAM CONTIG:LO-HI | cbm_locus_healed.py SET OUT TARGET [TARGET ...]
"""
import re
import statistics
import sys
from collections import Counter, defaultdict

CLIP = 12
MAPQ = 20
SPAN = 100
NEAR = 50
CLUSTER = 20
TELO = re.compile(r"(TTAGGC){2}|(GCCTAA){2}")
CIG = re.compile(r"(\d+)([MIDNSHP=X])")


def parse_targets(args):
    out = []
    for a in args:
        name, iv = a.split(":")
        lo, hi = (int(x) for x in iv.split("-"))
        out.append((name, lo, hi))
    return out


def main(rset, out, targets):
    T = parse_targets(targets)
    healed, span = [], defaultdict(lambda: [0, 0])
    bases = {name: defaultdict(Counter) for name, _, _ in T}
    uncut = {name: defaultdict(Counter) for name, _, _ in T}  # reads without a telomeric clip
    contig = ""
    for line in sys.stdin:
        if line.startswith("@"):
            continue
        f = line.rstrip("\n").split("\t")
        contig = contig or f[2]
        flag, pos, mapq, cigar, seq = int(f[1]), int(f[3]), int(f[4]), f[5], f[9]
        if flag & 0x4 or cigar == "*" or seq == "*":
            continue
        ops = [(int(n), op) for n, op in CIG.findall(cigar)]
        lclip = ops[0][0] if ops[0][1] == "S" else 0
        rclip = ops[-1][0] if ops[-1][1] == "S" else 0
        telo_l = lclip >= CLIP and TELO.search(seq[:lclip])
        telo_r = rclip >= CLIP and TELO.search(seq[len(seq) - rclip:])
        tabs = (bases,) if telo_l or telo_r else (bases, uncut)
        # walk the alignment: reference end and read->reference for the target intervals
        r, q = pos, 0
        for n, op in ops:
            if op in "M=X":
                for k in range(n):
                    for name, lo, hi in T:
                        if lo <= r + k <= hi:
                            for t in tabs:
                                t[name][r + k][seq[q + k]] += 1
                r += n
                q += n
            elif op in "DN":
                for name, lo, hi in T:
                    for k in range(n):
                        if lo <= r + k <= hi:
                            for t in tabs:
                                t[name][r + k]["-"] += 1
                r += n
            elif op == "I":
                for name, lo, hi in T:
                    if lo <= r - 1 <= hi:
                        for t in tabs:
                            t[name][r - 1]["+" + seq[q:q + n]] += 1
                q += n
            elif op == "S":
                q += n
        end = r - 1
        for side, hit, junc, clen in (("left", telo_l, pos, lclip), ("right", telo_r, end, rclip)):
            if hit:
                d, name = min((min(abs(junc - lo), abs(junc - hi)), name) for name, lo, hi in T)
                healed.append({"read": f[0], "set": rset, "mapq": mapq, "side": side, "junction": junc,
                               "clip_len": clen, "nearest_target": name, "offset_bp": d})
        if not (telo_l or telo_r):
            for name, lo, hi in T:
                if pos <= lo - SPAN and end >= hi + SPAN:
                    span[name][0] += 1
                    span[name][1] += mapq >= MAPQ

    with open(f"{out}.healed.tsv", "w") as fh:
        cols = ["read", "set", "mapq", "side", "junction", "clip_len", "nearest_target", "offset_bp"]
        fh.write("\t".join(cols) + "\n")
        for h in sorted(healed, key=lambda x: x["junction"]):
            fh.write("\t".join(str(h[c]) for c in cols) + "\n")

    clusters = []
    for h in sorted(healed, key=lambda x: x["junction"]):
        if clusters and h["junction"] - clusters[-1][-1]["junction"] <= CLUSTER and h["side"] == clusters[-1][0]["side"]:
            clusters[-1].append(h)
        else:
            clusters.append([h])
    with open(f"{out}.junctions.tsv", "w") as fh:
        fh.write("set\tside\tmedian_junction\tmin\tmax\tn_reads\tn_mapq20\tnearest_target\tdist_bp\n")
        for c in clusters:
            med = int(statistics.median(h["junction"] for h in c))
            d, name = min((min(abs(med - lo), abs(med - hi)), name) for name, lo, hi in T)
            fh.write(f"{rset}\t{c[0]['side']}\t{med}\t{c[0]['junction']}\t{c[-1]['junction']}\t{len(c)}\t"
                     f"{sum(h['mapq'] >= MAPQ for h in c)}\t{name}\t{d}\n")

    def fmt(tab, name, lo, hi):
        return ";".join(f"{p}:" + ",".join(f"{b}{n}" for b, n in tab[name][p].most_common()) for p in range(lo, hi + 1))

    with open(f"{out}.targets.tsv", "w") as fh:
        fh.write("set\ttarget\tcontig\tinterval\tspan_reads\tspan_mapq20\thealed_within_near\tread_consensus\t"
                 "base_counts\tuncut_base_counts\n")
        for name, lo, hi in T:
            near = sum(1 for h in healed if lo - NEAR <= h["junction"] <= hi + NEAR)
            cons = []
            for p in range(lo, hi + 1):
                c = bases[name][p]
                depth = sum(n for b, n in c.items() if not b.startswith("+"))
                top = max((b for b in c if not b.startswith("+")), key=c.get, default="-")
                cons.append("" if top == "-" else top)
                ins = max((b for b in c if b.startswith("+")), key=c.get, default=None)
                if ins and c[ins] * 2 > depth:
                    cons.append(ins[1:])
            fh.write(f"{rset}\t{name}\t{contig}\t{lo}-{hi}\t{span[name][0]}\t{span[name][1]}\t{near}\t"
                     f"{''.join(cons)}\t{fmt(bases, name, lo, hi)}\t{fmt(uncut, name, lo, hi)}\n")


if __name__ == "__main__":
    if len(sys.argv) < 4:
        sys.exit(__doc__)
    main(sys.argv[1], sys.argv[2], sys.argv[3:])
